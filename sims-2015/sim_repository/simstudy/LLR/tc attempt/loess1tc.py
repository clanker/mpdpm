# -*- coding: utf-8 -*-
"""
Created on Sun Jul 26 11:08:33 2015

Program implements logcally-weighted regression.

@author: clanker
"""
import numpy as np
#import pandas as pd
#from scipy import stats
import os
os.chdir('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/loess')

class DataPoints:
    def __init__(self, X, y):
        '''
        X is a np.array matrix with n rows and d columns
        Will add a d+1 column in position 0 of ones.
        '''
        (n, d) = X.shape 
        self.shape = (n, d)
        self.data = X.copy()
        self.response = y.copy()
        temp = np.ones((n, 1))
        self.B = np.concatenate((temp, self.data), axis=1)
        self.BT = self.B.T
            
    def calcDist(self, bandwidth):
        (n, d) = self.shape
        self.dist = np.zeros((n, n))
        for i in range(0,n-1):
            self.dist[i][i+1:n] = tricube(self.data[i+1:n], 
                self.data[i], bandwidth)         
        self.dist += self.dist.T

    def calcTestDist(self, x, bandwidth):
        (n0, d) = x.shape
        n1 = self.shape[0]
        self.testDist = np.zeros((n0, n1))
        for j in xrange(n0):
            #if j % (n0/10) == (n0/10):
            #    print j,
            self.testDist[j][:] = tricube(self.data, 
                x.data[j], bandwidth)
        #print ''
        self.testDist = self.testDist.T
 
def tricube(mat, mu, lamb):
    x = mat.copy()
    x -= np.repeat([mu], x.shape[0], 0)
    x *= x
    x = np.power(np.sum(x, axis=1), 1.5) 
    x /= np.power(lamb, 3.)
    x -= 1.
    x *= -1.
    #x[x < 0.] = 0.
    x[x < 1e-5] = 1e-5
    x = np.power(x, 3.)
    return x
           
def getHat(x, index):
    (n, d) = x.B.shape
    remindex = np.setdiff1d(range(n), index)
    W = np.diag(x.dist[index, remindex])
    temp0 = x.BT[:,remindex].dot(W)
    temp = temp0.dot(x.B[remindex,:])
    try:
        temp = np.linalg.inv(temp) # + 1e-10 * np.ones(temp.shape))
        temp = np.dot(temp, temp0)
        temp = np.dot(temp.T, x.B[index,:])
        ans = np.dot(temp, x.response[remindex])
    except:
        ans = 1e6
    return ans

def getPred(z, x, bandwidth):
    (n0, d) = x.B.shape
    n1 = z.shape[0]
    z.calcTestDist(x, bandwidth)
    predval = []
    for i in xrange(n1):
        #if i % (n1/10) == 0:
        #    print i,
        W = np.diag(z.testDist[i])
        temp0 = x.BT.dot(W)
        temp = temp0.dot(x.B)
        try:
            temp = np.linalg.inv(temp) # + 1e-10 * np.ones(temp.shape))
            temp = np.dot(temp, temp0)
            temp = np.dot(temp.T, z.B[i,:])
            ans = np.dot(temp, x.response)
        except:
            ans = 1e6
        predval.append(ans)
    return predval

def getCV(x, bandwidth):
    res = []
    for b in bandwidth:
        #print '{0:0.4f}'.format(b),
        x.calcDist(b)
        vals = [getHat(x, i) for i in xrange(x.shape[0])]
        res.append(sum(np.power(x.response - vals, 2)))

    # CV error is weighted average of nearby values.
    out = np.array(res[1:-1])
    out *= 3.
    out = .2 * (out.__add__(res[:-2]).__add__(res[2:]))    
    return bandwidth[np.argmin(out)+1], res

import time
import csv

## Start run:
for seedno in range(1, 26):
    for caseno in range(1, 11):
        print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        print '     Starting d = 8 for caseno =', caseno, 'and seedno =', seedno
        #print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        start_time = time.time()
        path_to_csv = '../tc_v3/tc8_' + str(caseno) + '/train' + str(seedno) + '.csv'
        dat0 = np.genfromtxt(path_to_csv, delimiter=',')
        X0 = np.array([list(x[1:]) for x in dat0])
        col_means = np.mean(X0, axis=0)
        col_std = np.std(X0, axis=0)
        tempmat = np.repeat([col_means], X0.shape[0], 0)
        X0 -= tempmat
        tempmat = np.repeat([col_std], X0.shape[0], 0)
        X0 /= tempmat
        y0 = np.array([x[0] for x in dat0])
        training_set = DataPoints(X0, y0)
        band_list = np.logspace(.5,1.4,37)
#        if caseno % 2 == 0 and caseno != 4:
#            band_list /= 1.25
        optband, results = getCV(training_set, band_list)
        print '\noptimal bandwidth is', optband
        #print 'spread of results are', list(results)
        
        int_time = time.time() - start_time
        #print ' === time', int_time, 'seconds ==='
        path_to_csv = '../tc_v3/tc8_' + str(caseno) + '/test' + str(seedno) + '.csv'
        dat1 = np.genfromtxt(path_to_csv, delimiter=',')
        X1 = np.array([list(x[1:]) for x in dat1])
        tempmat = np.repeat([col_means], X1.shape[0], 0)
        X1 -= tempmat
        tempmat = np.repeat([col_std], X1.shape[0], 0)
        X1 /= tempmat
        y1 = np.array([x[0] for x in dat1])
        testing_set = DataPoints(X1, y1)
        pred = getPred(testing_set, training_set, optband)
        err = pred - y1
        sse = sum(np.power(pred - y1, 2))
        sse0 = sum(np.power(y1 - np.mean(y1), 2))
        print 'Results for', caseno, seedno,'::', sse, sse0, sse/sse0
        end_time = time.time() - start_time
        print ' === time', end_time, 'seconds ===',
        print '\n'
        with open('loess1tc_d8.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow([8, caseno, seedno, sse/sse0, sse, sse0, optband,
                         int_time, end_time])
        with open('loess1tc_res8.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow(results)
        with open('loess1tc_err8.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow(err)


## Start run for d=16, odd cases:
for seedno in range(1, 26):
    for caseno in range(1, 11, 2):
        print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        print '     Starting d = 16 for caseno =', caseno, 'and seedno =', seedno
        #print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        start_time = time.time()
        path_to_csv = '../tc_v3/tc16_' + str(caseno) + '/train' + str(seedno) + '.csv'
        dat0 = np.genfromtxt(path_to_csv, delimiter=',')
        X0 = np.array([list(x[1:]) for x in dat0])
        col_means = np.mean(X0, axis=0)
        col_std = np.std(X0, axis=0)
        tempmat = np.repeat([col_means], X0.shape[0], 0)
        X0 -= tempmat
        tempmat = np.repeat([col_std], X0.shape[0], 0)
        X0 /= tempmat
        y0 = np.array([x[0] for x in dat0])
        training_set = DataPoints(X0, y0)
        band_list = np.logspace(.55,1.75,49)
#        if caseno % 2 == 0 and caseno != 4:
#            band_list /= 1.25
        optband, results = getCV(training_set, band_list)
        print '\noptimal bandwidth is', optband
        #print 'spread of results are', list(results)
        
        int_time = time.time() - start_time
        #print ' === time', int_time, 'seconds ==='
        path_to_csv = '../tc_v3/tc16_' + str(caseno) + '/test' + str(seedno) + '.csv'
        dat1 = np.genfromtxt(path_to_csv, delimiter=',')
        X1 = np.array([list(x[1:]) for x in dat1])
        tempmat = np.repeat([col_means], X1.shape[0], 0)
        X1 -= tempmat
        tempmat = np.repeat([col_std], X1.shape[0], 0)
        X1 /= tempmat
        y1 = np.array([x[0] for x in dat1])
        testing_set = DataPoints(X1, y1)
        pred = getPred(testing_set, training_set, optband)
        err = pred - y1
        sse = sum(np.power(pred - y1, 2))
        sse0 = sum(np.power(y1 - np.mean(y1), 2))
        print 'Results for', caseno, seedno,'::', sse, sse0, sse/sse0
        end_time = time.time() - start_time
        print ' === time', end_time, 'seconds ===',
        print '\n'
        with open('loess1tc_d16.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow([8, caseno, seedno, sse/sse0, sse, sse0, optband,
                         int_time, end_time])
        with open('loess1tc_res16.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow(results)
        with open('loess1tc_err16.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow(err)

###
### I just ran dim=8 with this code... Stopping here.
###

## Start run:
for seedno in range(1, 11):
    for caseno in range(1, 11):
        print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        print '     Starting d = 16 for caseno =', caseno, 'and seedno =', seedno
        print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
        start_time = time.time()
        path_to_csv = '../tc_v3/tc16_' + str(caseno) + '/train' + str(seedno) + '.csv'
        dat0 = np.genfromtxt(path_to_csv, delimiter=',')
        X0 = np.array([list(x[1:]) for x in dat0])
        col_means = np.mean(X0, axis=0)
        col_std = np.std(X0, axis=0)
        tempmat = np.repeat([col_means], X0.shape[0], 0)
        X0 -= tempmat
        tempmat = np.repeat([col_std], X0.shape[0], 0)
        X0 /= tempmat
        y0 = np.array([x[0] for x in dat0])
        training_set = DataPoints(X0, y0)
        band_list = np.logspace(.75,1.4,14)
        if caseno % 2 == 0:
            band_list /= 1.25
        optband, results = getCV(training_set, band_list)
        print '\noptimal bandwidth is', optband
        print 'spread of results are', list(results)
        
        int_time = time.time() - start_time
        print ' === time', int_time, 'seconds ==='
        path_to_csv = '../tc_v3/tc16_' + str(caseno) + '/test' + str(seedno) + '.csv'
        dat1 = np.genfromtxt(path_to_csv, delimiter=',')
        X1 = np.array([list(x[1:]) for x in dat1])
        tempmat = np.repeat([col_means], X1.shape[0], 0)
        X1 -= tempmat
        tempmat = np.repeat([col_std], X1.shape[0], 0)
        X1 /= tempmat
        y1 = np.array([x[0] for x in dat1])
        testing_set = DataPoints(X1, y1)
        pred = getPred(testing_set, training_set, optband)
        err = sum(np.power(pred - y1, 2))
        err0 = sum(np.power(y1 - np.mean(y1), 2))
        print '\nResults for', caseno, seedno,'::', err, err0, err/err0
        end_time = time.time() - start_time
        print ' === time', end_time, 'seconds ==='
        with open('loess1tc_d16.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow([16, caseno, seedno, err/err0, err, err0, optband,
                         int_time, end_time])
        with open('loess1tc_res16.csv', 'a') as csvfile:
            fw = csv.writer(csvfile, delimiter=',',
                               quotechar='|', quoting=csv.QUOTE_MINIMAL)
            fw.writerow(results)


## End run.
#

###
# TESTING
###
path_to_csv = '../tc_v3/tc8_' + str(caseno) + '/train' + str(seedno) + '.csv'
dat0 = np.genfromtxt(path_to_csv, delimiter=',')
x0 = dat0[:2]
mu0 = np.mean(dat0, axis=0)
inv_cov_diag = .25 * np.ones(len(mu0))
dmvnorm(x0, mu0, inv_cov_diag)




#start_time = time.time()
#path_to_csv = '../tc_v3/tc16_3/train1.csv'
#dat0 = np.genfromtxt(path_to_csv, delimiter=',')
#X0 = np.array([list(x[1:]) for x in dat0])
#col_means = np.mean(X0, axis=0)
#col_std = np.std(X0, axis=0)
#tempmat = np.repeat(col_means, X0.shape[0]).reshape(X0.T.shape).T
#X0 -= tempmat
#tempmat = np.repeat(col_std, X0.shape[0]).reshape(X0.T.shape).T
#X0 /= tempmat
#y0 = np.array([x[0] for x in dat0])
#training_set = DataPoints(X0, y0)
#int_time = time.time()
#print ' === time', int_time-start_time, 'seconds ==='
#
#band_list = np.logspace(-.2,.5,8)
#int_time = time.time()
#print ' === time', int_time-start_time, 'seconds ==='
#
#optband, results = getCV(training_set, band_list)
#print 'optimal bandwidth is', optband
#print 'spread of results are', list(results)
#
#int_time = time.time()
#print ' === time', int_time-start_time, 'seconds ==='
#path_to_csv = '../tc_v3/tc16_3/test1.csv'
#dat1 = np.genfromtxt(path_to_csv, delimiter=',')
#X1 = np.array([list(x[1:]) for x in dat1])
#tempmat = np.repeat(col_means, X1.shape[0]).reshape(X1.T.shape).T
#X1 -= tempmat
#tempmat = np.repeat(col_std, X1.shape[0]).reshape(X1.T.shape).T
#X1 /= tempmat
#y1 = np.array([x[0] for x in dat1])
#testing_set = DataPoints(X1, y1)
#int_time = time.time()
#print ' === time', int_time-start_time, 'seconds ==='
#
#pred = getPred(testing_set, training_set, optband)
#err = sum(np.power(pred - y1, 2))
#err0 = sum(np.power(y1 - np.mean(y1), 2))
#print err, err0, err/err0
#end_time = time.time()
#print ' === time', end_time-start_time, 'seconds ==='
#  
#
#
#
#n1 = 8; n2 = 3
#x1 = np.power(range(n1), 1.1)
#x2 = np.power(range(n1), 1.2)
#x3 = np.power(range(n1), 1.3)
#train = np.zeros((n1, n2))
#train[:,0] = x1
#train[:,1] = x2
#train[:,2] = x3
# 
#n1 = 8; n2 = 1
#y = 10 + np.power(range(n1), 0.5)
#y = 0 * np.random.randn(n1, n2) + np.inner(np.diag(y),np.ones((n2 ,n1)))
#y = y.squeeze()
#train0 = DataPoints(train, y)
#train0.calcDist(2)
#[train0.calcDist(j); getHat(train0, i) for i in xrange(n1)  for j in [.5,1,2]
#
#band_list = np.logspace(-.5,.5,20)
#out = getCV(train0, band_list)
#print list(out[2:]),
#out2 = np.array(out[1:-1])
#sm_out = (1./3)*(out2.__add__(out[:-2]).__add__(out[2:]))
#print list(sm_out),
#print band_list[np.argmin(sm_out)+1]
#



