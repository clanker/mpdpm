# -*- coding: utf-8 -*-
"""
Created on Sun Jul 26 11:08:33 2015

Program implements logcally-weighted regression.

@author: clanker
"""
import numpy as np
#import pandas as pd
from scipy import stats
import os
os.chdir('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/loess_v3')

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
            
    def calcDist_orig(self, bandwidth):
        (n, d) = self.shape
        self.dist = np.zeros((n, n))
        cov_mat = np.diag(np.power(bandwidth, 2) * np.ones(d))
        for i in range(0,n-1):
            for j in range(i+1,n):
                self.dist[i][j] = stats.multivariate_normal.pdf(
                    x=self.data[j], mean=self.data[i], cov=cov_mat)
        self.dist += self.dist.T

    def calcDist(self, bandwidth):
        (n, d) = self.shape
        self.dist = np.zeros((n, n))
        cov_mat = np.diag(np.power(bandwidth, 2) * np.ones(d))
        for i in range(0,n-1):
            self.dist[i][i+1:n] = [stats.multivariate_normal.pdf(x=j, 
                mean=self.data[i], cov=cov_mat) for j in self.data[i+1:n]]
        self.dist += self.dist.T

    def calcTestDist_orig(self, x, bandwidth):
        (n0, d) = x.shape
        n1 = self.shape[0]
        self.testDist = np.zeros((n1, n0))
        cov_mat = np.diag(np.power(bandwidth, 2) * np.ones(d))
        for i in xrange(n1):
            #if i % 100 == 0:
            #    print i,
            for j in xrange(n0):
                self.testDist[i][j] = stats.multivariate_normal.pdf(
                    x=x.data[j], mean=self.data[i], cov=cov_mat)

    def calcTestDist(self, x, bandwidth):
        (n0, d) = x.shape
        n1 = self.shape[0]
        self.testDist = np.zeros((n0, n1))
        cov_mat = np.diag(np.power(bandwidth, 2) * np.ones(d))
        for j in xrange(n0):
            #if j % (n0/10) == 0:
            #    print j,
            self.testDist[j][:] = [stats.multivariate_normal.pdf(
                x=i, mean=x.data[j], cov=cov_mat) for i in self.data]
        self.testDist = self.testDist.T
        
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
        print b,
        x.calcDist(b)
        vals = [getHat(x, i) for i in xrange(x.shape[0])]
        res.append(sum(np.power(x.response - vals, 2)))
    #out = np.array(res[1:-1])
    #out = (1./3)*(out.__add__(res[:-2]).__add__(res[2:]))
    #return bandwidth[np.argmin(out)+1], res
    out = np.array(res)
    return bandwidth[np.argmin(out)], res

import time
import csv
bdlist = np.power(10., -.001*np.array([175,225,175,175,175,200,250,200,
                             250,350,325,200,325,175,350,225,
                             150,325,225,300,200,200,300,200,350]))

## Start run:
for seedno in range(1, 26):
    print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    print '     Starting for seedno =', seedno
    print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    start_time = time.time()
    path_to_csv = '../csvfiles/cs1f' + str(seedno) + 'a.csv'
    dat0 = np.genfromtxt(path_to_csv, delimiter=',')
    X0 = np.array([list(x) for x in dat0[:2]])
    col_means = X0[0]
    col_std = X0[1]
    #    X0 = np.array([list(x[1:]) for x in dat0[2::3]])
    #    y0 = np.array([x[0] for x in dat0[2::3]])
    #    training_set = DataPoints(X0, y0)
    #    band_list = np.logspace(-.2,.5,15)
    #    optband, results = getCV(training_set, band_list)
    #    optband = 1.
    #    print '\noptimal bandwidth is', optband
    #    print 'spread of results are', list(results)
    X0 = np.array([list(x[1:]) for x in dat0[2::1]])
    y0 = np.array([x[0] for x in dat0[2::1]])
    training_set = DataPoints(X0, y0)    
    optband = bdlist[seedno-1]
    
    int_time = time.time() - start_time
    # print ' === time', int_time, 'seconds ==='
    path_to_csv = '../csvfiles/cs1f' + str(seedno) + 'b.csv'
    dat1 = np.genfromtxt(path_to_csv, delimiter=',')
    X1 = np.array([list(x[1:]) for x in dat1])
    y1 = np.array([x[0] for x in dat1])
    testing_set = DataPoints(X1, y1)
    pred = getPred(testing_set, training_set, optband)
    pred2 = np.array(pred) * col_std[0] + col_means[0]
    err = sum(np.power(pred2 - y1, 2))
    if seedno == 1: 
        totalerr = 0.
    totalerr = totalerr + err
    err0 = sum(np.power(y1 - np.mean(y1), 2))
    print '\n\nResults for', seedno,'::', err, totalerr, err0, err/err0
    end_time = time.time() - start_time
    # print ' === time', end_time, 'seconds ==='
    with open('loess_v3P_cs.csv', 'a') as csvfile:
        fw = csv.writer(csvfile, delimiter=',',
                           quotechar='|', quoting=csv.QUOTE_MINIMAL)
        fw.writerow([seedno, err/err0, err, err0, optband,
                     int_time, end_time])
    with open('llr_pred_v3P_cs.csv', 'a') as csvfile:
        fw = csv.writer(csvfile, delimiter=',',
                           quotechar='|', quoting=csv.QUOTE_MINIMAL)
        for k in xrange(len(pred2)):
            fw.writerow(np.array([seedno,y1[k],pred2[k]]))


## End run.
#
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



