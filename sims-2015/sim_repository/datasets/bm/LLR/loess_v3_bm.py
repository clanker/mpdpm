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
            if i % 100 == 0:
                print i,
            for j in xrange(n0):
                self.testDist[i][j] = stats.multivariate_normal.pdf(
                    x=x.data[j], mean=self.data[i], cov=cov_mat)

    def calcTestDist(self, x, bandwidth):
        (n0, d) = x.shape
        n1 = self.shape[0]
        self.testDist = np.zeros((n0, n1))
        cov_mat = np.diag(np.power(bandwidth, 2) * np.ones(d))
        for j in xrange(n0):
            if j % (n0/10) == 0:
                print j,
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
        if i % (n1/10) == 0:
            print i,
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
        x.calcDist(b)
        vals = [getHat(x, i) for i in xrange(x.shape[0])]
        res.append(sum(np.power(x.response - vals, 2)))
        print b,
        
    #out = np.array(res[1:-1])
    #out = (1./3)*(out.__add__(res[:-2]).__add__(res[2:]))    
    #return bandwidth[np.argmin(out)+2], res
    out = np.array(res)
    return bandwidth[np.argmin(out)], res

def getMVHat(x, index):
    (n, d) = x.B.shape
    remindex = np.setdiff1d(range(n), index)
    ans = []
    for i in xrange(len(index)):
        W = np.diag(x.dist[index[i], remindex])
        temp0 = x.BT[:,remindex].dot(W)
        temp = temp0.dot(x.B[remindex,:])
        try:
            temp = np.linalg.inv(temp) # + 1e-10 * np.ones(temp.shape))
            temp = np.dot(temp, temp0)
            temp = np.dot(temp.T, x.B[index[i],:])
            ans0 = np.dot(temp, x.response[remindex])
        except:
            ans0 = 1e6
        ans.append(ans0)
    return ans

def getMVCV(x, bandwidth, cvfolds=50):
    res = np.zeros(len(bandwidth))
    a = np.asmatrix(range(cvfolds))
    cvid = np.repeat(a.T, np.ceil(1.*x.shape[0]/cvfolds), 1)
    cvid = cvid.flatten(1)
    cvid = np.asarray(cvid)[0][:x.shape[0]]
    xid = np.arange(x.shape[0])
    for bindex in xrange(len(bandwidth)):
        b = bandwidth[bindex]
        #x.calcDist(b)
        for f in xrange(cvfolds):
            rows_tr = xid[cvid <> f]
            rows_te = xid[cvid == f]
            ys = x.response[rows_te]
            #sld = np.zeros((len(rows_te),len(rows_tr)))
            (n, d) = x.shape
            cov_mat = np.diag(np.power(b, 2) * np.ones(d))
            vals = []
            for i in xrange(len(rows_te)):
                sld = stats.multivariate_normal.pdf(x=x.data[rows_tr], 
                    mean=x.data[rows_te[i]], cov=cov_mat)
                W = np.diag(sld)
                temp0 = x.BT[:,rows_tr].dot(W)
                temp = temp0.dot(x.B[rows_tr,:])
                try:
                    temp = np.linalg.inv(temp) # + 1e-10 * np.ones(temp.shape))
                    temp = np.dot(temp, temp0)
                    temp = np.dot(temp.T, x.B[rows_te[i],:])
                    ans = np.dot(temp, x.response[rows_tr])
                except:
                    ans = 1e6
                vals.append(ans)
            res[bindex] += sum(np.power(ys - vals, 2))
        print b, res[bindex], '::',
    ## to prevent zero densities of test set:
    #out = np.array(res[1:-1])
    #out = (1./3)*(out.__add__(res[:-2]).__add__(res[2:]))    
    #return bandwidth[np.argmin(out)+1], res
    return bandwidth[np.argmin(res)], res

import time
import csv

datacode = 'bm'
sep = 1
# choose sep=5 or 10 for bandwidth range search
# but only use sep=1 for final results

## Start run:
for seedno in range(1, 2):
    print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    print '     Starting for seedno =', seedno
    print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    start_time = time.time()
    path_to_csv = '../csvfiles/' + datacode + '1f' + str(seedno) + 'a.csv'
    dat0 = np.genfromtxt(path_to_csv, delimiter=',')
    X0 = np.array([list(x) for x in dat0[:2]])
    col_means = X0[0]
    col_std = X0[1]
    
    X0 = np.array([list(x[1:]) for x in dat0[2::sep]])
    y0 = np.array([x[0] for x in dat0[2::sep]])
    training_set = DataPoints(X0, y0)
    band_list = np.logspace(1,2,101)
    
    cvfolds = X0.shape[0]
    #cvfolds = 50
    optband, results = getMVCV(training_set, band_list, cvfolds=cvfolds)
    #optband *= 1.25

    print '\noptimal bandwidth is', optband
    print 'spread of results are', list(results)

#    %time optband, results = getCV(training_set, band_list)
#
#    print '\noptimal bandwidth is', optband
#    print 'spread of results are', list(results)

    X0 = np.array([list(x[1:]) for x in dat0[2::1]])
    y0 = np.array([x[0] for x in dat0[2::1]])
    training_set = DataPoints(X0, y0)
    
    int_time = time.time() - start_time
    print ' === time', int_time, 'seconds ==='
    path_to_csv = '../csvfiles/' + datacode + '1f' + str(seedno) + 'b.csv'
    dat1 = np.genfromtxt(path_to_csv, delimiter=',')
    X1 = np.array([list(x[1:]) for x in dat1])
    y1 = np.array([x[0] for x in dat1])
    testing_set = DataPoints(X1, y1)
    pred = getPred(testing_set, training_set, optband)
    pred = np.array(pred) * col_std[0] + col_means[0]
    err = sum(np.power(pred - y1, 2))
    if seedno == 1: 
        totalerr = 0.
    totalerr = totalerr + err
    err0 = sum(np.power(y1 - np.mean(y1), 2))
    print '\n\nResults for', seedno,'::', err, totalerr, err0, err/err0
    end_time = time.time() - start_time
    print ' === time', end_time, 'seconds ==='
 
    path_to_csv = 'loess_v3_final_' + datacode + str(sep) + '.csv'
    with open(path_to_csv, 'a') as csvfile:
        fw = csv.writer(csvfile, delimiter=',',
                           quotechar='|', quoting=csv.QUOTE_MINIMAL)
        fw.writerow([seedno, err/err0, err, err0, optband,
                     int_time, end_time, results])

# In [81]: for seedno in range(1, 2):
#     ...:     print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
#     ...:     print '     Starting for seedno =', seedno
#     ...:     print '++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
#     ...:     start_time = time.time()
#     ...:     path_to_csv = '../csvfiles/' + datacode + '1f' + str(seedno) + 'a.csv'
#     ...:     dat0 = np.genfromtxt(path_to_csv, delimiter=',')
#     ...:     X0 = np.array([list(x) for x in dat0[:2]])
#     ...:     col_means = X0[0]
#     ...:     col_std = X0[1]
#     ...:
#     ...:     X0 = np.array([list(x[1:]) for x in dat0[2::sep]])
#     ...:     y0 = np.array([x[0] for x in dat0[2::sep]])
#     ...:     training_set = DataPoints(X0, y0)
#     ...:     band_list = np.logspace(1,2,101)
#     ...:
#     ...:     cvfolds = X0.shape[0]
#     ...:     #cvfolds = 50
#     ...:     optband, results = getMVCV(training_set, band_list, cvfolds=cvfolds)
#     ...:     #optband *= 1.25
#     ...:
#     ...:     print '\noptimal bandwidth is', optband
#     ...:     print 'spread of results are', list(results)
#     ...:
#     ...:
#     ...: #    %time optband, results = getCV(training_set, band_list)
#     ...: #
#     ...: #    print '\noptimal bandwidth is', optband
#     ...: #    print 'spread of results are', list(results)
#     ...:
#     ...:     X0 = np.array([list(x[1:]) for x in dat0[2::1]])
#     ...:     y0 = np.array([x[0] for x in dat0[2::1]])
#     ...:     training_set = DataPoints(X0, y0)
#     ...:
#     ...:     int_time = time.time() - start_time
#     ...:     print ' === time', int_time, 'seconds ==='
#     ...:     path_to_csv = '../csvfiles/' + datacode + '1f' + str(seedno) + 'b.csv'
#     ...:     dat1 = np.genfromtxt(path_to_csv, delimiter=',')
#     ...:     X1 = np.array([list(x[1:]) for x in dat1])
#     ...:     y1 = np.array([x[0] for x in dat1])
#     ...:     testing_set = DataPoints(X1, y1)
#     ...:     pred = getPred(testing_set, training_set, optband)
#     ...:     pred = np.array(pred) * col_std[0] + col_means[0]
#     ...:     err = sum(np.power(pred - y1, 2))
#     ...:     if seedno == 1:
#     ...:         totalerr = 0.
#     ...:     totalerr = totalerr + err
#     ...:     err0 = sum(np.power(y1 - np.mean(y1), 2))
#     ...:     print '\n\nResults for', seedno,'::', err, totalerr, err0, err/err0
#     ...:     end_time = time.time() - start_time
#     ...:     print ' === time', end_time, 'seconds ==='
#     ...:
#     ...:     path_to_csv = 'loess_v3_final_' + datacode + str(sep) + '.csv'
#     ...:     with open(path_to_csv, 'a') as csvfile:
#     ...:         fw = csv.writer(csvfile, delimiter=',',
#     ...:                            quotechar='|', quoting=csv.QUOTE_MINIMAL)
#     ...:         fw.writerow([seedno, err/err0, err, err0, optband,
#     ...:                      int_time, end_time, results])
#     ...:
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#      Starting for seedno = 1
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 10.0 45.9389971231 :: 10.2329299228 45.9271512364 :: 10.4712854805 45.9159176451 :: 10.7151930524 45.9052684056 :: 10.9647819614 45.8951761403 :: 11.220184543 45.8856141387 :: 11.481536215 45.8765564404 :: 11.7489755494 45.8679779011 :: 12.0226443462 45.8598542424 :: 12.3026877081 45.8521620878 :: 12.5892541179 45.8448789864 :: 12.8824955169 45.8379834253 :: 13.1825673856 45.8314548325 :: 13.4896288259 45.8252735727 :: 13.803842646 45.819420935 :: 14.1253754462 45.813879116 :: 14.4543977075 45.8086311985 :: 14.7910838817 45.8036611258 :: 15.1356124844 45.7989536741 :: 15.4881661891 45.7944944228 :: 15.8489319246 45.7902697228 :: 16.2181009736 45.7862666649 :: 16.5958690744 45.7824730467 :: 16.9824365246 45.7788773406 :: 17.3780082875 45.775468661 :: 17.7827941004 45.7722367325 :: 18.1970085861 45.769171859 :: 18.6208713666 45.7662648935 :: 19.0546071796 45.7635072081 :: 19.4984459976 45.7608906665 :: 19.9526231497 45.7584075964 :: 20.4173794467 45.7560507637 :: 20.8929613085 45.7538133474 :: 21.379620895 45.7516889161 :: 21.8776162395 45.7496714057 :: 22.3872113857 45.7477550977 :: 22.9086765277 45.7459345991 :: 23.4422881532 45.7442048234 :: 23.9883291902 45.7425609723 :: 24.5470891569 45.7409985189 :: 25.1188643151 45.7395131913 :: 25.7039578277 45.7381009578 :: 26.302679919 45.7367580125 :: 26.9153480393 45.7354807617 :: 27.5422870334 45.7342658116 :: 28.1838293126 45.7331099564 :: 28.8403150313 45.732010167 :: 29.5120922667 45.7309635807 :: 30.199517204 45.7299674912 :: 30.9029543251 45.7290193397 :: 31.6227766017 45.7281167063 :: 32.359365693 45.7272573012 :: 33.1131121483 45.7264389582 :: 33.8844156139 45.7256596265 :: 34.6736850453 45.7249173647 :: 35.4813389234 45.7242103344 :: 36.307805477 45.723536794 :: 37.1535229097 45.7228950935 :: 38.0189396321 45.7222836691 :: 38.9045144994 45.7217010387 :: 39.8107170553 45.7211457965 :: 40.7380277804 45.7206166099 :: 41.686938347 45.7201122143 :: 42.6579518802 45.7196314101 :: 43.651583224 45.7191730586 :: 44.6683592151 45.7187360793 :: 45.7088189615 45.7183194458 :: 46.7735141287 45.7179221839 :: 47.8630092323 45.7175433681 :: 48.9778819368 45.7171821189 :: 50.1187233627 45.716837601 :: 51.2861383991 45.7165090203 :: 52.480746025 45.7161956221 :: 53.703179637 45.7158966889 :: 54.9540873858 45.7156115383 :: 56.234132519 45.7153395215 :: 57.5439937337 45.7150800212 :: 58.8843655356 45.7148324503 :: 60.2559586074 45.71459625 :: 61.6595001861 45.7143708888 :: 63.095734448 45.7141558607 :: 64.5654229035 45.7139506839 :: 66.0693448008 45.7137549 :: 67.6082975392 45.7135680724 :: 69.1830970919 45.7133897854 :: 70.7945784384 45.713219643 :: 72.4435960075 45.7130572681 :: 74.1310241301 45.7129023016 :: 75.8577575029 45.7127544013 :: 77.6247116629 45.7126132411 :: 79.4328234724 45.7124785103 :: 81.2830516164 45.712349913 :: 83.1763771103 45.7122271669 :: 85.1138038202 45.7121100032 :: 87.0963589956 45.7119981656 :: 89.1250938134 45.7118914097 :: 91.2010839356 45.7117895026 :: 93.3254300797 45.7116922221 :: 95.4992586021 45.7115993566 :: 97.7237220956 45.7115107042 :: 100.0 45.7114260722 ::
# optimal bandwidth is 100.0
# spread of results are [45.93899712306969, 45.927151236360658, 45.915917645070436, 45.90526840561472, 45.895176140292527, 45.885614138650226, 45.876556440387091, 45.86797790110802, 45.859854242404538, 45.852162087842217, 45.844878986449103, 45.837983425277521, 45.831454832538995, 45.825273572721855, 45.819420934991136, 45.813879116049002, 45.808631198516963, 45.803661125777566, 45.798953674099678, 45.794494422763407, 45.790269722799991, 45.786266664870794, 45.782473046726828, 45.778877340617527, 45.77546866095188, 45.772236732457984, 45.76917185903806, 45.766264893473142, 45.763507208094374, 45.760890666507919, 45.758407596432434, 45.756050763687803, 45.753813347354651, 45.751688916108527, 45.749671405721784, 45.747755097715185, 45.745934599134024, 45.744204823417206, 45.742560972323801, 45.740998518877511, 45.73951319128777, 45.738100957804463, 45.736758012463078, 45.735480761676961, 45.734265811631609, 45.733109956441254, 45.732010167023958, 45.730963580656109, 45.729967491166839, 45.729019339735196, 45.728116706255015, 45.727257301231596, 45.726438958180083, 45.725659626492124, 45.724917364744464, 45.724210334418871, 45.723536794010244, 45.722895093496476, 45.722283669147529, 45.721701038652547, 45.721145796543802, 45.720616609899558, 45.720112214306674, 45.71963141006772, 45.719173058634979, 45.718736079259124, 45.718319445836528, 45.717922183944438, 45.717543368050649, 45.717182118886896, 45.716837600976532, 45.716509020304606, 45.716195622124204, 45.71589668888771, 45.715611538296606, 45.715339521463157, 45.715080021174494, 45.714832450256004, 45.714596250024847, 45.714370888830622, 45.714155860676229, 45.713950683914398, 45.71375490001612, 45.713568072405863, 45.713389785359674, 45.713219642962628, 45.713057268122562, 45.71290230163568, 45.712754401302128, 45.712613241088114, 45.712478510331955, 45.71234991299157, 45.712227166930887, 45.712110003243957, 45.711998165612535, 45.711891409697564, 45.711789502561778, 45.711692222120917, 45.711599356622941, 45.711510704154186, 45.711426072169168]
#  === time 9.76310610771 seconds ===
# 0 14 28 42 56 70 84 98 112 126 140 0 10 20 30 40 50 60 70 80 90 100
#
# Results for 1 :: 2199.67719563 2199.67719563 8503.58 0.258676603928
#  === time 12.9994299412 seconds ===
