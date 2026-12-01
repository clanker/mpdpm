loess_ana.R
setwd('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/loess')

dat <- read.csv('loess1tc_err8.csv', header=F)

dat <- as.data.frame(dat)
qqnorm(dat[1,])
qqline(dat[1,])

sr <- apply(dat, 1, shapiro.test)

apply(dat, 1, quantile, probs=c(.9, .99, .999, 1))
dat2 <- abs(dat)
for (i in 1:250){
	dat2[i,] <- sort(dat2[i,])
}

cs1 <- apply(dat2, 1, cumsum)
cs2 <- apply(dat2^2, 1, cumsum)
cs1m <- t(cs1) / cs1[5000,]
cs2m <- t(cs2) / cs2[5000,]

i=0

i = i+1
cat('Summary for i =', i)
summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])


> cat('Summary for i =', i)
Summary for i = 1
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005653   Min.   :0.02243   Min.   :0.05227   Min.   :0.09766   Min.   :0.1608   Min.   :0.2447  
 1st Qu.:0.007148   1st Qu.:0.02838   1st Qu.:0.06444   1st Qu.:0.11603   1st Qu.:0.1863   1st Qu.:0.2735  
 Median :0.007324   Median :0.02925   Median :0.06766   Median :0.12241   Median :0.1936   Median :0.2833  
 Mean   :0.007428   Mean   :0.02962   Mean   :0.06736   Mean   :0.12143   Mean   :0.1929   Mean   :0.2837  
 3rd Qu.:0.007957   3rd Qu.:0.03114   3rd Qu.:0.07132   3rd Qu.:0.12768   3rd Qu.:0.2014   3rd Qu.:0.2946  
 Max.   :0.008748   Max.   :0.03456   Max.   :0.07753   Max.   :0.13858   Max.   :0.2188   Max.   :0.3192  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4919   Min.   :0.6739   Min.   :0.9016   Min.   :0.9767   Min.   :0.9874  
 1st Qu.:0.5289   1st Qu.:0.7121   1st Qu.:0.9177   1st Qu.:0.9878   1st Qu.:0.9983  
 Median :0.5345   Median :0.7239   Median :0.9224   Median :0.9892   Median :0.9986  
 Mean   :0.5386   Mean   :0.7198   Mean   :0.9212   Mean   :0.9879   Mean   :0.9979  
 3rd Qu.:0.5514   3rd Qu.:0.7270   3rd Qu.:0.9275   3rd Qu.:0.9898   3rd Qu.:0.9988  
 Max.   :0.5853   Max.   :0.7609   Max.   :0.9393   Max.   :0.9924   Max.   :0.9992  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 2
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005039   Min.   :0.02036   Min.   :0.04671   Min.   :0.08487   Min.   :0.1358   Min.   :0.2022  
 1st Qu.:0.006339   1st Qu.:0.02590   1st Qu.:0.05868   1st Qu.:0.10556   1st Qu.:0.1696   1st Qu.:0.2549  
 Median :0.006584   Median :0.02709   Median :0.06108   Median :0.11032   Median :0.1748   Median :0.2577  
 Mean   :0.006689   Mean   :0.02694   Mean   :0.06134   Mean   :0.11092   Mean   :0.1772   Mean   :0.2627  
 3rd Qu.:0.007179   3rd Qu.:0.02804   3rd Qu.:0.06375   3rd Qu.:0.11570   3rd Qu.:0.1854   3rd Qu.:0.2748  
 Max.   :0.008448   Max.   :0.03328   Max.   :0.07386   Max.   :0.13073   Max.   :0.2057   Max.   :0.2994  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.3986   Min.   :0.5448   Min.   :0.7149   Min.   :0.7721   Min.   :0.7823  
 1st Qu.:0.5015   1st Qu.:0.6881   1st Qu.:0.9093   1st Qu.:0.9859   1st Qu.:0.9973  
 Median :0.5129   Median :0.7016   Median :0.9146   Median :0.9880   Median :0.9985  
 Mean   :0.5113   Mean   :0.6954   Mean   :0.9072   Mean   :0.9787   Mean   :0.9892  
 3rd Qu.:0.5314   3rd Qu.:0.7138   3rd Qu.:0.9205   3rd Qu.:0.9890   3rd Qu.:0.9987  
 Max.   :0.5558   Max.   :0.7363   Max.   :0.9283   Max.   :0.9904   Max.   :0.9989  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 3
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006273   Min.   :0.02481   Min.   :0.05629   Min.   :0.1021   Min.   :0.1655   Min.   :0.2506  
 1st Qu.:0.007297   1st Qu.:0.02897   1st Qu.:0.06690   1st Qu.:0.1204   1st Qu.:0.1918   1st Qu.:0.2839  
 Median :0.007685   Median :0.03174   Median :0.07197   Median :0.1281   Median :0.2032   Median :0.2968  
 Mean   :0.007702   Mean   :0.03116   Mean   :0.07068   Mean   :0.1269   Mean   :0.2009   Mean   :0.2941  
 3rd Qu.:0.008081   3rd Qu.:0.03245   3rd Qu.:0.07393   3rd Qu.:0.1311   3rd Qu.:0.2078   3rd Qu.:0.3022  
 Max.   :0.009827   Max.   :0.03853   Max.   :0.08524   Max.   :0.1499   Max.   :0.2319   Max.   :0.3309  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.5103   Min.   :0.6903   Min.   :0.8983   Min.   :0.9763   Min.   :0.9961  
 1st Qu.:0.5433   1st Qu.:0.7220   1st Qu.:0.9271   1st Qu.:0.9900   1st Qu.:0.9987  
 Median :0.5520   Median :0.7355   Median :0.9297   Median :0.9908   Median :0.9989  
 Mean   :0.5519   Mean   :0.7332   Mean   :0.9288   Mean   :0.9902   Mean   :0.9988  
 3rd Qu.:0.5648   3rd Qu.:0.7430   3rd Qu.:0.9332   3rd Qu.:0.9915   3rd Qu.:0.9990  
 Max.   :0.5901   Max.   :0.7668   Max.   :0.9434   Max.   :0.9933   Max.   :0.9993  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 4
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005966   Min.   :0.02501   Min.   :0.05769   Min.   :0.1051   Min.   :0.1699   Min.   :0.2551  
 1st Qu.:0.006964   1st Qu.:0.02821   1st Qu.:0.06363   1st Qu.:0.1153   1st Qu.:0.1846   1st Qu.:0.2717  
 Median :0.007400   Median :0.02997   Median :0.06788   Median :0.1219   Median :0.1925   Median :0.2818  
 Mean   :0.007478   Mean   :0.03016   Mean   :0.06824   Mean   :0.1226   Mean   :0.1942   Mean   :0.2853  
 3rd Qu.:0.007893   3rd Qu.:0.03135   3rd Qu.:0.06974   3rd Qu.:0.1259   3rd Qu.:0.2010   3rd Qu.:0.2946  
 Max.   :0.010185   Max.   :0.04043   Max.   :0.09045   Max.   :0.1581   Max.   :0.2434   Max.   :0.3452  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.5095   Min.   :0.6920   Min.   :0.9039   Min.   :0.9865   Min.   :0.9985  
 1st Qu.:0.5232   1st Qu.:0.7132   1st Qu.:0.9220   1st Qu.:0.9895   1st Qu.:0.9987  
 Median :0.5344   Median :0.7213   Median :0.9257   Median :0.9901   Median :0.9988  
 Mean   :0.5415   Mean   :0.7246   Mean   :0.9260   Mean   :0.9902   Mean   :0.9988  
 3rd Qu.:0.5546   3rd Qu.:0.7392   3rd Qu.:0.9314   3rd Qu.:0.9910   3rd Qu.:0.9990  
 Max.   :0.6046   Max.   :0.7726   Max.   :0.9425   Max.   :0.9929   Max.   :0.9992  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 5
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006048   Min.   :0.02510   Min.   :0.05780   Min.   :0.1056   Min.   :0.1696   Min.   :0.2512  
 1st Qu.:0.007022   1st Qu.:0.02876   1st Qu.:0.06531   1st Qu.:0.1183   1st Qu.:0.1885   1st Qu.:0.2782  
 Median :0.007233   Median :0.02946   Median :0.06789   Median :0.1229   Median :0.1945   Median :0.2855  
 Mean   :0.007477   Mean   :0.03007   Mean   :0.06829   Mean   :0.1228   Mean   :0.1948   Mean   :0.2863  
 3rd Qu.:0.008075   3rd Qu.:0.03200   3rd Qu.:0.07281   3rd Qu.:0.1314   3rd Qu.:0.2076   3rd Qu.:0.3005  
 Max.   :0.008987   Max.   :0.03499   Max.   :0.07809   Max.   :0.1384   Max.   :0.2173   Max.   :0.3157  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4909   Min.   :0.6732   Min.   :0.8976   Min.   :0.9783   Min.   :0.9895  
 1st Qu.:0.5301   1st Qu.:0.7175   1st Qu.:0.9226   1st Qu.:0.9888   1st Qu.:0.9983  
 Median :0.5429   Median :0.7309   Median :0.9271   Median :0.9898   Median :0.9987  
 Mean   :0.5430   Mean   :0.7249   Mean   :0.9247   Mean   :0.9891   Mean   :0.9981  
 3rd Qu.:0.5575   3rd Qu.:0.7400   3rd Qu.:0.9312   3rd Qu.:0.9909   3rd Qu.:0.9989  
 Max.   :0.5780   Max.   :0.7537   Max.   :0.9360   Max.   :0.9916   Max.   :0.9990  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 6
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.006020   Min.   :0.02388   Min.   :0.05416   Min.   :0.09737   Min.   :0.1552   Min.   :0.2323  
 1st Qu.:0.006463   1st Qu.:0.02629   1st Qu.:0.06061   1st Qu.:0.10922   1st Qu.:0.1727   1st Qu.:0.2582  
 Median :0.007033   Median :0.02814   Median :0.06343   Median :0.11352   Median :0.1804   Median :0.2711  
 Mean   :0.006890   Mean   :0.02764   Mean   :0.06270   Mean   :0.11316   Mean   :0.1810   Mean   :0.2689  
 3rd Qu.:0.007236   3rd Qu.:0.02892   3rd Qu.:0.06592   3rd Qu.:0.11904   3rd Qu.:0.1897   3rd Qu.:0.2794  
 Max.   :0.007810   Max.   :0.03063   Max.   :0.06814   Max.   :0.12185   Max.   :0.1948   Max.   :0.2881  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4691   Min.   :0.6562   Min.   :0.8948   Min.   :0.9781   Min.   :0.9890  
 1st Qu.:0.5116   1st Qu.:0.7036   1st Qu.:0.9162   1st Qu.:0.9880   1st Qu.:0.9984  
 Median :0.5284   Median :0.7108   Median :0.9186   Median :0.9884   Median :0.9986  
 Mean   :0.5228   Mean   :0.7095   Mean   :0.9191   Mean   :0.9883   Mean   :0.9981  
 3rd Qu.:0.5313   3rd Qu.:0.7183   3rd Qu.:0.9227   3rd Qu.:0.9895   3rd Qu.:0.9988  
 Max.   :0.5552   Max.   :0.7453   Max.   :0.9356   Max.   :0.9913   Max.   :0.9991  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 7
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006148   Min.   :0.02480   Min.   :0.05799   Min.   :0.1059   Min.   :0.1697   Min.   :0.2513  
 1st Qu.:0.007067   1st Qu.:0.02827   1st Qu.:0.06427   1st Qu.:0.1161   1st Qu.:0.1861   1st Qu.:0.2752  
 Median :0.007270   Median :0.02963   Median :0.06786   Median :0.1217   Median :0.1927   Median :0.2824  
 Mean   :0.007432   Mean   :0.03001   Mean   :0.06807   Mean   :0.1223   Mean   :0.1940   Mean   :0.2853  
 3rd Qu.:0.007915   3rd Qu.:0.03217   3rd Qu.:0.07365   3rd Qu.:0.1314   3rd Qu.:0.2065   3rd Qu.:0.3000  
 Max.   :0.008926   Max.   :0.03595   Max.   :0.08080   Max.   :0.1446   Max.   :0.2255   Max.   :0.3257  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4872   Min.   :0.6778   Min.   :0.9081   Min.   :0.9793   Min.   :0.9903  
 1st Qu.:0.5291   1st Qu.:0.7162   1st Qu.:0.9198   1st Qu.:0.9876   1st Qu.:0.9982  
 Median :0.5386   Median :0.7219   Median :0.9239   Median :0.9900   Median :0.9988  
 Mean   :0.5407   Mean   :0.7233   Mean   :0.9245   Mean   :0.9888   Mean   :0.9979  
 3rd Qu.:0.5602   3rd Qu.:0.7378   3rd Qu.:0.9321   3rd Qu.:0.9912   3rd Qu.:0.9990  
 Max.   :0.5897   Max.   :0.7633   Max.   :0.9401   Max.   :0.9928   Max.   :0.9992  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 8
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005727   Min.   :0.02331   Min.   :0.05386   Min.   :0.09797   Min.   :0.1571   Min.   :0.2330  
 1st Qu.:0.006392   1st Qu.:0.02586   1st Qu.:0.05907   1st Qu.:0.10754   1st Qu.:0.1726   1st Qu.:0.2578  
 Median :0.006876   Median :0.02746   Median :0.06238   Median :0.11331   Median :0.1815   Median :0.2694  
 Mean   :0.006958   Mean   :0.02784   Mean   :0.06338   Mean   :0.11461   Mean   :0.1829   Mean   :0.2705  
 3rd Qu.:0.007278   3rd Qu.:0.02926   3rd Qu.:0.06654   3rd Qu.:0.11973   3rd Qu.:0.1908   3rd Qu.:0.2816  
 Max.   :0.008643   Max.   :0.03406   Max.   :0.07712   Max.   :0.13764   Max.   :0.2157   Max.   :0.3134  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4572   Min.   :0.6372   Min.   :0.8786   Min.   :0.9669   Min.   :0.9841  
 1st Qu.:0.5080   1st Qu.:0.6972   1st Qu.:0.9144   1st Qu.:0.9873   1st Qu.:0.9977  
 Median :0.5224   Median :0.7065   Median :0.9190   Median :0.9883   Median :0.9984  
 Mean   :0.5226   Mean   :0.7080   Mean   :0.9174   Mean   :0.9865   Mean   :0.9971  
 3rd Qu.:0.5376   3rd Qu.:0.7202   3rd Qu.:0.9233   3rd Qu.:0.9891   3rd Qu.:0.9987  
 Max.   :0.5784   Max.   :0.7557   Max.   :0.9362   Max.   :0.9915   Max.   :0.9990  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 9
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005312   Min.   :0.02171   Min.   :0.04985   Min.   :0.0919   Min.   :0.1508   Min.   :0.2296  
 1st Qu.:0.006751   1st Qu.:0.02685   1st Qu.:0.06093   1st Qu.:0.1118   1st Qu.:0.1780   1st Qu.:0.2623  
 Median :0.007231   Median :0.02911   Median :0.06566   Median :0.1182   Median :0.1891   Median :0.2791  
 Mean   :0.007097   Mean   :0.02851   Mean   :0.06476   Mean   :0.1168   Mean   :0.1860   Mean   :0.2745  
 3rd Qu.:0.007629   3rd Qu.:0.03044   3rd Qu.:0.06830   3rd Qu.:0.1223   3rd Qu.:0.1936   3rd Qu.:0.2849  
 Max.   :0.008227   Max.   :0.03198   Max.   :0.07177   Max.   :0.1289   Max.   :0.2053   Max.   :0.3019  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4745   Min.   :0.6710   Min.   :0.8980   Min.   :0.9782   Min.   :0.9942  
 1st Qu.:0.5051   1st Qu.:0.6856   1st Qu.:0.9077   1st Qu.:0.9866   1st Qu.:0.9981  
 Median :0.5336   Median :0.7138   Median :0.9185   Median :0.9885   Median :0.9986  
 Mean   :0.5257   Mean   :0.7083   Mean   :0.9166   Mean   :0.9878   Mean   :0.9983  
 3rd Qu.:0.5396   3rd Qu.:0.7225   3rd Qu.:0.9241   3rd Qu.:0.9902   3rd Qu.:0.9987  
 Max.   :0.5638   Max.   :0.7426   Max.   :0.9314   Max.   :0.9914   Max.   :0.9991  
> i = i+1
> cat('Summary for i =', i)
Summary for i = 10
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005489   Min.   :0.02350   Min.   :0.05364   Min.   :0.09659   Min.   :0.1550   Min.   :0.2311  
 1st Qu.:0.006385   1st Qu.:0.02541   1st Qu.:0.05756   1st Qu.:0.10409   1st Qu.:0.1669   1st Qu.:0.2467  
 Median :0.006537   Median :0.02673   Median :0.06035   Median :0.10949   Median :0.1746   Median :0.2573  
 Mean   :0.006690   Mean   :0.02679   Mean   :0.06070   Mean   :0.10929   Mean   :0.1742   Mean   :0.2580  
 3rd Qu.:0.006941   3rd Qu.:0.02769   3rd Qu.:0.06235   3rd Qu.:0.11270   3rd Qu.:0.1793   3rd Qu.:0.2661  
 Max.   :0.008439   Max.   :0.03301   Max.   :0.07363   Max.   :0.13018   Max.   :0.2033   Max.   :0.2949  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4612   Min.   :0.6485   Min.   :0.8834   Min.   :0.9758   Min.   :0.9929  
 1st Qu.:0.4880   1st Qu.:0.6779   1st Qu.:0.9082   1st Qu.:0.9857   1st Qu.:0.9979  
 Median :0.5003   Median :0.6867   Median :0.9104   Median :0.9870   Median :0.9982  
 Mean   :0.5032   Mean   :0.6896   Mean   :0.9099   Mean   :0.9866   Mean   :0.9979  
 3rd Qu.:0.5165   3rd Qu.:0.7029   3rd Qu.:0.9162   3rd Qu.:0.9884   3rd Qu.:0.9986  
 Max.   :0.5450   Max.   :0.7278   Max.   :0.9282   Max.   :0.9908   Max.   :0.9988  


i = i+1
cat('Summary for i =', i)
summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])

> cat('Summary for i =', i)
Summary for i = 1
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500             V2000             V2500        
 Min.   :0.0002191   Min.   :0.001739   Min.   :0.00648   Min.   :0.01667   Min.   :0.03503  
 1st Qu.:0.0003680   1st Qu.:0.002997   1st Qu.:0.01077   1st Qu.:0.02629   1st Qu.:0.05351  
 Median :0.0004187   Median :0.003431   Median :0.01209   Median :0.03029   Median :0.06075  
 Mean   :0.0004380   Mean   :0.003491   Mean   :0.01210   Mean   :0.02960   Mean   :0.05998  
 3rd Qu.:0.0004910   3rd Qu.:0.003930   3rd Qu.:0.01371   3rd Qu.:0.03272   3rd Qu.:0.06604  
 Max.   :0.0006890   Max.   :0.005301   Max.   :0.01782   Max.   :0.04290   Max.   :0.08613  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06539   Min.   :0.1913   Min.   :0.3252   Min.   :0.5466   Min.   :0.6576   Min.   :0.6846  
 1st Qu.:0.10177   1st Qu.:0.2914   1st Qu.:0.4832   1st Qu.:0.7910   1st Qu.:0.9537   1st Qu.:0.9913  
 Median :0.10777   Median :0.3040   Median :0.5079   Median :0.8153   Median :0.9642   Median :0.9945  
 Mean   :0.10904   Mean   :0.3034   Mean   :0.4970   Mean   :0.7972   Mean   :0.9428   Mean   :0.9768  
 3rd Qu.:0.11963   3rd Qu.:0.3216   3rd Qu.:0.5347   3rd Qu.:0.8342   3rd Qu.:0.9680   3rd Qu.:0.9955  
 Max.   :0.15363   Max.   :0.3979   Max.   :0.6058   Max.   :0.8748   Max.   :0.9806   Max.   :0.9978  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 2
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000               V1500               V2000              V2500          
 Min.   :1.403e-06   Min.   :1.168e-05   Min.   :4.126e-05   Min.   :0.000103   Min.   :0.0002126  
 1st Qu.:2.941e-04   1st Qu.:2.386e-03   1st Qu.:8.129e-03   1st Qu.:0.020167   1st Qu.:0.0416933  
 Median :3.264e-04   Median :2.602e-03   Median :8.901e-03   Median :0.022009   Median :0.0457937  
 Mean   :3.312e-04   Mean   :2.685e-03   Mean   :9.296e-03   Mean   :0.022926   Mean   :0.0472053  
 3rd Qu.:3.712e-04   3rd Qu.:3.063e-03   3rd Qu.:1.071e-02   3rd Qu.:0.026944   3rd Qu.:0.0566555  
 Max.   :5.867e-04   Max.   :4.600e-03   Max.   :1.503e-02   Max.   :0.035478   Max.   :0.0709257  
     V3000               V4000              V4500              V4900              V4990         
 Min.   :0.0003986   Min.   :0.001226   Min.   :0.002132   Min.   :0.003676   Min.   :0.004449  
 1st Qu.:0.0796086   1st Qu.:0.241531   1st Qu.:0.432150   1st Qu.:0.762395   1st Qu.:0.939976  
 Median :0.0862479   Median :0.262637   Median :0.459286   Median :0.794630   Median :0.957829  
 Mean   :0.0875270   Mean   :0.259582   Mean   :0.445623   Mean   :0.754927   Mean   :0.911126  
 3rd Qu.:0.1027663   3rd Qu.:0.291893   3rd Qu.:0.490193   3rd Qu.:0.811717   3rd Qu.:0.965748  
 Max.   :0.1261845   Max.   :0.335522   Max.   :0.541125   Max.   :0.838898   Max.   :0.971932  
     V4999        
 Min.   :0.00471  
 1st Qu.:0.98111  
 Median :0.99308  
 Mean   :0.94463  
 3rd Qu.:0.99462  
 Max.   :0.99608  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 3
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500             V2000             V2500        
 Min.   :0.0002933   Min.   :0.002309   Min.   :0.00800   Min.   :0.01995   Min.   :0.04293  
 1st Qu.:0.0004294   1st Qu.:0.003537   1st Qu.:0.01210   1st Qu.:0.02964   1st Qu.:0.06149  
 Median :0.0005041   Median :0.004261   Median :0.01462   Median :0.03515   Median :0.06951  
 Mean   :0.0005039   Mean   :0.004100   Mean   :0.01406   Mean   :0.03405   Mean   :0.06849  
 3rd Qu.:0.0005692   3rd Qu.:0.004575   3rd Qu.:0.01531   3rd Qu.:0.03695   3rd Qu.:0.07437  
 Max.   :0.0008697   Max.   :0.006653   Max.   :0.02172   Max.   :0.05042   Max.   :0.09636  
     V3000            V4000            V4500            V4900            V4990            V4999       
 Min.   :0.0802   Min.   :0.2311   Min.   :0.3935   Min.   :0.6675   Min.   :0.8408   Min.   :0.9632  
 1st Qu.:0.1137   1st Qu.:0.3117   1st Qu.:0.5163   1st Qu.:0.8346   1st Qu.:0.9690   1st Qu.:0.9949  
 Median :0.1235   Median :0.3336   Median :0.5474   Median :0.8435   Median :0.9736   Median :0.9965  
 Mean   :0.1229   Mean   :0.3326   Mean   :0.5376   Mean   :0.8365   Mean   :0.9676   Mean   :0.9947  
 3rd Qu.:0.1344   3rd Qu.:0.3547   3rd Qu.:0.5617   3rd Qu.:0.8565   3rd Qu.:0.9773   3rd Qu.:0.9971  
 Max.   :0.1633   Max.   :0.4086   Max.   :0.6240   Max.   :0.8902   Max.   :0.9847   Max.   :0.9981  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 4
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002653   Min.   :0.002376   Min.   :0.008408   Min.   :0.02108   Min.   :0.04463  
 1st Qu.:0.0003722   1st Qu.:0.003067   1st Qu.:0.010462   1st Qu.:0.02586   1st Qu.:0.05278  
 Median :0.0004437   Median :0.003581   Median :0.012200   Median :0.02956   Median :0.05901  
 Mean   :0.0004615   Mean   :0.003768   Mean   :0.012846   Mean   :0.03116   Mean   :0.06280  
 3rd Qu.:0.0005035   3rd Qu.:0.003951   3rd Qu.:0.013802   3rd Qu.:0.03379   3rd Qu.:0.06772  
 Max.   :0.0009700   Max.   :0.007685   Max.   :0.025580   Max.   :0.05816   Max.   :0.10979  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.08524   Min.   :0.2514   Min.   :0.4274   Min.   :0.7408   Min.   :0.9500   Min.   :0.9935  
 1st Qu.:0.09700   1st Qu.:0.2908   1st Qu.:0.4956   1st Qu.:0.8172   1st Qu.:0.9674   1st Qu.:0.9948  
 Median :0.10589   Median :0.3058   Median :0.5150   Median :0.8271   Median :0.9711   Median :0.9957  
 Mean   :0.11365   Mean   :0.3164   Mean   :0.5207   Mean   :0.8306   Mean   :0.9707   Mean   :0.9957  
 3rd Qu.:0.12186   3rd Qu.:0.3448   3rd Qu.:0.5561   3rd Qu.:0.8452   3rd Qu.:0.9752   3rd Qu.:0.9967  
 Max.   :0.18333   Max.   :0.4232   Max.   :0.6237   Max.   :0.8806   Max.   :0.9831   Max.   :0.9980  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 5
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002554   Min.   :0.001986   Min.   :0.006655   Min.   :0.01614   Min.   :0.03304  
 1st Qu.:0.0003924   1st Qu.:0.003188   1st Qu.:0.011348   1st Qu.:0.02787   1st Qu.:0.05688  
 Median :0.0004240   Median :0.003542   Median :0.012451   Median :0.03075   Median :0.06254  
 Mean   :0.0004574   Mean   :0.003699   Mean   :0.012752   Mean   :0.03100   Mean   :0.06263  
 3rd Qu.:0.0005438   3rd Qu.:0.004219   3rd Qu.:0.014664   3rd Qu.:0.03605   3rd Qu.:0.07189  
 Max.   :0.0006899   Max.   :0.005278   Max.   :0.017878   Max.   :0.04218   Max.   :0.08362  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06135   Min.   :0.1914   Min.   :0.3417   Min.   :0.6025   Min.   :0.7364   Min.   :0.7662  
 1st Qu.:0.10347   1st Qu.:0.3023   1st Qu.:0.4992   1st Qu.:0.8109   1st Qu.:0.9619   1st Qu.:0.9905  
 Median :0.11463   Median :0.3272   Median :0.5265   Median :0.8318   Median :0.9665   Median :0.9949  
 Mean   :0.11360   Mean   :0.3152   Mean   :0.5148   Mean   :0.8164   Mean   :0.9554   Mean   :0.9829  
 3rd Qu.:0.12584   3rd Qu.:0.3441   3rd Qu.:0.5532   3rd Qu.:0.8517   3rd Qu.:0.9734   3rd Qu.:0.9960  
 Max.   :0.14810   Max.   :0.3785   Max.   :0.5839   Max.   :0.8618   Max.   :0.9770   Max.   :0.9972  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 6
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002319   Min.   :0.001828   Min.   :0.006328   Min.   :0.01542   Min.   :0.03168  
 1st Qu.:0.0003083   1st Qu.:0.002468   1st Qu.:0.008662   1st Qu.:0.02147   1st Qu.:0.04562  
 Median :0.0003569   Median :0.002856   Median :0.009885   Median :0.02468   Median :0.05227  
 Mean   :0.0003624   Mean   :0.002924   Mean   :0.010065   Mean   :0.02476   Mean   :0.05126  
 3rd Qu.:0.0004047   3rd Qu.:0.003355   3rd Qu.:0.011478   3rd Qu.:0.02788   3rd Qu.:0.05663  
 Max.   :0.0004707   Max.   :0.003739   Max.   :0.012657   Max.   :0.03100   Max.   :0.06410  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06059   Min.   :0.1998   Min.   :0.3709   Min.   :0.5956   Min.   :0.7038   Min.   :0.7325  
 1st Qu.:0.08689   1st Qu.:0.2680   1st Qu.:0.4708   1st Qu.:0.7901   1st Qu.:0.9584   1st Qu.:0.9926  
 Median :0.09984   Median :0.2879   Median :0.4822   Median :0.8028   Median :0.9622   Median :0.9943  
 Mean   :0.09572   Mean   :0.2830   Mean   :0.4825   Mean   :0.7987   Mean   :0.9513   Mean   :0.9820  
 3rd Qu.:0.10362   3rd Qu.:0.3017   3rd Qu.:0.5059   3rd Qu.:0.8205   3rd Qu.:0.9681   3rd Qu.:0.9954  
 Max.   :0.11807   Max.   :0.3531   Max.   :0.5809   Max.   :0.8669   Max.   :0.9763   Max.   :0.9972  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 7
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500             V2000             V2500        
 Min.   :0.0002686   Min.   :0.002201   Min.   :0.00819   Min.   :0.02054   Min.   :0.04239  
 1st Qu.:0.0003794   1st Qu.:0.002991   1st Qu.:0.01020   1st Qu.:0.02529   1st Qu.:0.05307  
 Median :0.0004162   Median :0.003553   Median :0.01239   Median :0.02988   Median :0.05991  
 Mean   :0.0004446   Mean   :0.003634   Mean   :0.01247   Mean   :0.03024   Mean   :0.06123  
 3rd Qu.:0.0004820   3rd Qu.:0.003865   3rd Qu.:0.01328   3rd Qu.:0.03228   3rd Qu.:0.06436  
 Max.   :0.0007282   Max.   :0.005872   Max.   :0.01972   Max.   :0.04751   Max.   :0.09213  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07809   Min.   :0.2303   Min.   :0.4177   Min.   :0.6415   Min.   :0.7416   Min.   :0.7640  
 1st Qu.:0.09846   1st Qu.:0.2869   1st Qu.:0.4819   1st Qu.:0.8079   1st Qu.:0.9573   1st Qu.:0.9917  
 Median :0.10856   Median :0.3065   Median :0.5078   Median :0.8218   Median :0.9698   Median :0.9952  
 Mean   :0.11116   Mean   :0.3084   Mean   :0.5074   Mean   :0.8109   Mean   :0.9482   Mean   :0.9767  
 3rd Qu.:0.11517   3rd Qu.:0.3189   3rd Qu.:0.5352   3rd Qu.:0.8517   3rd Qu.:0.9748   3rd Qu.:0.9968  
 Max.   :0.16058   Max.   :0.3994   Max.   :0.6049   Max.   :0.8794   Max.   :0.9827   Max.   :0.9979  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 8
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0001485   Min.   :0.001187   Min.   :0.004311   Min.   :0.01076   Min.   :0.02232  
 1st Qu.:0.0002833   1st Qu.:0.002423   1st Qu.:0.008499   1st Qu.:0.02097   1st Qu.:0.04409  
 Median :0.0003606   Median :0.002760   Median :0.009465   Median :0.02361   Median :0.04961  
 Mean   :0.0003682   Mean   :0.002951   Mean   :0.010232   Mean   :0.02524   Mean   :0.05172  
 3rd Qu.:0.0004258   3rd Qu.:0.003408   3rd Qu.:0.011762   3rd Qu.:0.02871   3rd Qu.:0.05881  
 Max.   :0.0006391   Max.   :0.005119   Max.   :0.017570   Max.   :0.04199   Max.   :0.08256  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.04137   Min.   :0.1260   Min.   :0.2341   Min.   :0.4679   Min.   :0.5640   Min.   :0.5849  
 1st Qu.:0.08392   1st Qu.:0.2567   1st Qu.:0.4542   1st Qu.:0.7829   1st Qu.:0.9506   1st Qu.:0.9846  
 Median :0.09492   Median :0.2815   Median :0.4827   Median :0.8050   Median :0.9594   Median :0.9931  
 Mean   :0.09525   Mean   :0.2764   Mean   :0.4684   Mean   :0.7741   Mean   :0.9214   Mean   :0.9591  
 3rd Qu.:0.10798   3rd Qu.:0.3054   3rd Qu.:0.5052   3rd Qu.:0.8225   3rd Qu.:0.9643   3rd Qu.:0.9954  
 Max.   :0.14596   Max.   :0.3813   Max.   :0.5902   Max.   :0.8624   Max.   :0.9759   Max.   :0.9970  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 9
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0001889   Min.   :0.001581   Min.   :0.005594   Min.   :0.01451   Min.   :0.03192  
 1st Qu.:0.0003444   1st Qu.:0.002563   1st Qu.:0.009225   1st Qu.:0.02249   1st Qu.:0.04625  
 Median :0.0004004   Median :0.003279   Median :0.011191   Median :0.02813   Median :0.05730  
 Mean   :0.0003939   Mean   :0.003161   Mean   :0.010909   Mean   :0.02677   Mean   :0.05468  
 3rd Qu.:0.0004723   3rd Qu.:0.003684   3rd Qu.:0.012298   3rd Qu.:0.02988   3rd Qu.:0.06090  
 Max.   :0.0005697   Max.   :0.004208   Max.   :0.014459   Max.   :0.03566   Max.   :0.07310  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06300   Min.   :0.2053   Min.   :0.3773   Min.   :0.6722   Min.   :0.8426   Min.   :0.9220  
 1st Qu.:0.08464   1st Qu.:0.2469   1st Qu.:0.4338   1st Qu.:0.7645   1st Qu.:0.9474   1st Qu.:0.9902  
 Median :0.10423   Median :0.2926   Median :0.4897   Median :0.7985   Median :0.9597   Median :0.9943  
 Mean   :0.10007   Mean   :0.2845   Mean   :0.4765   Mean   :0.7906   Mean   :0.9530   Mean   :0.9896  
 3rd Qu.:0.11134   3rd Qu.:0.3114   3rd Qu.:0.5143   3rd Qu.:0.8232   3rd Qu.:0.9709   3rd Qu.:0.9955  
 Max.   :0.13279   Max.   :0.3543   Max.   :0.5592   Max.   :0.8486   Max.   :0.9768   Max.   :0.9974  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 10
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0001977   Min.   :0.001812   Min.   :0.006222   Min.   :0.01514   Min.   :0.03155  
 1st Qu.:0.0002616   1st Qu.:0.002071   1st Qu.:0.007281   1st Qu.:0.01787   1st Qu.:0.03729  
 Median :0.0003235   Median :0.002595   Median :0.008903   Median :0.02197   Median :0.04432  
 Mean   :0.0003258   Mean   :0.002616   Mean   :0.008983   Mean   :0.02194   Mean   :0.04498  
 3rd Qu.:0.0003632   3rd Qu.:0.002784   3rd Qu.:0.009814   3rd Qu.:0.02414   3rd Qu.:0.04922  
 Max.   :0.0005475   Max.   :0.004238   Max.   :0.014096   Max.   :0.03308   Max.   :0.06472  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.05946   Min.   :0.1839   Min.   :0.3208   Min.   :0.6029   Min.   :0.8146   Min.   :0.8915  
 1st Qu.:0.07125   1st Qu.:0.2312   1st Qu.:0.4283   1st Qu.:0.7600   1st Qu.:0.9428   1st Qu.:0.9886  
 Median :0.08125   Median :0.2437   Median :0.4346   Median :0.7774   Median :0.9535   Median :0.9902  
 Mean   :0.08323   Mean   :0.2491   Mean   :0.4376   Mean   :0.7690   Mean   :0.9465   Mean   :0.9857  
 3rd Qu.:0.09147   3rd Qu.:0.2708   3rd Qu.:0.4667   3rd Qu.:0.7915   3rd Qu.:0.9620   3rd Qu.:0.9950  
 Max.   :0.11670   Max.   :0.3204   Max.   :0.5271   Max.   :0.8387   Max.   :0.9736   Max.   :0.9957  

