loess_ana.R
setwd('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/loess')

ref <- read.csv('loess1a2_d8.csv', header=F)
dat <- read.csv('loess1a2_err8.csv', header=F)
# must remove lines of these files
ref <- ref[-1,]
dat <- dat[-1,]
ref <- ref[-(122:213),]
dat <- dat[-(122:213),]

dat <- as.data.frame(dat)
# qqnorm(dat[1,])
# qqline(dat[1,])

#sr <- apply(dat, 1, shapiro.test)

val  <- apply(dat, 1, quantile, probs=c(0, .001, .01, .1, .5, .9, .99, .999, 1))
i=0
i=i+1;  val[,seq(i,ncol(val),by=10)]
#looks good.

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


> i = i+1
> cat('Summary for i =', i)
Summary for i = 1
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006155   Min.   :0.02478   Min.   :0.05694   Min.   :0.1042   Min.   :0.1684   Min.   :0.2524  
 1st Qu.:0.006765   1st Qu.:0.02793   1st Qu.:0.06404   1st Qu.:0.1152   1st Qu.:0.1829   1st Qu.:0.2679  
 Median :0.007245   Median :0.02893   Median :0.06590   Median :0.1192   Median :0.1903   Median :0.2806  
 Mean   :0.007211   Mean   :0.02925   Mean   :0.06669   Mean   :0.1201   Mean   :0.1909   Mean   :0.2811  
 3rd Qu.:0.007582   3rd Qu.:0.03079   3rd Qu.:0.06925   3rd Qu.:0.1232   3rd Qu.:0.1957   3rd Qu.:0.2868  
 Max.   :0.008595   Max.   :0.03492   Max.   :0.07857   Max.   :0.1398   Max.   :0.2190   Max.   :0.3174  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4908   Min.   :0.6739   Min.   :0.9034   Min.   :0.9851   Min.   :0.9979  
 1st Qu.:0.5245   1st Qu.:0.7087   1st Qu.:0.9189   1st Qu.:0.9888   1st Qu.:0.9985  
 Median :0.5372   Median :0.7193   Median :0.9231   Median :0.9896   Median :0.9987  
 Mean   :0.5354   Mean   :0.7179   Mean   :0.9218   Mean   :0.9893   Mean   :0.9987  
 3rd Qu.:0.5421   3rd Qu.:0.7232   3rd Qu.:0.9257   3rd Qu.:0.9900   3rd Qu.:0.9989  
 Max.   :0.5828   Max.   :0.7586   Max.   :0.9389   Max.   :0.9925   Max.   :0.9992  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 2
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005641   Min.   :0.02336   Min.   :0.05448   Min.   :0.1009   Min.   :0.1632   Min.   :0.2441  
 1st Qu.:0.006238   1st Qu.:0.02549   1st Qu.:0.05834   1st Qu.:0.1057   1st Qu.:0.1701   1st Qu.:0.2513  
 Median :0.006471   Median :0.02661   Median :0.05994   Median :0.1080   Median :0.1727   Median :0.2566  
 Mean   :0.006560   Mean   :0.02667   Mean   :0.06066   Mean   :0.1098   Mean   :0.1756   Mean   :0.2607  
 3rd Qu.:0.006835   3rd Qu.:0.02762   3rd Qu.:0.06219   3rd Qu.:0.1136   3rd Qu.:0.1820   3rd Qu.:0.2686  
 Max.   :0.007840   Max.   :0.03080   Max.   :0.06880   Max.   :0.1226   Max.   :0.1940   Max.   :0.2845  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4838   Min.   :0.6650   Min.   :0.8961   Min.   :0.9850   Min.   :0.9980  
 1st Qu.:0.4975   1st Qu.:0.6859   1st Qu.:0.9107   1st Qu.:0.9876   1st Qu.:0.9984  
 Median :0.5081   Median :0.6975   Median :0.9148   Median :0.9884   Median :0.9986  
 Mean   :0.5099   Mean   :0.6968   Mean   :0.9142   Mean   :0.9882   Mean   :0.9985  
 3rd Qu.:0.5229   3rd Qu.:0.7079   3rd Qu.:0.9186   3rd Qu.:0.9891   3rd Qu.:0.9987  
 Max.   :0.5388   Max.   :0.7221   Max.   :0.9246   Max.   :0.9901   Max.   :0.9988  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 3
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006643   Min.   :0.02601   Min.   :0.05947   Min.   :0.1078   Min.   :0.1726   Min.   :0.2575  
 1st Qu.:0.007191   1st Qu.:0.02929   1st Qu.:0.06726   1st Qu.:0.1204   1st Qu.:0.1905   1st Qu.:0.2798  
 Median :0.007666   Median :0.03083   Median :0.06983   Median :0.1249   Median :0.1994   Median :0.2923  
 Mean   :0.007717   Mean   :0.03085   Mean   :0.06953   Mean   :0.1246   Mean   :0.1973   Mean   :0.2891  
 3rd Qu.:0.008178   3rd Qu.:0.03244   3rd Qu.:0.07246   3rd Qu.:0.1287   3rd Qu.:0.2025   3rd Qu.:0.2973  
 Max.   :0.009295   Max.   :0.03545   Max.   :0.07821   Max.   :0.1377   Max.   :0.2173   Max.   :0.3175  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.5039   Min.   :0.6886   Min.   :0.9105   Min.   :0.9879   Min.   :0.9985  
 1st Qu.:0.5349   1st Qu.:0.7148   1st Qu.:0.9244   1st Qu.:0.9898   1st Qu.:0.9986  
 Median :0.5478   Median :0.7307   Median :0.9273   Median :0.9905   Median :0.9989  
 Mean   :0.5454   Mean   :0.7277   Mean   :0.9271   Mean   :0.9905   Mean   :0.9989  
 3rd Qu.:0.5586   3rd Qu.:0.7384   3rd Qu.:0.9312   3rd Qu.:0.9912   3rd Qu.:0.9990  
 Max.   :0.5863   Max.   :0.7655   Max.   :0.9427   Max.   :0.9931   Max.   :0.9992  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 4
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006194   Min.   :0.02498   Min.   :0.05743   Min.   :0.1048   Min.   :0.1676   Min.   :0.2503  
 1st Qu.:0.006801   1st Qu.:0.02698   1st Qu.:0.06099   1st Qu.:0.1099   1st Qu.:0.1754   1st Qu.:0.2602  
 Median :0.007162   Median :0.02877   Median :0.06477   Median :0.1156   Median :0.1852   Median :0.2752  
 Mean   :0.007077   Mean   :0.02849   Mean   :0.06470   Mean   :0.1166   Mean   :0.1855   Mean   :0.2738  
 3rd Qu.:0.007235   3rd Qu.:0.02954   3rd Qu.:0.06718   3rd Qu.:0.1210   3rd Qu.:0.1928   3rd Qu.:0.2831  
 Max.   :0.008177   Max.   :0.03227   Max.   :0.07282   Max.   :0.1301   Max.   :0.2063   Max.   :0.3016  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4976   Min.   :0.6806   Min.   :0.9018   Min.   :0.9860   Min.   :0.9983  
 1st Qu.:0.5112   1st Qu.:0.6982   1st Qu.:0.9162   1st Qu.:0.9888   1st Qu.:0.9986  
 Median :0.5282   Median :0.7106   Median :0.9215   Median :0.9895   Median :0.9987  
 Mean   :0.5270   Mean   :0.7121   Mean   :0.9207   Mean   :0.9894   Mean   :0.9987  
 3rd Qu.:0.5402   3rd Qu.:0.7228   3rd Qu.:0.9249   3rd Qu.:0.9903   3rd Qu.:0.9989  
 Max.   :0.5625   Max.   :0.7421   Max.   :0.9326   Max.   :0.9915   Max.   :0.9991  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 5
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.006218   Min.   :0.02550   Min.   :0.05909   Min.   :0.1066   Min.   :0.1707   Min.   :0.2532  
 1st Qu.:0.006933   1st Qu.:0.02791   1st Qu.:0.06431   1st Qu.:0.1167   1st Qu.:0.1863   1st Qu.:0.2753  
 Median :0.007404   Median :0.02934   Median :0.06672   Median :0.1203   Median :0.1917   Median :0.2831  
 Mean   :0.007412   Mean   :0.02959   Mean   :0.06717   Mean   :0.1208   Mean   :0.1919   Mean   :0.2826  
 3rd Qu.:0.007758   3rd Qu.:0.03171   3rd Qu.:0.07084   3rd Qu.:0.1264   3rd Qu.:0.1996   3rd Qu.:0.2927  
 Max.   :0.008935   Max.   :0.03547   Max.   :0.07971   Max.   :0.1409   Max.   :0.2194   Max.   :0.3175  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4954   Min.   :0.6793   Min.   :0.9035   Min.   :0.9864   Min.   :0.9982  
 1st Qu.:0.5308   1st Qu.:0.7175   1st Qu.:0.9228   1st Qu.:0.9895   1st Qu.:0.9987  
 Median :0.5397   Median :0.7249   Median :0.9256   Median :0.9900   Median :0.9988  
 Mean   :0.5389   Mean   :0.7218   Mean   :0.9243   Mean   :0.9898   Mean   :0.9988  
 3rd Qu.:0.5517   3rd Qu.:0.7332   3rd Qu.:0.9298   3rd Qu.:0.9904   3rd Qu.:0.9989  
 Max.   :0.5780   Max.   :0.7522   Max.   :0.9350   Max.   :0.9919   Max.   :0.9991  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 6
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005671   Min.   :0.02303   Min.   :0.05214   Min.   :0.0942   Min.   :0.1510   Min.   :0.2266  
 1st Qu.:0.006335   1st Qu.:0.02559   1st Qu.:0.05919   1st Qu.:0.1074   1st Qu.:0.1711   1st Qu.:0.2540  
 Median :0.006723   Median :0.02751   Median :0.06330   Median :0.1141   Median :0.1813   Median :0.2680  
 Mean   :0.006740   Mean   :0.02714   Mean   :0.06167   Mean   :0.1113   Mean   :0.1781   Mean   :0.2647  
 3rd Qu.:0.007189   3rd Qu.:0.02860   3rd Qu.:0.06438   3rd Qu.:0.1160   3rd Qu.:0.1850   3rd Qu.:0.2737  
 Max.   :0.007643   Max.   :0.02993   Max.   :0.06733   Max.   :0.1209   Max.   :0.1923   Max.   :0.2846  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4593   Min.   :0.6474   Min.   :0.8889   Min.   :0.9843   Min.   :0.9982  
 1st Qu.:0.5028   1st Qu.:0.6947   1st Qu.:0.9148   1st Qu.:0.9879   1st Qu.:0.9985  
 Median :0.5226   Median :0.7051   Median :0.9171   Median :0.9888   Median :0.9987  
 Mean   :0.5166   Mean   :0.7041   Mean   :0.9175   Mean   :0.9888   Mean   :0.9987  
 3rd Qu.:0.5280   3rd Qu.:0.7144   3rd Qu.:0.9218   3rd Qu.:0.9896   3rd Qu.:0.9988  
 Max.   :0.5521   Max.   :0.7441   Max.   :0.9367   Max.   :0.9920   Max.   :0.9990  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 7
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005937   Min.   :0.02494   Min.   :0.05770   Min.   :0.1051   Min.   :0.1685   Min.   :0.2492  
 1st Qu.:0.006851   1st Qu.:0.02792   1st Qu.:0.06423   1st Qu.:0.1157   1st Qu.:0.1845   1st Qu.:0.2713  
 Median :0.007398   Median :0.02938   Median :0.06593   Median :0.1178   Median :0.1883   Median :0.2788  
 Mean   :0.007378   Mean   :0.02972   Mean   :0.06732   Mean   :0.1208   Mean   :0.1918   Mean   :0.2824  
 3rd Qu.:0.007815   3rd Qu.:0.03165   3rd Qu.:0.07073   3rd Qu.:0.1274   3rd Qu.:0.2035   3rd Qu.:0.2973  
 Max.   :0.008791   Max.   :0.03481   Max.   :0.07885   Max.   :0.1411   Max.   :0.2219   Max.   :0.3213  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4827   Min.   :0.6733   Min.   :0.9058   Min.   :0.9871   Min.   :0.9981  
 1st Qu.:0.5276   1st Qu.:0.7121   1st Qu.:0.9208   1st Qu.:0.9894   1st Qu.:0.9986  
 Median :0.5326   Median :0.7190   Median :0.9243   Median :0.9903   Median :0.9989  
 Mean   :0.5379   Mean   :0.7216   Mean   :0.9254   Mean   :0.9903   Mean   :0.9988  
 3rd Qu.:0.5549   3rd Qu.:0.7343   3rd Qu.:0.9308   3rd Qu.:0.9914   3rd Qu.:0.9990  
 Max.   :0.5848   Max.   :0.7607   Max.   :0.9393   Max.   :0.9926   Max.   :0.9992  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 8
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000            V2500            V3000       
 Min.   :0.005739   Min.   :0.02382   Min.   :0.05534   Min.   :0.1023   Min.   :0.1636   Min.   :0.2437  
 1st Qu.:0.006299   1st Qu.:0.02554   1st Qu.:0.05773   1st Qu.:0.1049   1st Qu.:0.1693   1st Qu.:0.2536  
 Median :0.006554   Median :0.02649   Median :0.06035   Median :0.1095   Median :0.1750   Median :0.2619  
 Mean   :0.006801   Mean   :0.02734   Mean   :0.06217   Mean   :0.1124   Mean   :0.1798   Mean   :0.2667  
 3rd Qu.:0.007119   3rd Qu.:0.02861   3rd Qu.:0.06493   3rd Qu.:0.1169   3rd Qu.:0.1865   3rd Qu.:0.2755  
 Max.   :0.008953   Max.   :0.03499   Max.   :0.07761   Max.   :0.1376   Max.   :0.2156   Max.   :0.3133  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4733   Min.   :0.6546   Min.   :0.8971   Min.   :0.9866   Min.   :0.9981  
 1st Qu.:0.5020   1st Qu.:0.6918   1st Qu.:0.9134   1st Qu.:0.9878   1st Qu.:0.9985  
 Median :0.5181   Median :0.7075   Median :0.9183   Median :0.9884   Median :0.9987  
 Mean   :0.5179   Mean   :0.7043   Mean   :0.9177   Mean   :0.9887   Mean   :0.9986  
 3rd Qu.:0.5310   3rd Qu.:0.7155   3rd Qu.:0.9228   3rd Qu.:0.9896   3rd Qu.:0.9988  
 Max.   :0.5747   Max.   :0.7514   Max.   :0.9341   Max.   :0.9915   Max.   :0.9991  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 9
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005920   Min.   :0.02324   Min.   :0.05175   Min.   :0.09409   Min.   :0.1530   Min.   :0.2324  
 1st Qu.:0.006768   1st Qu.:0.02760   1st Qu.:0.06162   1st Qu.:0.10998   1st Qu.:0.1754   1st Qu.:0.2597  
 Median :0.007247   Median :0.02892   Median :0.06567   Median :0.11908   Median :0.1887   Median :0.2775  
 Mean   :0.007136   Mean   :0.02854   Mean   :0.06473   Mean   :0.11656   Mean   :0.1854   Mean   :0.2735  
 3rd Qu.:0.007489   3rd Qu.:0.03007   3rd Qu.:0.06808   3rd Qu.:0.12214   3rd Qu.:0.1946   3rd Qu.:0.2849  
 Max.   :0.008035   Max.   :0.03124   Max.   :0.07101   Max.   :0.12768   Max.   :0.2022   Max.   :0.2965  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4798   Min.   :0.6764   Min.   :0.9027   Min.   :0.9863   Min.   :0.9980  
 1st Qu.:0.5010   1st Qu.:0.6841   1st Qu.:0.9109   1st Qu.:0.9874   1st Qu.:0.9985  
 Median :0.5345   Median :0.7166   Median :0.9186   Median :0.9890   Median :0.9987  
 Mean   :0.5246   Mean   :0.7081   Mean   :0.9179   Mean   :0.9888   Mean   :0.9987  
 3rd Qu.:0.5410   3rd Qu.:0.7212   3rd Qu.:0.9240   3rd Qu.:0.9902   3rd Qu.:0.9989  
 Max.   :0.5566   Max.   :0.7377   Max.   :0.9309   Max.   :0.9914   Max.   :0.9991  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 10
> summary(cs1m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500              V1000             V1500             V2000             V2500            V3000       
 Min.   :0.005515   Min.   :0.02292   Min.   :0.05257   Min.   :0.09563   Min.   :0.1539   Min.   :0.2285  
 1st Qu.:0.006152   1st Qu.:0.02474   1st Qu.:0.05706   1st Qu.:0.10369   1st Qu.:0.1656   1st Qu.:0.2465  
 Median :0.006588   Median :0.02627   Median :0.05934   Median :0.10768   Median :0.1718   Median :0.2541  
 Mean   :0.006589   Mean   :0.02624   Mean   :0.05937   Mean   :0.10709   Mean   :0.1710   Mean   :0.2535  
 3rd Qu.:0.006862   3rd Qu.:0.02742   3rd Qu.:0.06264   3rd Qu.:0.11189   3rd Qu.:0.1775   3rd Qu.:0.2622  
 Max.   :0.007506   Max.   :0.03028   Max.   :0.06763   Max.   :0.12159   Max.   :0.1915   Max.   :0.2790  
     V4000            V4500            V4900            V4990            V4999       
 Min.   :0.4544   Min.   :0.6383   Min.   :0.8919   Min.   :0.9830   Min.   :0.9978  
 1st Qu.:0.4863   1st Qu.:0.6690   1st Qu.:0.9022   1st Qu.:0.9858   1st Qu.:0.9981  
 Median :0.4982   Median :0.6857   Median :0.9078   Median :0.9873   Median :0.9984  
 Mean   :0.4966   Mean   :0.6832   Mean   :0.9076   Mean   :0.9868   Mean   :0.9983  
 3rd Qu.:0.5129   3rd Qu.:0.6978   3rd Qu.:0.9134   3rd Qu.:0.9882   3rd Qu.:0.9986  
 Max.   :0.5278   Max.   :0.7121   Max.   :0.9232   Max.   :0.9895   Max.   :0.9987  


i = i+1
cat('Summary for i =', i)
summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])

> i = i+1
> cat('Summary for i =', i)
Summary for i = 1
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002617   Min.   :0.002178   Min.   :0.007743   Min.   :0.01970   Min.   :0.04131  
 1st Qu.:0.0003514   1st Qu.:0.003129   1st Qu.:0.010343   1st Qu.:0.02498   1st Qu.:0.05136  
 Median :0.0004080   Median :0.003267   Median :0.011473   Median :0.02846   Median :0.05924  
 Mean   :0.0004183   Mean   :0.003452   Mean   :0.011989   Mean   :0.02922   Mean   :0.05931  
 3rd Qu.:0.0004618   3rd Qu.:0.003791   3rd Qu.:0.012671   3rd Qu.:0.03087   3rd Qu.:0.06352  
 Max.   :0.0006673   Max.   :0.005443   Max.   :0.018275   Max.   :0.04335   Max.   :0.08522  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07655   Min.   :0.2278   Min.   :0.4048   Min.   :0.7390   Min.   :0.9395   Min.   :0.9884  
 1st Qu.:0.09889   1st Qu.:0.2836   1st Qu.:0.4814   1st Qu.:0.7991   1st Qu.:0.9619   1st Qu.:0.9937  
 Median :0.10716   Median :0.3047   Median :0.5014   Median :0.8187   Median :0.9661   Median :0.9948  
 Mean   :0.10813   Mean   :0.3035   Mean   :0.5021   Mean   :0.8139   Mean   :0.9652   Mean   :0.9945  
 3rd Qu.:0.11393   3rd Qu.:0.3119   3rd Qu.:0.5265   3rd Qu.:0.8299   3rd Qu.:0.9700   3rd Qu.:0.9960  
 Max.   :0.15078   Max.   :0.3922   Max.   :0.6000   Max.   :0.8735   Max.   :0.9809   Max.   :0.9977  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 2
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002175   Min.   :0.001893   Min.   :0.006941   Min.   :0.01807   Min.   :0.03790  
 1st Qu.:0.0002833   1st Qu.:0.002390   1st Qu.:0.008182   1st Qu.:0.02023   1st Qu.:0.04139  
 Median :0.0003145   Median :0.002539   Median :0.008805   Median :0.02183   Median :0.04524  
 Mean   :0.0003215   Mean   :0.002666   Mean   :0.009200   Mean   :0.02276   Mean   :0.04702  
 3rd Qu.:0.0003456   3rd Qu.:0.002910   3rd Qu.:0.009783   3rd Qu.:0.02476   3rd Qu.:0.05156  
 Max.   :0.0005028   Max.   :0.003784   Max.   :0.012579   Max.   :0.03012   Max.   :0.06096  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07155   Min.   :0.2106   Min.   :0.3754   Min.   :0.7206   Min.   :0.9433   Min.   :0.9889  
 1st Qu.:0.07696   1st Qu.:0.2461   1st Qu.:0.4383   1st Qu.:0.7805   1st Qu.:0.9585   1st Qu.:0.9935  
 Median :0.08586   Median :0.2650   Median :0.4595   Median :0.7924   Median :0.9623   Median :0.9943  
 Mean   :0.08749   Mean   :0.2634   Mean   :0.4585   Mean   :0.7907   Mean   :0.9610   Mean   :0.9941  
 3rd Qu.:0.09782   3rd Qu.:0.2846   3rd Qu.:0.4823   3rd Qu.:0.8086   3rd Qu.:0.9653   3rd Qu.:0.9954  
 Max.   :0.11048   Max.   :0.3084   Max.   :0.5125   Max.   :0.8301   Max.   :0.9709   Max.   :0.9963  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 3
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0003366   Min.   :0.002564   Min.   :0.008888   Min.   :0.02215   Min.   :0.04586  
 1st Qu.:0.0004190   1st Qu.:0.003594   1st Qu.:0.012173   1st Qu.:0.02882   1st Qu.:0.05866  
 Median :0.0005052   Median :0.003947   Median :0.013279   Median :0.03322   Median :0.06698  
 Mean   :0.0004934   Mean   :0.003924   Mean   :0.013311   Mean   :0.03221   Mean   :0.06493  
 3rd Qu.:0.0005634   3rd Qu.:0.004347   3rd Qu.:0.014470   3rd Qu.:0.03494   3rd Qu.:0.07014  
 Max.   :0.0007447   Max.   :0.005368   Max.   :0.017227   Max.   :0.04276   Max.   :0.08706  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.08493   Min.   :0.2509   Min.   :0.4391   Min.   :0.7582   Min.   :0.9568   Min.   :0.9931  
 1st Qu.:0.10733   1st Qu.:0.2949   1st Qu.:0.5056   1st Qu.:0.8254   1st Qu.:0.9678   1st Qu.:0.9948  
 Median :0.11869   Median :0.3254   Median :0.5302   Median :0.8378   Median :0.9723   Median :0.9963  
 Mean   :0.11703   Mean   :0.3220   Mean   :0.5266   Mean   :0.8341   Mean   :0.9716   Mean   :0.9960  
 3rd Qu.:0.12730   3rd Qu.:0.3463   3rd Qu.:0.5515   3rd Qu.:0.8476   3rd Qu.:0.9757   3rd Qu.:0.9971  
 Max.   :0.15518   Max.   :0.4029   Max.   :0.6209   Max.   :0.8881   Max.   :0.9838   Max.   :0.9977  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 4
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002779   Min.   :0.002236   Min.   :0.007997   Min.   :0.02013   Min.   :0.04151  
 1st Qu.:0.0003344   1st Qu.:0.002731   1st Qu.:0.009424   1st Qu.:0.02315   1st Qu.:0.04776  
 Median :0.0003881   Median :0.003117   Median :0.010748   Median :0.02697   Median :0.05531  
 Mean   :0.0003940   Mean   :0.003194   Mean   :0.011029   Mean   :0.02698   Mean   :0.05500  
 3rd Qu.:0.0004257   3rd Qu.:0.003511   3rd Qu.:0.012203   3rd Qu.:0.02981   3rd Qu.:0.06034  
 Max.   :0.0005614   Max.   :0.004325   Max.   :0.014834   Max.   :0.03628   Max.   :0.07343  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07845   Min.   :0.2407   Min.   :0.4155   Min.   :0.7340   Min.   :0.9477   Min.   :0.9923  
 1st Qu.:0.08834   1st Qu.:0.2662   1st Qu.:0.4628   1st Qu.:0.8028   1st Qu.:0.9634   1st Qu.:0.9940  
 Median :0.10176   Median :0.2900   Median :0.4899   Median :0.8212   Median :0.9687   Median :0.9953  
 Mean   :0.10091   Mean   :0.2916   Mean   :0.4924   Mean   :0.8129   Mean   :0.9665   Mean   :0.9951  
 3rd Qu.:0.10969   3rd Qu.:0.3133   3rd Qu.:0.5193   3rd Qu.:0.8270   3rd Qu.:0.9714   3rd Qu.:0.9963  
 Max.   :0.13145   Max.   :0.3511   Max.   :0.5608   Max.   :0.8545   Max.   :0.9774   Max.   :0.9972  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 5
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002834   Min.   :0.002267   Min.   :0.008255   Min.   :0.02040   Min.   :0.04212  
 1st Qu.:0.0003819   1st Qu.:0.003076   1st Qu.:0.011145   1st Qu.:0.02683   1st Qu.:0.05490  
 Median :0.0004342   Median :0.003474   Median :0.011894   Median :0.02933   Median :0.06028  
 Mean   :0.0004423   Mean   :0.003551   Mean   :0.012253   Mean   :0.02984   Mean   :0.06056  
 3rd Qu.:0.0005011   3rd Qu.:0.004094   3rd Qu.:0.013682   3rd Qu.:0.03293   3rd Qu.:0.06626  
 Max.   :0.0006960   Max.   :0.005517   Max.   :0.018667   Max.   :0.04363   Max.   :0.08462  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07863   Min.   :0.2330   Min.   :0.4116   Min.   :0.7489   Min.   :0.9514   Min.   :0.9895  
 1st Qu.:0.10069   1st Qu.:0.3025   1st Qu.:0.4998   1st Qu.:0.8163   1st Qu.:0.9668   1st Qu.:0.9952  
 Median :0.11156   Median :0.3147   Median :0.5176   Median :0.8290   Median :0.9696   Median :0.9957  
 Mean   :0.11048   Mean   :0.3113   Mean   :0.5132   Mean   :0.8242   Mean   :0.9686   Mean   :0.9953  
 3rd Qu.:0.11995   3rd Qu.:0.3325   3rd Qu.:0.5418   3rd Qu.:0.8431   3rd Qu.:0.9711   3rd Qu.:0.9962  
 Max.   :0.14872   Max.   :0.3760   Max.   :0.5778   Max.   :0.8583   Max.   :0.9791   Max.   :0.9975  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 6
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002081   Min.   :0.001635   Min.   :0.005641   Min.   :0.01395   Min.   :0.02907  
 1st Qu.:0.0002986   1st Qu.:0.002492   1st Qu.:0.008641   1st Qu.:0.02093   1st Qu.:0.04375  
 Median :0.0003709   Median :0.003019   Median :0.010287   Median :0.02466   Median :0.05089  
 Mean   :0.0003483   Mean   :0.002815   Mean   :0.009716   Mean   :0.02389   Mean   :0.04947  
 3rd Qu.:0.0003954   3rd Qu.:0.003170   3rd Qu.:0.010955   3rd Qu.:0.02653   3rd Qu.:0.05382  
 Max.   :0.0004693   Max.   :0.003589   Max.   :0.012019   Max.   :0.02963   Max.   :0.06117  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.05584   Min.   :0.1852   Min.   :0.3519   Min.   :0.7021   Min.   :0.9424   Min.   :0.9923  
 1st Qu.:0.08239   1st Qu.:0.2563   1st Qu.:0.4632   1st Qu.:0.7927   1st Qu.:0.9587   1st Qu.:0.9939  
 Median :0.09539   Median :0.2785   Median :0.4727   Median :0.8020   Median :0.9635   Median :0.9949  
 Mean   :0.09238   Mean   :0.2762   Mean   :0.4766   Mean   :0.8028   Mean   :0.9640   Mean   :0.9950  
 3rd Qu.:0.09870   3rd Qu.:0.2951   3rd Qu.:0.5023   3rd Qu.:0.8202   3rd Qu.:0.9678   3rd Qu.:0.9962  
 Max.   :0.11457   Max.   :0.3515   Max.   :0.5826   Max.   :0.8735   Max.   :0.9798   Max.   :0.9971  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 7
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002494   Min.   :0.002231   Min.   :0.007988   Min.   :0.01996   Min.   :0.04130  
 1st Qu.:0.0003630   1st Qu.:0.003132   1st Qu.:0.010763   1st Qu.:0.02614   1st Qu.:0.05336  
 Median :0.0004334   Median :0.003349   Median :0.011622   Median :0.02827   Median :0.05720  
 Mean   :0.0004434   Mean   :0.003604   Mean   :0.012344   Mean   :0.02988   Mean   :0.06062  
 3rd Qu.:0.0005016   3rd Qu.:0.004275   3rd Qu.:0.014306   3rd Qu.:0.03527   3rd Qu.:0.07080  
 Max.   :0.0006964   Max.   :0.005437   Max.   :0.018716   Max.   :0.04509   Max.   :0.08941  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.07583   Min.   :0.2231   Min.   :0.4134   Min.   :0.7568   Min.   :0.9550   Min.   :0.9898  
 1st Qu.:0.10002   1st Qu.:0.2899   1st Qu.:0.4943   1st Qu.:0.8154   1st Qu.:0.9658   1st Qu.:0.9944  
 Median :0.10466   Median :0.3024   Median :0.5060   Median :0.8260   Median :0.9719   Median :0.9962  
 Mean   :0.11049   Mean   :0.3107   Mean   :0.5145   Mean   :0.8297   Mean   :0.9711   Mean   :0.9956  
 3rd Qu.:0.12563   3rd Qu.:0.3376   3rd Qu.:0.5418   3rd Qu.:0.8492   3rd Qu.:0.9755   3rd Qu.:0.9971  
 Max.   :0.15631   Max.   :0.3933   Max.   :0.6033   Max.   :0.8741   Max.   :0.9813   Max.   :0.9977  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 8
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002447   Min.   :0.002127   Min.   :0.007260   Min.   :0.01755   Min.   :0.03636  
 1st Qu.:0.0002805   1st Qu.:0.002355   1st Qu.:0.008103   1st Qu.:0.02037   1st Qu.:0.04351  
 Median :0.0003184   Median :0.002585   Median :0.009136   Median :0.02288   Median :0.04864  
 Mean   :0.0003585   Mean   :0.002891   Mean   :0.009997   Mean   :0.02467   Mean   :0.05083  
 3rd Qu.:0.0003840   3rd Qu.:0.003273   3rd Qu.:0.011062   3rd Qu.:0.02712   3rd Qu.:0.05579  
 Max.   :0.0006973   Max.   :0.005306   Max.   :0.017399   Max.   :0.04123   Max.   :0.08132  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06715   Min.   :0.1991   Min.   :0.3629   Min.   :0.7345   Min.   :0.9492   Min.   :0.9896  
 1st Qu.:0.08218   1st Qu.:0.2534   1st Qu.:0.4463   1st Qu.:0.7922   1st Qu.:0.9582   1st Qu.:0.9936  
 Median :0.09184   Median :0.2823   Median :0.4809   Median :0.8038   Median :0.9625   Median :0.9951  
 Mean   :0.09428   Mean   :0.2775   Mean   :0.4762   Mean   :0.8032   Mean   :0.9633   Mean   :0.9945  
 3rd Qu.:0.10258   3rd Qu.:0.2981   3rd Qu.:0.5031   3rd Qu.:0.8208   3rd Qu.:0.9682   3rd Qu.:0.9959  
 Max.   :0.14430   Max.   :0.3714   Max.   :0.5773   Max.   :0.8540   Max.   :0.9783   Max.   :0.9976  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 9
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002383   Min.   :0.001803   Min.   :0.006013   Min.   :0.01526   Min.   :0.03314  
 1st Qu.:0.0003225   1st Qu.:0.002661   1st Qu.:0.008814   1st Qu.:0.02164   1st Qu.:0.04476  
 Median :0.0004206   Median :0.003146   Median :0.011295   Median :0.02791   Median :0.05707  
 Mean   :0.0003951   Mean   :0.003170   Mean   :0.010938   Mean   :0.02673   Mean   :0.05447  
 3rd Qu.:0.0004559   3rd Qu.:0.003631   3rd Qu.:0.012594   3rd Qu.:0.03079   3rd Qu.:0.06195  
 Max.   :0.0005185   Max.   :0.004046   Max.   :0.014273   Max.   :0.03467   Max.   :0.06978  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.06556   Min.   :0.2262   Min.   :0.4015   Min.   :0.7462   Min.   :0.9495   Min.   :0.9898  
 1st Qu.:0.08280   1st Qu.:0.2415   1st Qu.:0.4342   1st Qu.:0.7857   1st Qu.:0.9551   1st Qu.:0.9942  
 Median :0.10550   Median :0.3000   Median :0.4944   Median :0.8036   Median :0.9649   Median :0.9950  
 Mean   :0.09971   Mean   :0.2851   Mean   :0.4803   Mean   :0.8014   Mean   :0.9634   Mean   :0.9948  
 3rd Qu.:0.11143   3rd Qu.:0.3086   3rd Qu.:0.5076   3rd Qu.:0.8237   3rd Qu.:0.9699   3rd Qu.:0.9960  
 Max.   :0.12594   Max.   :0.3425   Max.   :0.5505   Max.   :0.8477   Max.   :0.9767   Max.   :0.9975  
> 
> i = i+1
> cat('Summary for i =', i)
Summary for i = 10
> summary(cs2m[seq(i,250,by=10),c(5,10,15,20,25,30,40,45,49,49.9,49.99)*100])
      V500               V1000              V1500              V2000             V2500        
 Min.   :0.0002091   Min.   :0.001700   Min.   :0.005936   Min.   :0.01455   Min.   :0.03008  
 1st Qu.:0.0002443   1st Qu.:0.002034   1st Qu.:0.007270   1st Qu.:0.01842   1st Qu.:0.03860  
 Median :0.0003144   Median :0.002430   Median :0.008397   Median :0.02083   Median :0.04272  
 Mean   :0.0003101   Mean   :0.002461   Mean   :0.008435   Mean   :0.02074   Mean   :0.04270  
 3rd Qu.:0.0003381   3rd Qu.:0.002812   3rd Qu.:0.009582   3rd Qu.:0.02315   3rd Qu.:0.04684  
 Max.   :0.0004398   Max.   :0.003568   Max.   :0.011700   Max.   :0.02814   Max.   :0.05635  
     V3000             V4000            V4500            V4900            V4990            V4999       
 Min.   :0.05611   Min.   :0.1780   Min.   :0.3375   Min.   :0.6931   Min.   :0.9266   Min.   :0.9873  
 1st Qu.:0.07214   1st Qu.:0.2160   1st Qu.:0.3984   1st Qu.:0.7487   1st Qu.:0.9463   1st Qu.:0.9913  
 Median :0.07906   Median :0.2417   Median :0.4300   Median :0.7738   Median :0.9536   Median :0.9930  
 Mean   :0.07924   Mean   :0.2400   Mean   :0.4262   Mean   :0.7658   Mean   :0.9526   Mean   :0.9923  
 3rd Qu.:0.08768   3rd Qu.:0.2639   3rd Qu.:0.4537   3rd Qu.:0.7853   3rd Qu.:0.9617   3rd Qu.:0.9943  
 Max.   :0.10121   Max.   :0.2883   Max.   :0.4957   Max.   :0.8240   Max.   :0.9675   Max.   :0.9957  

badrow <- which(cs2m[,4999] < .98)
length(badrow)
# length 0

badrow <- which(cs2m[,4999] < .99)
length(badrow)
summary(cs2m[setdiff(1:250, badrow), 4990:4999])

> badrow <- which(cs1m[,4999] < .9975)
> length(badrow)
[1] 0
> badrow <- which(cs1m[,4999] < .998)
> length(badrow)
[1] 6
