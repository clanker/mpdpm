#______________________________________________________________________________________________
#Results refinement (due to a few observations being outside of response range): 
#______________________________________________________________________________________________
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/sim_repository")
####
# Data set CH
####
load("datasets/ch/R/run_v3C_ch_altD5A.Rdata")
pred1 <- as.data.frame(pred)
load("datasets/ch/R/run_v3C_ch_altD5B.Rdata")
pred1 <- rbind(pred1, as.data.frame(pred))

load("datasets/ch/R/run_v3C_ch_altC5.Rdata")
pred2 <- as.data.frame(pred)
all(pred1$truth == pred2$truth)

load("datasets/ch/R/run_v3C_ch.Rdata")
pred3 <- as.data.frame(pred)
all(pred1$truth == pred3$truth)

pred <- pred3[,-1]
names(pred) <- c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
pred$rf <- pred2$pred2
pred$lm.rr <- pred2$pred3
pred$knn <- pred2$pred4
pred$mpdpm <- pred1$pred6

a <- read.csv("datasets/ch/GMM/ch_gmm_pred.csv",header=F)
pred$gmm <- a$V1

a <- read.csv("datasets/ch/LLR/llr_pred_v3P_ch.csv",header=F)
all(pred$truth == a$V2)
pred$llr <- a$V3

s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
          rf        lm.rr          knn        mpdpm         dpmg          gmm          llr 
4.726773e+13 1.081528e+14 7.571924e+13 4.718878e+13 6.824577e+13 5.250184e+13 7.652881e+13 

sqrt(s/nrow(pred))
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
47855.02 72387.58 60568.70 47815.04 57502.01 50435.05 60891.63 

apply(pred, 2, min)
   truth         rf      lm.rr        knn      mpdpm       dpmg        gmm        llr 
14999.00   46208.87 -376068.74   47671.43  -74315.11 -132772.22  -79996.00 -610271.62 
apply(pred, 2, max)
   truth        rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
500999.0  500624.4  521534.1  500772.1  606988.3  612071.9  581240.0 1111894.3 
for (i in 2:ncol(pred)){
	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
}
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
          rf        lm.rr          knn        mpdpm         dpmg          gmm          llr 
4.726773e+13 1.037679e+14 7.571924e+13 4.710043e+13 6.788909e+13 5.237160e+13 7.220349e+13 

sqrt(s/nrow(pred))
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
47855.02 70904.98 60568.70 47770.26 57351.55 50372.45 59145.85 

round(cor(log(pred)),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
truth 1.000 0.918 0.725 0.860 0.915 0.865 0.900 0.839
rf    0.918 1.000 0.780 0.934 0.956 0.921 0.943 0.900
lm.rr 0.725 0.780 1.000 0.789 0.800 0.844 0.783 0.871
knn   0.860 0.934 0.789 1.000 0.920 0.915 0.905 0.902
mpdpm 0.915 0.956 0.800 0.920 1.000 0.945 0.963 0.907
dpmg  0.865 0.921 0.844 0.915 0.945 1.000 0.935 0.926
gmm   0.900 0.943 0.783 0.905 0.963 0.935 1.000 0.890
llr   0.839 0.900 0.871 0.902 0.907 0.926 0.890 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
bestmethod <- c(2:4,6:8)[which.min(s[c(1:3,5:7)])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                 lm.rr          knn        mpdpm         dpmg          gmm          llr
minimum   6.610696e-05 6.610696e-05    0.5044337    0.1361344    0.3917888   0.04815861
objective 4.726795e+13 4.726784e+13 4.246718e+13 4.674258e+13 4.364779e+13 4.720373e+13
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
   lm.rr      knn    mpdpm     dpmg      gmm      llr 
47855.14 47855.08 45359.88 47588.44 45986.07 47822.61 

sum((pred$truth - .4*pred$rf - .3*pred$mpdpm - .3*pred$gmm)^2)
[1] 4.23754e+13
sum((pred$truth - .3*pred$rf - .4*pred$mpdpm - .3*pred$gmm)^2)
[1] 4.263968e+13
sum((pred$truth - .3*pred$rf - .3*pred$mpdpm - .4*pred$gmm)^2)
[1] 4.302529e+13

sum((pred$truth - 1/3*(pred$rf + pred$mpdpm + pred$gmm))^2)
[1] 4.261716e+13

pred$mix1 <- .1 * (6*pred$rf + 4*pred$gmm)
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
          rf        lm.rr          knn        mpdpm         dpmg          gmm          llr         mix1 
4.726773e+13 1.037679e+14 7.571924e+13 4.710043e+13 6.788909e+13 5.237160e+13 7.220349e+13 4.364938e+13 
# mix1 RMSE: 45987.
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                    rf        lm.rr          knn        mpdpm         dpmg          gmm          llr
minimum     0.02052808 6.610696e-05 6.610696e-05    0.3479188 6.610696e-05 6.610696e-05 6.610696e-05
objective 4.364779e+13  4.36501e+13  4.36498e+13 4.227596e+13 4.364959e+13 4.364939e+13 4.364965e+13
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
45986.07 45987.29 45987.13 45257.64 45987.02 45986.91 45987.05 
# equivalent R2 of 50/50 mix of RF and MPDPM is .8456.
#     best mix yields R2 of .8413 without MPDPM
# Note that this analysis uses inferior features than those results in HTF.


####
# Data set CC
####
dir("datasets/cc/R")
load("datasets/cc/R/run_v3_cc_D5A.Rdata")
pred1 <- as.data.frame(pred)
load("datasets/cc/R/run_v3_cc_D5B.Rdata")
pred1 <- rbind(pred1, as.data.frame(pred))
load("datasets/cc/R/run_v3_cc_D5C.Rdata")
pred1 <- rbind(pred1, as.data.frame(pred))

load("datasets/cc/R/run_v3C_cc_altC5.Rdata")
pred2 <- as.data.frame(pred)
all(pred1$truth == pred2$truth)

load("datasets/cc/R/run_v3_cc.Rdata")
pred3 <- as.data.frame(pred)
load("datasets/cc/R/run_v3_cc2.Rdata")
pred3 <- rbind(pred3, as.data.frame(pred))
all(pred1$truth == pred3$truth)

pred <- pred3[,-1]
names(pred) <- c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
pred$rf <- pred2$pred2
pred$lm.rr <- pred2$pred3
pred$knn <- pred2$pred4
pred$mpdpm <- pred1$pred6

a <- read.csv("datasets/cc/GMM/cc_gmm_pred.csv",header=F)
pred$gmm <- a$V1

a <- read.csv("datasets/cc/LLR/llr_pred_v3P_cc.csv",header=F)
all(pred$truth == a$V2)
pred$llr <- a$V3

s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
     rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
93934.7 198989.0 132279.5 118779.6 161817.0 134454.4 122102.4 

sqrt(s/nrow(pred))
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
3.133303 4.560411 3.718225 3.523387 4.112458 3.748667 3.572330 

apply(pred, 2, min)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
420.2600 426.5585 420.9940 426.5460 424.9412 427.0473 424.6800 422.1137 
apply(pred, 2, max)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
495.7600 494.6688 493.5463 494.9920 496.9709 495.0035 502.6900 496.1590 

# for (i in 2:ncol(pred)){
# 	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
# 	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
# }
# s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
# names(s) <- names(pred)[-1]
# s
# sqrt(s/nrow(pred))

round(cor(pred),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
truth 1.000 0.983 0.964 0.976 0.978 0.971 0.976 0.978
rf    0.983 1.000 0.983 0.993 0.994 0.990 0.992 0.995
lm.rr 0.964 0.983 1.000 0.979 0.985 0.993 0.984 0.985
knn   0.976 0.993 0.979 1.000 0.990 0.987 0.989 0.993
mpdpm 0.978 0.994 0.985 0.990 1.000 0.992 0.994 0.994
dpmg  0.971 0.990 0.993 0.987 0.992 1.000 0.991 0.991
gmm   0.976 0.992 0.984 0.989 0.994 0.991 1.000 0.992
llr   0.978 0.995 0.985 0.993 0.994 0.991 0.992 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
bestmethod <- c(2:4,6:8)[which.min(s[c(1:3,5:7)])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                 lm.rr          knn      mpdpm         dpmg         gmm          llr
minimum   6.610696e-05 6.610696e-05 0.08722122 6.610696e-05 0.002310579 6.610696e-05
objective     93935.79     93934.82   93705.76     93935.83    93934.49     93934.89
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
   lm.rr      knn    mpdpm     dpmg      gmm      llr 
3.133322 3.133305 3.129483 3.133322 3.133300 3.133306 


####
# Data set CS
####
dir("datasets/cs/R")
load("datasets/cs/R/run_v3C_cs_D5.Rdata")
pred1 <- as.data.frame(pred)

load("datasets/cs/R/run_v3C_cs_altC5.Rdata")
pred2 <- as.data.frame(pred)
all(pred1$truth == pred2$truth)

load("datasets/cs/R/run_v3_cs.Rdata")
pred3 <- as.data.frame(pred)
# all(pred1$truth == pred3$truth)

pred <- pred3
pred[,1] <- pred1$truth
names(pred) <- c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
pred$rf <- pred2$pred2
pred$lm.rr <- pred2$pred3
pred$knn <- pred2$pred4
pred$mpdpm <- pred1$pred6
pred$dpmg <- pred1$pred7

a <- read.csv("datasets/cs/GMM/cs_gmm_pred.csv",header=F)
pred$gmm <- a$V1

a <- read.csv("datasets/cs/LLR/llr_pred_v3P_cs.csv",header=F)
all(pred$truth == a$V2)
pred$llr <- a$V3

s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
154760.8 170280.8 178524.1 156539.4 162383.2 154475.3 154301.6 

sqrt(s/nrow(pred))
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
12.25778 12.85773 13.16527 12.32802 12.55602 12.24647 12.23958 

apply(pred, 2, min)
   truth        rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
2.330000 14.050590 14.499976 11.075000  9.517362 11.562315  9.365500 10.090654 
apply(pred, 2, max)
   truth        rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
82.60000  65.37237  65.24709  73.98500  80.61223  66.71684 105.69000  98.38694 

# for (i in 2:ncol(pred)){
# 	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
# 	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
# }
# s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
# names(s) <- names(pred)[-1]
# s
# sqrt(s/nrow(pred))

round(cor(pred),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
truth 1.000 0.679 0.638 0.630 0.682 0.659 0.682 0.682
rf    0.679 1.000 0.886 0.936 0.952 0.929 0.930 0.957
lm.rr 0.638 0.886 1.000 0.800 0.832 0.962 0.877 0.889
knn   0.630 0.936 0.800 1.000 0.938 0.843 0.887 0.921
mpdpm 0.682 0.952 0.832 0.938 1.000 0.871 0.928 0.942
dpmg  0.659 0.929 0.962 0.843 0.871 1.000 0.909 0.933
gmm   0.682 0.930 0.877 0.887 0.928 0.909 1.000 0.946
llr   0.682 0.957 0.889 0.921 0.942 0.933 0.946 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                 rf     lm.rr        knn     mpdpm     dpmg       gmm
minimum   0.4822638 0.2475333 0.03294011 0.4441013 0.294424 0.4949404
objective  151290.8  152362.5   154273.5  150353.8 152597.7  150095.6
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
      rf    lm.rr      knn    mpdpm     dpmg      gmm 
12.11958 12.16243 12.23847 12.08199 12.17182 12.07162 

pred$mix1 <- .5 * (pred$llr + pred$gmm)
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr     mix1 
154760.8 170280.8 178524.1 156539.4 162383.2 154475.3 154301.6 150096.0 
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                 rf     lm.rr          knn     mpdpm      dpmg          gmm        llr
minimum   0.3190172 0.1594516 6.610696e-05 0.3211561 0.1781837 6.610696e-05 0.01011914
objective  148784.5  149342.6     150096.1  148238.1  149489.9     150096.1   150095.6
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
12.01878 12.04129 12.07164 11.99669 12.04723 12.07163 12.07162 
pred$mix2 <- (1/3) * (pred$rf + pred$llr + pred$gmm)
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr     mix1     mix2 
154760.8 170280.8 178524.1 156539.4 162383.2 154475.3 154301.6 150096.0 148787.1 
# Mix2 RMSE: 12.0189
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                    rf      lm.rr          knn     mpdpm       dpmg       gmm          llr       mix1
minimum   6.610696e-05 0.09064145 6.610696e-05 0.2467203 0.07367673 0.1014295 6.610696e-05 0.04294837
objective     148787.1   148571.4     148787.6  147855.6   148700.6  148713.7     148787.2   148784.5
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr     mix1 
12.01888 12.01017 12.01890 11.98120 12.01539 12.01592 12.01889 12.01878 


####
# Data set WQ
####
dir("datasets/wq/R")
load("datasets/wq/R/run_v3C_wq_D5.Rdata")
pred1 <- as.data.frame(pred)

load("datasets/wq/R/run_v3C_wq_altC5.Rdata")
pred2 <- as.data.frame(pred)
all(pred1$truth == pred2$truth)

pred <- cbind(pred2, pred1)
pred <- pred[,c(2:5,8:9)]
# load("datasets/wq/R/run_v3_wq.Rdata")
# pred3 <- as.data.frame(pred)
# all(pred1$truth == pred3[,1])

names(pred) <- c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
# pred$rf <- pred2$pred2
# pred$lm.rr <- pred2$pred3
# pred$knn <- pred2$pred4
# pred$mpdpm <- pred1$pred6
# pred$dpmg <- pred1$pred7

a <- read.csv("datasets/wq/GMM/wq_gmm_pred.csv",header=F)
pred$gmm <- a$V1

a <- read.csv("datasets/wq/LLR/llr_pred_v3P_wq.csv",header=F)
all(pred$truth == a$V2)
pred$llr <- a$V3

s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
372.1764 608.8768 596.2692 361.0991 436.5975 455.0101 351.5002 

sqrt(s/nrow(pred))
       rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
0.4824476 0.6170786 0.6106564 0.4752137 0.5225362 0.5334409 0.4688550 

apply(pred, 2, min)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
8.400000 9.052500 8.217210 8.866667 8.691783 8.004525 8.516000 8.502598 
apply(pred, 2, max)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
14.90000 13.89438 14.45513 14.00000 13.97255 13.81186 14.68200 14.82021 

# for (i in 2:ncol(pred)){
# 	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
# 	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
# }
# s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
# names(s) <- names(pred)[-1]
# s
# sqrt(s/nrow(pred))

round(cor(pred),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
truth 1.000 0.895 0.815 0.820 0.895 0.871 0.866 0.898
rf    0.895 1.000 0.851 0.887 0.936 0.910 0.901 0.927
lm.rr 0.815 0.851 1.000 0.809 0.912 0.950 0.914 0.901
knn   0.820 0.887 0.809 1.000 0.887 0.857 0.845 0.866
mpdpm 0.895 0.936 0.912 0.887 1.000 0.961 0.957 0.960
dpmg  0.871 0.910 0.950 0.857 0.961 1.000 0.965 0.944
gmm   0.866 0.901 0.914 0.845 0.957 0.965 1.000 0.937
llr   0.898 0.927 0.901 0.866 0.960 0.944 0.937 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                 rf      lm.rr       knn     mpdpm      dpmg       gmm
minimum   0.4530137 0.05556117 0.1847031 0.4606668 0.2489007 0.2287623
objective  306.3465   350.6063  338.2581  325.6057  341.0025  341.5147
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
       rf     lm.rr       knn     mpdpm      dpmg       gmm 
0.4377058 0.4682585 0.4599386 0.4512547 0.4618007 0.4621473 

pred$mix1 <- .05 * (11*pred$llr + 9*pred$rf)
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr     mix1 
372.1764 608.8768 596.2692 361.0991 436.5975 455.0101 351.5002 306.3485 
# Mix1 RMSE: 0.43771
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                   rf        lm.rr          knn     mpdpm       dpmg        gmm          llr
minimum   0.005479497 6.610696e-05 6.610696e-05 0.1938964 0.05609978 0.07504883 6.610696e-05
objective    306.3465     306.3508     306.3489  302.9863   305.8868   305.3633     306.3486
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
       rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
0.4377058 0.4377088 0.4377075 0.4352986 0.4373772 0.4370028 0.4377072 

####
# Data set YH
####
load("datasets/yh/R/run_v3_yh_alt.Rdata")
pred0 <- pred
pred0 <- as.data.frame(pred0)
#pred0$id <- rep(1:25, length=nrow(pred0))
# id0 <- order(pred0$id)
sapply(3:5, function(i) sum((pred0$truth - pred0[,i])^2))
load("datasets/yh/R/run_v3_yhn2.Rdata")
pred = as.data.frame(pred)
pred <- pred[,-c(1)]
pred[,2] <- pred0[,3]
pred[,3] <- pred0[,4]
pred[,4] <- pred0[,5]
names(pred)=c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
a <- read.csv("datasets/yh/GMM/yh_gmm_pred.csv",header=F)
pred$gmm <- a$V1
a <- read.csv("datasets/yh/LLR/llr_pred_v3P_yh.csv",header=F)
all(round(pred$truth,6) == round(a$V2,6))
pred$llr <- a$V3

s <- sapply(2:8, function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-c(1)]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
4.994736 6.055022 5.356785 4.434833 5.649042 4.386792 6.927119 
pred_orig <- pred

## Slight problem here. I only did a CV search up to c=16 for YH.
## After realizing that 16+ may be a choice, I reran all seeds for 16-25 choices for c.
## Comparing the CV error, seeds 7 and 19 had better CV error scores for c > 16, so those 
##    predicted values must be used. It also happens that their test error was lower,
##    perhaps due to that a higher c value was needed.
load("datasets/yh/R/run_v3_yhn2b.Rdata")
pred <- as.data.frame(pred)
idx <- which(pred$cvno %in% c(7,19))
pred_orig$mpdpm[idx] <- pred$pred6[idx]
pred <- pred_orig
s <- sapply(2:8, function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-c(1)]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
4.994736 6.055022 5.356785 4.110508 5.649042 4.386792 6.927119 

sqrt(s/nrow(pred))
       rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
0.1273447 0.1402111 0.1318793 0.1155240 0.1354291 0.1193433 0.1499688 

apply(pred, 2, min)
     truth         rf      lm.rr        knn      mpdpm       dpmg        gmm        llr 
-2.0000000 -1.7642610 -0.8414987 -1.6989700 -1.2901000 -0.9854612 -1.1789000 -1.4307030 
apply(pred, 2, max)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm      llr 
1.795324 1.747947 1.812587 1.734699 1.785922 1.832559 1.767200 1.760393 
# for (i in 3:7){
# 	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
# 	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
# }
# s = sapply(2:7, function(i) sum((pred$truth - pred[,i])^2))
# names(s) <- names(pred)[-c(1)]
# sqrt(s/nrow(pred))

round(cor(pred),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
truth 1.000 0.987 0.985 0.986 0.990 0.986 0.989 0.982
rf    0.987 1.000 0.990 0.994 0.997 0.992 0.996 0.991
lm.rr 0.985 0.990 1.000 0.988 0.993 0.999 0.993 0.986
knn   0.986 0.994 0.988 1.000 0.991 0.989 0.992 0.993
mpdpm 0.990 0.997 0.993 0.991 1.000 0.996 0.997 0.988
dpmg  0.986 0.992 0.999 0.989 0.996 1.000 0.995 0.987
gmm   0.989 0.996 0.993 0.992 0.997 0.995 1.000 0.991
llr   0.982 0.991 0.986 0.993 0.988 0.987 0.991 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                rf     lm.rr       knn     mpdpm      dpmg       llr
minimum   0.292694 0.1683234 0.3366306 0.6051914 0.1562447 0.1184003
objective 4.261175   4.31554  4.050377  3.905807  4.341972  4.340131
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
       rf     lm.rr       knn     mpdpm      dpmg       llr 
0.1176222 0.1183701 0.1146760 0.1126108 0.1187321 0.1187069 

pred$mix1 <- (1/3) * (2*pred$gmm + pred$knn)
s <- sapply(2:ncol(pred), function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-1]
s
      rf    lm.rr      knn    mpdpm     dpmg      gmm      llr     mix1 
4.994736 6.055022 5.356785 4.110508 5.649042 4.386792 6.927119 4.050409 
# Mix1 RMSE: 0.11468.
bestmethod <- c(2:4,6:ncol(pred))[which.min(s[c(1:3,5:(ncol(pred)-1))])]
methodrange <- setdiff(2:ncol(pred), bestmethod)
mr <- as.data.frame(sapply(methodrange,optmix,b=bestmethod)) # minimum other than MPDPM
colnames(mr) <- names(s)[-(bestmethod-1)]
mr
                  rf     lm.rr         knn     mpdpm       dpmg          gmm          llr
minimum   0.08692849 0.1164813 0.004945947 0.4782271 0.08746494 6.610696e-05 6.610696e-05
objective   4.041772   4.01495    4.050377  3.734775   4.035587      4.05041     4.050438
mrmse <- sqrt(sapply(1:ncol(mr), function(i) as.double(mr[2,i]))/nrow(pred))
names(mrmse) <- names(mr)
mrmse
       rf     lm.rr       knn     mpdpm      dpmg       gmm       llr 
0.1145541 0.1141733 0.1146760 0.1101176 0.1144664 0.1146764 0.1146768 


### Correlations:
###
      truth    rf lm.rr   knn mpdpm  dpmg   gmm   llr
mpdpm 0.915 0.956 0.800 0.920 1.000 0.945 0.963 0.907
mpdpm 0.978 0.994 0.985 0.990 1.000 0.992 0.994 0.994
mpdpm 0.682 0.952 0.832 0.938 1.000 0.871 0.928 0.942
mpdpm 0.895 0.936 0.912 0.887 1.000 0.961 0.957 0.960
mpdpm 0.990 0.997 0.993 0.991 1.000 0.996 0.997 0.988

> apply(a,2,mean)
 truth     rf  lm.rr    knn  mpdpm   dpmg    gmm    llr 
0.8920 0.9670 0.9044 0.9452 1.0000 0.9530 0.9678 0.9582 
> round(apply(a,2,sd),4)
 truth     rf  lm.rr    knn  mpdpm   dpmg    gmm    llr 
0.1241 0.0271 0.0874 0.0452 0.0000 0.0506 0.0286 0.0356 




