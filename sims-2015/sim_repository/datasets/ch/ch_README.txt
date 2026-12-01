R
run_data_v3_ch files: only uses 30 latent components, not even given the GMM results
run_data_v3C_ch files: uses 100 latent components, I report these results.
(for explanation of columns of .Rdata 'pred', see Results refinement below)
(Also, see code below for correlations on predictions, including the GMM predicted values.)  
  
LLR (which isn't LOESS)
.py runfile, .txt iPython console output file, .csv results
Used MVCV2 function (see line 4517 of output file) for bandwidth selection. This is not cross-validation but
uses 1/8 size validation set to determine smoothing parameter.
results:
loess_v3_final_ch2.csv: old results
loess_v3_final2_ch1.csv: final results from loess_v3_ch.py/.txt

GMM
MATLAB code, console output, results


______________________________________________________________________________________________
Results refinement (due to a few observations being outside of response range): 
______________________________________________________________________________________________
load("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/sim_repository/datasets/ch/R/run_v3C_ch.Rdata")
load("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/sim_repository/datasets/ch/R/rfresults_ch.Rdata")
pred[,3] = pred3[,3]
pred[,4] = pred3[,4]
pred[,5] = pred3[,5]

pred = as.data.frame(pred[,-c(1)])
names(pred)=c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
a <- read.csv("ch_gmm_pred.csv",header=F)
pred$gmm <- a$V1

#### From before using getprd.rf3 to get RF results:
#### s = sapply(2:4, function(i) sum((pred$truth - pred[,i])^2))
####           rf        lm.rr          knn  
#### 5.262019e+13 1.081527e+14 7.571924e+13 
####
# Using the altCx.R files for more robust RF, kNN, and
#	  Ridge using kHKB (no change with last two)
s = sapply(2:7, function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-c(1)]
          rf        lm.rr          knn        mpdpm         dpmg          gmm 
4.734421e+13 1.081528e+14 7.571924e+13 5.047711e+13 6.824577e+13 5.250184e+13 

> sqrt(s/20640)
      rf    lm.rr      knn    mpdpm     dpmg      gmm 
47893.72 72387.58 60568.70 49452.97 57502.01 50435.05 

apply(pred, 2, min)
     truth         rf      lm.rr        knn      mpdpm       dpmg        gmm 
  14999.00   47608.00 -376068.74   47671.43  -51750.78 -132772.22  -79996.00 
apply(pred, 2, max)
   truth       rf    lm.rr      knn    mpdpm     dpmg      gmm 
500999.0 500649.0 521534.1 500772.1 569877.8 612071.9 581240.0 
for (i in 3:7){
	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
}
s = sapply(2:7, function(i) sum((pred$truth - pred[,i])^2))
names(s) <- names(pred)[-c(1)]
          rf        lm.rr          knn        mpdpm         dpmg          gmm 
4.734421e+13 1.037679e+14 7.571924e+13 5.041740e+13 6.788909e+13 5.237160e+13 
sqrt(s/20640)
      rf    lm.rr      knn    mpdpm     dpmg      gmm 
47893.72 70904.98 60568.70 49423.72 57351.55 50372.45 

> round(cor(log(pred)),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm
truth 1.000 0.918 0.725 0.860 0.909 0.865 0.900
rf    0.918 1.000 0.781 0.935 0.954 0.922 0.944
lm.rr 0.725 0.781 1.000 0.789 0.805 0.844 0.783
knn   0.860 0.935 0.789 1.000 0.924 0.915 0.905
mpdpm 0.909 0.954 0.805 0.924 1.000 0.951 0.965
dpmg  0.865 0.922 0.844 0.915 0.951 1.000 0.935
gmm   0.900 0.944 0.783 0.905 0.965 0.935 1.000

optmix <- function(a,b){optimize(function(p){sum((pred$truth-p*pred[,a]-(1-p)*pred[,b])^2)},c(0,1))}
mr <- as.data.frame(sapply(3:7,optmix,b=2))
colnames(mr) <- names(s)[-c(1)]
                 lm.rr          knn        mpdpm         dpmg          gmm
minimum   6.610696e-05 6.610696e-05    0.4199545    0.1301922    0.3921504
objective 4.734448e+13 4.734436e+13 4.395867e+13 4.687337e+13 4.375995e+13

> sum((pred$truth - .4*pred[,2] - .3*pred[,5] - .3*pred[,7])^2)
[1] 4.341379e+13
> sum((pred$truth - .5*pred[,2] - .25*pred[,5] - .25*pred[,7])^2)
[1] 4.318128e+13
# equivalent R2 of 0.8429

% Now an R2 of over .8429 with inferior features (45740 RMSE)
% Without MPDPM, best R2 is .8408 (46045 RMSE)
