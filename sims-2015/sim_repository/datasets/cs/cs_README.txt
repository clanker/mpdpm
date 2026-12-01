R
run_data_v3_cs.R, .Rout, .Rdata: run file and results
(for help with .Rdata file, see CH analysis)
The "alt2" R, Rout, and Rdata files are better implementations of
    random forest, so use those results for RF.
 	-- also includes more robust versions of knn and ridge, but do not
 	   have different results.
  
LLR (which isn't LOESS)
.py runfile, .txt iPython console output file, .csv results

GMM
MATLAB code, console output, results


______________________________________________________________________________________________
Results refinement (due to a few observations being outside of response range): 
THESE LINES OF CODE ARE FOR "CH" ANALYSIS, BUT CAN BE MODIFIED FOR "CS"
______________________________________________________________________________________________
load("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/sim_repository/cs/R/run_v3_cs.Rdata")
pred = as.data.frame(pred[,-c(1)])
names(pred)=c("truth", "rf", "lm.rr", "knn", "mpdpm", "dpmg")
sapply(2:6, function(i) sum((pred$truth - pred[,i])^2))
[1] 5.262019e+13 1.081527e+14 7.571924e+13 5.047711e+13 6.824577e+13
> sqrt(c(5.262019e+13, 1.081527e+14, 7.571924e+13, 5.047711e+13, 6.824577e+13)/20640)
[1] 50491.86 72387.54 60568.70 49452.97 57502.01

apply(pred, 2, min)
     truth         rf      lm.rr        knn      mpdpm       dpmg 
  14999.00   50343.00 -375910.71   47671.43  -51750.78 -132772.22 
apply(pred, 2, max)
   truth       rf    lm.rr      knn    mpdpm     dpmg 
500999.0 498806.4 521485.6 500772.1 569877.8 612071.9 
for (i in 3:6){
	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
}
> sapply(2:6, function(i) sum((pred$truth - pred[,i])^2))
[1] 5.262019e+13 1.037710e+14 7.571924e+13 5.041740e+13 6.788909e+13
> sqrt(sapply(2:6, function(i) sum((pred$truth - pred[,i])^2))/20640)
[1] 50491.86 70906.02 60568.70 49423.72 57351.55

> round(cor(log(pred)),3)
      truth    rf lm.rr   knn mpdpm  dpmg
truth 1.000 0.908 0.725 0.860 0.909 0.865
rf    0.908 1.000 0.790 0.953 0.955 0.930
lm.rr 0.725 0.790 1.000 0.789 0.805 0.844
knn   0.860 0.953 0.789 1.000 0.924 0.915
mpdpm 0.909 0.955 0.805 0.924 1.000 0.951
dpmg  0.865 0.930 0.844 0.915 0.951 1.000

> sum((pred$truth - .4*pred[,2] - .6*pred[,5])^2)
[1] 4.724059e+13
> sum((pred$truth - .5*pred[,2] - .5*pred[,5])^2)
[1] 4.729179e+13
> sum((pred$truth - .333*pred[,2] - .667*pred[,5])^2)
[1] 4.739547e+13
# 50/50 mix yields R2 of 0.835 (which is almost as good as boosting presented in HTF,
#   on much better features)

a <- read.csv("../sim_repository/ch/GMM/ch_gmm_pred.csv",header=F)
pred$gmm <- a$V1
> sapply(2:7, function(i) sum((pred$truth - pred[,i])^2))
[1] 5.262019e+13 1.037710e+14 7.571924e+13 5.041740e+13 6.788909e+13 5.250184e+13
for (i in 7){
	pred[pred[,i] > max(pred$truth),i] = max(pred$truth)
	pred[pred[,i] < min(pred$truth),i] = min(pred$truth)
}
> sapply(2:7, function(i) sum((pred$truth - pred[,i])^2))
[1] 5.262019e+13 1.037710e+14 7.571924e+13 5.041740e+13 6.788909e+13 5.237160e+13
> round(cor(log(pred)),3)
      truth    rf lm.rr   knn mpdpm  dpmg   gmm
truth 1.000 0.908 0.725 0.860 0.909 0.865 0.900
rf    0.908 1.000 0.790 0.953 0.955 0.930 0.941
lm.rr 0.725 0.790 1.000 0.789 0.805 0.844 0.783
knn   0.860 0.953 0.789 1.000 0.924 0.915 0.905
mpdpm 0.909 0.955 0.805 0.924 1.000 0.951 0.965
dpmg  0.865 0.930 0.844 0.915 0.951 1.000 0.935
gmm   0.900 0.941 0.783 0.905 0.965 0.935 1.000

> sum((pred$truth - .5*pred[,2] - .5*pred[,5])^2)
[1] 4.729179e+13
> sum((pred$truth - .5*pred[,2] - .5*pred[,7])^2)
[1] 4.678762e+13
> sum((pred$truth - .5*pred[,5] - .5*pred[,7])^2)
[1] 4.789417e+13
> sum((pred$truth - .4*pred[,5] - .3*pred[,2] - .3*pred[,7])^2)
[1] 4.59004e+13
> sum((pred$truth - .3*pred[,5] - .4*pred[,2] - .3*pred[,7])^2)
[1] 4.585573e+13
> sum((pred$truth - .3*pred[,5] - .3*pred[,2] - .4*pred[,7])^2)
[1] 4.591807e+13
> sum((pred$truth - .334*pred[,5] - .333*pred[,2] - .333*pred[,7])^2)
[1] 4.583194e+13
% Now an R2 of over .840 with inferior features (47120 RMSE)
% Without MPDPM, best R2 is .830 (47610 RMSE)

