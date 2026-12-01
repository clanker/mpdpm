setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3")
library(flexmix)
library(mixtools)
#source("kmixfun_v34.R")
X <- datagen_v3.fun(Xdim=8,caseno=1,seedno=1)
train = as.data.frame(X$tr)
test = as.data.frame(X$te)
out <- flexmix(V1 ~ ., data=train, k=8)



par(mfrow=c(3,3),mai=c(2,2,1,1)/4)
for (i in 2:5)
{
	isx = (rowSums(X$te[,-i]^2) < .25)
	plot(X$te[isx,i],X$te[isx,1],pch=X$mem$te[isx])
}
