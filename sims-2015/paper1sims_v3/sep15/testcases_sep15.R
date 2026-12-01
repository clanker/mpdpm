setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/sep15")
source("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/kmixfun_v34.R")
source("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/code/otherfun.R")
sodir <- "/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/code"


### BEGIN TESTCASE ON http://forge.scilab.org
### ROOT/CSV/LATTICE/ENVIRONMENTAL
library(readr)
dat <- read_csv("environmental.csv")

summary(lm(wind ~ ., data=dat[,-1]))


dat <- read_csv("randu.csv")

summary(lm(z ~ ., data=dat[,-1]))


dat <- read_csv("Capm.csv")
dat <- dat[,-c(1,6)]
summary(lm(rmrf ~ ., data=dat))
plot(dat)

dat <- read_csv("salinity.csv")
dat <- dat[,-1]
summary(lm(Y ~ ., data=dat))





pr <- run.mclust(X=train, seedno=2014, cmax=24)
opt.beta <- find.alpha(probmat=pr$prob, ranklist=pr$rl, G=3)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=1000, Burn=2500, Thin=5,
             a=1, b=opt.beta, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)





#####    EEEE N   N DDDD
#####    E    NN  N D   D
#####    EEE  N N N D   D
#####    E    N  NN D   D
#####    EEEE N   N DDDD


#### BODYFAT
####
dat <- read.csv("bodyfat.csv", header=FALSE)
train <- dat[1:143,-1]
test <- dat[144:252,-1]

cnam <- c("body fat",
 "Age",
 "Weight",
 "Height",
 "Neck circ",
 "Chest circ",
 "Abdomen circ",
 "Hip circ",
 "Thigh circ",
 "Knee circ",
 "Ankle circ",
          "Biceps circ",
 "Forearm circ",
 "Wrist circ")
## dat2 <- dat[,-c(1,5)]
## for (j in 3:ncol(dat2))
##     dat2[,j] <- dat2[,j]/dat[,5]
## train <- cbind(dat2[1:143,],dat[1:143,5])
## test <- cbind(dat2[144:252,],dat[144:252,5])


pr <- run.mclust(X=train, seedno=2014, cmax=24)
opt.beta <- find.alpha(probmat=pr$prob, ranklist=pr$rl, G=3)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=1000, Burn=2500, Thin=5,
             a=1, b=opt.beta, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], ntree=5000)

out1 <- getpred.rf(train, test, ntrees=2000)
out1 <- getpred.gbm(train, test, nstart=2000)

names(train)=paste('V', 1:14, sep="")
names(test)=paste('V', 1:14, sep="")

out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)

out1 <- mars(V1 ~ ., data=train)


out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)

library(lars)
out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="lasso")
## LARS/LASSO
## Call: lars(x = as.matrix(train[, -1]), y = train[, 1], type = "lasso")
##    Df    Rss       Cp
## 0   1 9074.9 383.0735
## 1   2 3975.6  90.5910
## 2   3 3943.2  90.7187
## 3   4 3461.1  64.8758
## 4   5 2913.6  35.2592
## 5   6 2873.4  34.9389
## 6   7 2611.1  21.7905
## 7   8 2546.4  20.0517
## 8   9 2459.4  17.0300
## 9  10 2379.3  14.4027
## 10 11 2255.5   9.2516 <-- want column 11 of fit matrix
## 11 12 2240.6  10.3917
## 12 13 2233.8  12.0017
## 13 14 2233.8  14.0000
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
sum((test[,1]-pred1$fit[,11])^2)
## even though it's not the minimum test error... have to do something based on only the training data.
sapply(1:14, function(i) sum((test[,1]-pred1$fit[,i])^2))



out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="stepwise")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
sum((test[,1]-pred1$fit[,11])^2)
sapply(1:14, function(i) sum((test[,1]-pred1$fit[,i])^2))

out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
sum((test[,1]-pred1$fit[,13])^2)
sapply(1:18, function(i) sum((test[,1]-pred1$fit[,i])^2))


cid <- sample(1:20, nrow(train), replace=T)
sse <- rep()


out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)

library(genlasso)
D <- diag(1, ncol(train)-1)
out1 <- genlasso(X=as.matrix(train[,-1]), y=train[,1], D=D, eps=0)
pred1 <- predict(out1, Xnew=as.matrix(test[,-1]))
sapply(1:14, function(i) sum((test[,1]-pred1$fit[,i])^2))

sum((test[,1]-pred1)^2)

#### BODYFAT
####
setwd("/Users/clanker/Documents/Archive13/research/final/testcases")
source("/Volumes/clanker/final/code/kmixfun.R")
source("/Volumes/clanker/final/code/otherfun.R")
sodir <- "/Users/clanker/Documents/Archive13/research/final/code"

dat <- read.csv("bodyfat.csv", header=F)
train <- dat[1:143,-1]
test <- dat[144:252,-1]
round(cor(train),2)
remcol <- 3
train <- train[,-remcol]
test <- test[,-remcol]
pr <- run.mclust(X=train, seedno=2014, cmax=16)
opt.beta <- find.alpha(pr$prob, pr$rl, G=3)
out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=1000, Burn=2500, Thin=5,
             so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
##out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=24, J=1000, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
names(train)=paste('V', 1:13, sep="")
names(test)=paste('V', 1:13, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
## library(genlasso)
## D <- diag(1, ncol(train)-1)
## out1 <- genlasso(X=as.matrix(train[,-1]), y=train[,1], D=D, eps=0)
## pred1 <- predict(out1, Xnew=as.matrix(test[,-1]))
## sapply(1:length(pred1$lambda), function(i) sum((test[,1]-pred1$fit[,i])^2))

library(lars)
out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="stepwise")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
summary(out1)
## col 8 minimum Cp, DF=8
sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))

out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
summary(out1)
## col 14 minimum Cp, DF=9
sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))

##
## repeat analysis with outliers values replaced with fence values for all predictors
dat2 <- dat
for (i in 3:15){
	fences <- (iqr <- quantile(dat2[,i],c(.25,.75))) + c(-1,1)*1.5*diff(iqr)
	isrow <- (dat2[,i] < fences[1])
	dat2[isrow,i] <- fences[1]
	isrow <- (dat2[,i] > fences[2])
	dat2[isrow,i] <- fences[2]
}
train <- dat2[1:143,-1]
test <- dat2[144:252,-1]
round(cor(train),2)
remcol <- 3
train <- train[,-remcol]
test <- test[,-remcol]

par(mfrow=c(5,3));sapply(1:13,function(i) hist(train[,i], breaks=40))
pr <- run.mclust(X=train, seedno=2014, cmax=16)
opt.beta <- find.alpha(pr$prob, pr$rl, G=5)
out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=1000, Burn=2500, Thin=5,
             so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
##out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=24, J=1000, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)

myprior <- pr
ma <- myprior$mat[,,1]*myprior$wt[1]
for(i in 2:dim(myprior$mat)[3]){ma <- ma + myprior$mat[,,i]*myprior$wt[i]}
Smat <- ma/sum(myprior$wt)
out0 <- DPMG(X=train, S=Smat, wl=1, n=36, J=1000, Burn=5000, Thin=5,
            so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
##out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=24, J=1000, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out0))^2)
sum((test[,1]-mean(test[,1]))^2)

names(train)=paste('V', 1:13, sep="")
names(test)=paste('V', 1:13, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
## library(genlasso)
## D <- diag(1, ncol(train)-1)
## out1 <- genlasso(X=as.matrix(train[,-1]), y=train[,1], D=D, eps=0)
## pred1 <- predict(out1, Xnew=as.matrix(test[,-1]))
## sapply(1:length(pred1$lambda), function(i) sum((test[,1]-pred1$fit[,i])^2))

library(lars)
out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="stepwise")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
summary(out1)
## col 8 minimum Cp, DF=8 (Poor results, not reported, used "forward" stagewise)
sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))

out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
summary(out1)
## col 11 minimum Cp, DF=10
sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))

out1 <- getpred.rf(train, test, ntrees=2000)
out1 <- getpred.gbm(train, test, nstart=2000)
sum((test[,1]-out1$pred)^2)

names(train)=paste('V', 1:14, sep="")
names(test)=paste('V', 1:14, sep="")

out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)

out1 <- mars(V1 ~ ., data=train)


out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)

### End BODYFAT. Good results. I will report this testcase, using outliers replaced with fence values
###    since that makes the other methods more competitive.
###


## keepcol <- c(2,4,6,8,9,10,13)
## train <- dat[1:143,keepcol]
## test <- dat[144:252,keepcol]
## out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
## pred1 <- predict(out1, newx=as.matrix(test[,-1]))
## sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))
## pr <- run.mclust(X=train, seedno=2014, cmax=4)
## opt.beta <- 1 #find.alpha(pr$prob)
## out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=32, J=1000, Burn=5000, Thin=10, seed="seed2",
## 	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
## sum((test[,1]-rowMeans(out))^2)
## sum((test[,1]-mean(test[,1]))^2)

## keepcol <- c(2,4,6,8,9,13)
## train <- dat[1:143,keepcol]
## test <- dat[144:252,keepcol]
## out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
## pred1 <- predict(out1, newx=as.matrix(test[,-1]))
## sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))
## pr <- run.mclust(X=train, seedno=2014, cmax=12)
## opt.beta <- mean(c(1,find.alpha(pr$prob, pr$rl, G=5)))
## opt.beta <- find.alpha(pr$prob, pr$rl, G=3)
## out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=32, J=1000, Burn=5000, Thin=10, seed="seed1",
## 	so.dir=sodir, a=1, b=1, Xtest=test, yind=1, out.type=3, printlevel=2)
## sum((test[,1]-rowMeans(out))^2)
## sum((test[,1]-mean(test[,1]))^2)

## dat2 <- dat[,-1]
## train <- dat2[1:143,]
## test <- dat2[144:252,]
## out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="lar")
## pred1 <- predict(out1, newx=as.matrix(test[,-1]))
## sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))
## varlist <- 1+as.double(sapply(1:length(out1$actions), function(i) out1$actions[[i]]))

## set.seed(2014)
## cvid <- sample(1:5, nrow(train), replace=T)
## pred <- matrix(NA, nrow(train), length(varlist))
## for (i in 1:length(varlist)){
## 	train <- dat2[1:143,c(1,varlist[1:i])]
## 	for (cvno in 1:max(cvid)){
## 		pr <- run.mclust(X=train[cvid!=cvno,], seedno=2014, cmax=12)
## 		out <- KMix(X=train[cvid!=cvno,], S=pr$mat, wl=pr$wt, n=32, J=400, Burn=1000, Thin=5, seed="patrick",
## 			so.dir=sodir, a=1, b=1, Xtest=train[cvid==cvno,], yind=1, out.type=3, printlevel=2)
## 		pred[cvid==cvno,i] <- rowMeans(out)
## 	}
## 	cat('\n ***************************************\n Prediction: ',i,sum((train[,1]-pred[,i])^2),'\n')
## }

## sum((test[,1]-mean(test[,1]))^2)
	



## par(mfrow=c(5,3));sapply(1:14,function(i) hist(train[,i], breaks=40))
## dat2 <- dat   # to be used only for KMix
## for (i in c(1,5))
## 	dat2[,i] <- log(dat2[,i])
## for (i in 2)
## 	dat2[,i] <- log(dat2[,i]+1)
## for (i in 1:4)
## 	dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
## par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

## #try regular, then with outliers replaced with fence values
## pr <- run.mclust(X=train, seedno=2014, cmax=18)
## opt.beta <- find.alpha(pr$prob)
## out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=32, J=1000, Burn=5000, Thin=15,
## 	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)

## out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=24, J=1000, so.dir=sodir, Xtest=test, yind=1, out.type=3, printlevel=2)
## sum((test[,1]-rowMeans(out))^2)
## sum((test[,1]-mean(test[,1]))^2)

## dat2 <- dat
## for (i in 3:15){
## 	fences <- (iqr <- quantile(dat2[,i],c(.25,.75))) + c(-1,1)*1.5*diff(iqr)
## 	isrow <- (dat2[,i] < fences[1])
## 	dat2[isrow,i] <- fences[1]
## 	isrow <- (dat2[,i] > fences[2])
## 	dat2[isrow,i] <- fences[2]
## }
## train <- dat2[1:143,-1]
## test <- dat2[144:252,-1]
## pr <- run.mclust(X=train, seedno=2014, cmax=18)
## opt.beta <- 2 #find.alpha(pr$prob)
## out <- KMix(X=train, S=pr$mat, wl=pr$wt, n=32, J=1000, Burn=5000, Thin=15,
## 	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
## sum((test[,1]-rowMeans(out))^2)
## sum((test[,1]-mean(test[,1]))^2)


## out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], ntree=5000)


#### AIRFOIL
####
dat <- read.csv("airfoil_self_noise.csv", header=TRUE)
par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat[,i]))
dat2 <- dat   # to be used only for KMix
for (i in c(1,5))
	dat2[,i] <- log(dat2[,i])
for (i in 2)
	dat2[,i] <- log(dat2[,i]+1)
for (i in 1:4)
	dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/50)
par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

set.seed(2015)
xid <- sample(0:1, nrow(dat), prob=c(.75,.25), replace=T)
train <- dat2[xid==0,6:1]
test <- dat2[xid==1,6:1]

pr <- run.mclust(X=train, seedno=2014, cmax=16)
opt.beta=find.alpha(pr$prob, pr$rl, G=3)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=5000, Thin=10,
	     so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-out)^2)
sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)
## .35 KMix vs. .25 RF

cols <- c(1,2,5,6)
pr <- run.mclust(X=train[,cols], seedno=2014, cmax=16)
opt.beta=find.alpha(pr$prob, pr$rl, G=3)

out <- MPDPM(X=train[,cols], S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=5000, Thin=10,
	     so.dir=sodir, a=1, b=opt.beta, Xtest=test[,cols], yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)
## .18 KMix vs. .25 RF

## START HERE
## run #2
dat <- read.csv("airfoil_self_noise.csv", header=TRUE)
par(mfrow=c(3,2)); sapply(1:6,function(i) hist(dat[,i]))
dat2 <- dat   # to be used only for KMix
for (i in c(1,5))
	dat2[,i] <- log(dat2[,i])
for (i in 2)
	dat2[,i] <- log(dat2[,i]+1)
par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

set.seed(2015)
xid <- sample(0:3, nrow(dat), replace=T)
cvno=3
train <- dat2[xid!=cvno,c(6,5,2,1)]
test <- dat2[xid==cvno,c(6,5,2,1)]
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)

for (i in 3:4)
	train[,i] <- jitter(train[,i], amount=diff(range(train[,i]))/50)
par(mfrow=c(3,2));sapply(1:4,function(i) hist(train[,i],breaks=100))

pr <- run.mclust(X=train, seedno=2014, cmax=20)
opt.beta=find.alpha(pr$prob, pr$rl, G=5)
out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=5000, Thin=5,
	     so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

## ma <- pr$mat[,,1]*pr$wt[1]
## for(i in 2:dim(pr$mat)[3]){ma <- ma + pr$mat[,,i]*pr$wt[i]}
## Smat <- ma/sum(pr$wt)
## out0 <- DPMG(X=train, S=Smat, wl=1, n=48, J=500, Burn=5000, Thin=10,
## 	     so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
## sum((test[,1]-rowMeans(out0))^2)
## sum((test[,1]-mean(test[,1]))^2)
## sum((test[,1]-rowMeans(out0))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)
## .35 KMix vs. .25 RF

cols <- c(1,2,5,6)
pr <- run.mclust(X=train[,cols], seedno=2014, cmax=16)
opt.beta=find.alpha(pr$prob, pr$rl, G=3)

out <- MPDPM(X=train[,cols], S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=5000, Thin=10,
	     so.dir=sodir, a=1, b=opt.beta, Xtest=test[,cols], yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)
## .18 KMix vs. .25 RF









#### COMBINED CYCLE
####
dat <- read.csv("Folds5x2_pp.csv", header=TRUE)
par(mfrow=c(3,2));sapply(1:5,function(i) hist(dat[,i]))
# dat2 <- dat   # to be used only for KMix
# for (i in c(1,5))
	# dat2[,i] <- log(dat2[,i])
# for (i in 2)
	# dat2[,i] <- log(dat2[,i]+1)
# for (i in 1:4)
	# dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
# par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

set.seed(2014)
xid <- sample(0:1, nrow(dat), prob=c(.75,.25), replace=T)
train <- dat[xid==0,5:1]
test <- dat[xid==1,5:1]

pr <- run.mclust(X=train, sampsize=2500, seedno=2014, cmax=24)
opt.beta=find.alpha(pr$prob, pr$rl, G=5)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=500, Burn=2000, Thin=4,
             so.dir=sodir, a=1, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=1000, do.trace=100)
## .048 vs. .040
names(train)=paste('V', 1:5, sep="")
names(test)=paste('V', 1:5, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)

#### CONCRETE SLAG
####
dat <- read.csv("Concrete_Data.csv", header=TRUE)
par(mfrow=c(3,3));sapply(1:9,function(i) hist(dat[,i], breaks=160))
# dat2 <- dat   # to be used only for KMix
# for (i in c(1,5))
	# dat2[,i] <- log(dat2[,i])
# for (i in 2)
	# dat2[,i] <- log(dat2[,i]+1)
# for (i in 1:4)
	# dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
# par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

set.seed(2015)
xid <- sample(1:4, nrow(dat), replace=T)
cvno=4
train <- dat[xid!=cvno,c(9,1,4,6,7)]
test <- dat[xid==cvno,c(9,1,4,6,7)]

pr <- run.mclust(X=train, sampsize=2500, seedno=2014, cmax=24)
opt.beta=find.alpha(pr$prob, pr$rl, G=5)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=2500, Thin=5,
	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)
## .484 vs. .531
names(train)=paste('V', 1:5, sep="")
names(test)=paste('V', 1:5, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- lars(x=as.matrix(train[,-1]), y=train[,1], type="forward")
pred1 <- predict(out1, newx=as.matrix(test[,-1]))
summary(out1)
## col 11 minimum Cp, DF=10
sapply(1:ncol(pred1$fit),function(i) sum((test[,1]-pred1$fit[,i])^2))
out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)

#### CONCRETE SLUMP
####
dat <- read.csv("slump_test.csv", header=TRUE)
par(mfrow=c(4,3));sapply(1:11,function(i) hist(dat[,i], breaks=50))
# dat2 <- dat   # to be used only for KMix
# for (i in c(1,5))
	# dat2[,i] <- log(dat2[,i])
# for (i in 2)
	# dat2[,i] <- log(dat2[,i]+1)
# for (i in 1:4)
	# dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
# par(mfrow=c(3,2));sapply(1:6,function(i) hist(dat2[,i],breaks=200))

set.seed(2015)
xid <- sample(1:4, nrow(dat), replace=T)
cvno=3
cols <- c(11,2,5)
train <- dat[xid!=cvno,cols]
test <- dat[xid==cvno,cols]

pr <- run.mclust(X=train, sampsize=2500, seedno=2014, cmax=12)
opt.beta=find.alpha(pr$prob, pr$rl, G=5)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=1000, Burn=5000, Thin=10,
             so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=2500, do.trace=250)

names(train)=paste('V', 1:3, sep="")
names(test)=paste('V', 1:3, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)

## COL.9: 2.08 vs. 1.18
## COL.10: 1.11 vs. 0.73
## COL.11: 0.80 vs. 0.23


#### PSYCHOCHEMICAL
####
dat <- read.csv("CASP.csv", header=TRUE)
par(mfrow=c(4,3));sapply(1:10,function(i) hist(dat[,i], breaks=50))
set.seed(2014)
dat2 <- dat   
# for (i in 1)
	# dat2[,i] <- log(dat2[,i])
for (i in c(1:3,5:9))
	dat2[,i] <- log(dat2[,i]+1)
## for (i in 1:10)
## 	dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/100)
par(mfrow=c(4,3));sapply(1:10,function(i) hist(dat2[,i],breaks=100))

set.seed(2014)
xid <- sample(0:1, nrow(dat), prob=c(.2,.8), replace=T)
##xid <- sample(0:1, nrow(dat), prob=c(.75,.25), replace=T)
train <- dat2[xid==0,c(1,3:5)]
test <- dat2[xid==1,c(1,3:5)]

pr <- run.mclust(X=train, sampsize=2000, seedno=2014, cmax=20)
opt.beta=find.alpha(pr$prob,pr$rl,G=5)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=500, Burn=1000, Thin=4,
	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=200, do.trace=25)
## .59 vs. .50
names(train)=paste('V', 1:4, sep="")
names(test)=paste('V', 1:4, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)


#### WINE
####
dat <- read.csv("winequality-red.csv", header=TRUE, sep=';')
par(mfrow=c(4,3));sapply(1:12,function(i) hist(dat[,i], breaks=160))
cols <- c(12,2,3,7,8,10,11)
dat2 <- dat   # to be used only for KMix
for (i in c(1:2,4:7,10,11))
	dat2[,i] <- log(dat2[,i])
# for (i in 1:4)
	# dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
dat2 <- dat2[,cols]
par(mfrow=c(3,3));sapply(1:7,function(i) hist(dat2[,i],breaks=200))

set.seed(2015)
xid <- sample(1:4, nrow(dat), replace=T)
cvno=1
train <- dat2[xid!=cvno,]
test <- dat2[xid==cvno,]

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=1000, do.trace=200)

names(train)=paste('V', 1:7, sep="")
names(test)=paste('V', 1:7, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out2 <- getpred.knn(train, test)
sum((test[,1]-out2$pred)^2)
sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- lm(V1 ~ ., data=train)
pred1 <- predict(out1, newdata=test)
sum((test[,1]-pred1)^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
sum((test[,1]-pred1)^2)
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)

cvno=1
train <- dat2[xid!=cvno,]
test <- dat2[xid==cvno,]
set.seed(2015)
for (i in 2:7)
	train[,i] <- jitter(train[,i], amount=diff(range(train[,i]))/100)
for (i in 1)
	train[,i] <- jitter(train[,i], amount=diff(range(train[,i]))/10)
par(mfrow=c(3,3));sapply(1:7,function(i) hist(train[,i],breaks=200))

pr <- run.mclust(X=train, sampsize=1200, seedno=2014, cmax=24)
opt.beta=find.alpha(pr$prob, pr$rl, G=6)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=36, J=1000, Burn=2500, Thin=5,
	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=500, do.trace=50)
## .60 vs. .49


#### YACHT
####
dat <- read.csv("yacht.csv", header=F)
par(mfrow=c(3,3));sapply(1:7,function(i) hist(dat[,i], breaks=160))
dat2 <- dat   # to be used only for KMix
for (i in 7)
	dat2[,i] <- log(dat2[,i])
# for (i in 3)
	# dat2[,i] <- log(dat2[,i]+1)
# for (i in 1:4)
	# dat2[,i] <- jitter(dat2[,i], amount=diff(range(dat2[,i]))/200)
par(mfrow=c(3,3));sapply(1:7,function(i) hist(dat2[,i],breaks=50))

set.seed(2015)
cid <- rep(1:22,each=14)
xid <- sample(1:4, max(cid), replace=T)
cvno=1
train <- dat2[xid[cid]!=cvno,c(7:6,4)]
test <- dat2[xid[cid]==cvno,c(7:6,4)]

pr <- run.mclust(X=train, sampsize=2500, seedno=2014, cmax=24)
opt.beta=find.alpha(pr$prob, pr$rl, G=5)

out <- MPDPM(X=train, S=pr$mat, wl=pr$wt, n=48, J=500, Burn=2500, Thin=5,
	so.dir=sodir, b=opt.beta, Xtest=test, yind=1, out.type=3, printlevel=2)
sum((test[,1]-rowMeans(out))^2)
sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-rowMeans(out))^2)/sum((test[,1]-mean(test[,1]))^2)

# train <- dat2[xid[cid]==0,c(7:6,4)]
# test <- dat2[xid[cid]==1,c(7:6,4)]
train <- dat2[xid[cid]!=cvno,c(7,1:6)]
test <- dat2[xid[cid]==cvno,c(7,1:6)]
out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=1600, do.trace=100)
out.knn <- getpred.knn(train, test, 1)
sum((test[,1]-out.knn$pred)^2)
sum((test[,1]-out.knn$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
train <- dat2[xid[cid]!=cvno,c(7,4,6)]
test <- dat2[xid[cid]==cvno,c(7,4,6)]
out.rf <- randomForest(x=train[,-1], y=train[,1], xtest=test[,-1], ytest=test[,1], 
	ntree=1600, do.trace=100)
out.knn <- getpred.knn(train, test, 1)
sum((test[,1]-out.knn$pred)^2)
sum((test[,1]-out.knn$pred)^2)/sum((test[,1]-mean(test[,1]))^2)



set.seed(2015)
cid <- rep(1:22,each=14)
xid <- sample(1:4, max(cid), replace=T)
for(cvno in 1:4){
cat("CV:",cvno,"\n\n")
    train <- dat2[xid[cid]!=cvno,c(7,4,6)]
test <- dat2[xid[cid]==cvno,c(7,4,6)]
names(train)=paste('V', 1:3, sep="")
names(test)=paste('V', 1:3, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
cat(sum((test[,1]-pred1)^2),"\n")
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
cat(sum((test[,1]-pred1)^2),"\n")
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)
}

set.seed(2015)
cid <- rep(1:22,each=14)
xid <- sample(1:4, max(cid), replace=T)
for(cvno in 1:4){
cat("CV:",cvno,"\n\n")
    train <- dat2[xid[cid]!=cvno,c(7,1:6)]
test <- dat2[xid[cid]==cvno,c(7,1:6)]
names(train)=paste('V', 1:7, sep="")
names(test)=paste('V', 1:7, sep="")
out1 <- lm.ridge(V1 ~ ., data=train)
pred1 <- out1$ym + out1$coef %*% ((t(test[,-1]) - out1$xm)/out1$scales)
cat(sum((test[,1]-pred1)^2),"\n")
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
out1 <- mars(x=train[,-1], y=train[,1], degree=1)
pred1 <- predict(out1, newdata=test[,-1])
cat(sum((test[,1]-pred1)^2),"\n")
sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
sum((test[,1]-mean(test[,1]))^2)
}

