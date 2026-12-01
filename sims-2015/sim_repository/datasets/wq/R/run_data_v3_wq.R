# Analysis for Section 3.3 of Paper 1 V3
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/runfiles")
source("../creation/creation_fxns.R")
source("../../kmixfun_v34.R")
source("../../otherfun.R")
sodir <- "../../code"

library(MASS)
library(glmnet)

dat <- read.csv("../data/winequality-red.csv", header=TRUE, sep=';')
dat <- dat[,c(11,1:10)]
#a <- lm(alcohol ~ ., data=dat)
#stepAIC(a)
#mvhist(dat, bins=200)  ## looks good, maybe some log transform, but just leave it

# v3wine1b: These should be final results.
# v3wine1c: Quick version of MPDPM (compare with 1b), and added DPMG

pred <- matrix(NA, nrow(dat), 7)
K <- 25
res <- matrix(NA, K, 7)
set.seed(0)
#xid <- sample(1:K, nrow(dat), replace=T)
xid <- rep(1:K, length=nrow(dat))
for (cvno in 1:max(xid)){
	
	tr <- dat[xid!=cvno,]
	te <- dat[xid==cvno,]
	truth <- te[,1]
	pred[xid==cvno,1] <- truth
	a <- mvscale(tr, te)
	train <- a$m1
	test <- a$m2

	train <- as.data.frame(train)
	test <- as.data.frame(test)

	out.rf <- randomForest(x=train[,-1], y=train[,1], 
		xtest=test[,-1], ytest=test[,1], 
		ntree=2000, do.trace=200)
	pred[xid==cvno,2] <- out.rf$test$predicted * a$scale[1] + a$mean[1]
	res[cvno,2] <- sum((truth-pred[xid==cvno,2])^2)
	# [1] 171.7146
	res[cvno,1] <- sum((truth-mean(truth))^2)
	#      |      Out-of-bag   |       Test set    |
	# Tree |      MSE  %Var(y) |      MSE  %Var(y) |
	#  200 |   0.2749    24.52 |    0.323    27.80 |
	#  400 |   0.2781    24.80 |   0.3225    27.76 |
	#  600 |   0.2785    24.84 |   0.3235    27.84 |
	#  800 |   0.2771    24.72 |   0.3237    27.86 |
	# 1000 |   0.2773    24.74 |    0.324    27.88 |
	#

	names(train) <- paste('V', 1:11, sep="")
	names(test) <- paste('V', 1:11, sep="")
	out1 <- lm.ridge(V1 ~ ., data=train, lambda=c(0,exp(-100:20/10)))
	isc <- which.min(out1$GCV)
	print(isc)
	print((out1$GCV[1] - out1$GCV[isc])/out1$GCV[isc])
	pred1 <- out1$ym + out1$coef[,isc] %*% ((t(test[,-1]) - out1$xm)/out1$scales)
	pred1 <- as.double(pred1)
	pred[xid==cvno,3] <- pred1 * a$scale[1] + a$mean[1]
	res[cvno,3] <- sum((truth-pred[xid==cvno,3])^2)
	# sum((test[,1]-pred1)^2)
	# # [1] 171.7146
	# sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
	# # [1] 0.3527157

	out2 <- getpred.knn(train, test)
	pred[xid==cvno,4] <- out2$pred * a$scale[1] + a$mean[1]
	res[cvno,4] <- sum((truth-pred[xid==cvno,4])^2)

	out.glm <- glmnet(as.matrix(train[,-1]), train[,1])
	isc <- sum(out.glm$dev.ratio < .99*max(out.glm$dev.ratio))
	pred.glm <- as.double(as.matrix(cbind(1, test[,-1])) %*% 
		coef(out.glm,s=out.glm$lambda[isc]))
	pred[xid==cvno,5] <- pred.glm * a$scale[1] + a$mean[1]
	res[cvno,5] <- sum((truth-pred[xid==cvno,5])^2)

	cat('\n\nPreliminary results for cvno =',cvno,'::',round(res[cvno,1:5],2),'\n\n')

	# sum((test[,1]-out2$pred)^2)
	# sum((test[,1]-out2$pred)^2)/sum((test[,1]-mean(test[,1]))^2)
	#  kNN: initial k = 25 ... with best k = 25  ( 15 -- 35 )
	#  [1] 447.6676
	#  [1] 0.9195456

	# out1 <- lm(V1 ~ ., data=train)
	# pred1 <- predict(out1, newdata=test)
	# sum((test[,1]-pred1)^2)
	# out1 <- mars(x=train[,-1], y=train[,1], degree=1)
	# pred1 <- predict(out1, newdata=test[,-1])
	# sum((test[,1]-pred1)^2)
	# sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
	# sum((test[,1]-mean(test[,1]))^2)

	# cvno=1
	# train <- dat2[xid!=cvno,]
	# test <- dat2[xid==cvno,]
	# set.seed(2015)
	# for (i in 2:7)
	# 	train[,i] <- jitter(train[,i], amount=diff(range(train[,i]))/100)
	# for (i in 1)
	# 	train[,i] <- jitter(train[,i], amount=diff(range(train[,i]))/10)
	# par(mfrow=c(3,3));sapply(1:7,function(i) hist(train[,i],breaks=200))

	pr <- run.mclust_v2(X=train, sampsize=nrow(train), seedno=2015, cmax=30)
	bl <- exp(pr$bic/pr$n); bl <- bl/sum(bl)
	wl <- pr$wt * rep(bl, 1:length(bl)); wl <- wl/sum(wl)
	opt.beta <- 1

	so.dir="../../code"
	out <- MPDPM(X=train, S=pr$mat, wl=wl, n=30, J=500, 
			 Burn=2500, Thin=10, seed="patrick",
	         a=1, b=opt.beta, so.dir=so.dir, Xtest=test, 
			 yind=1, out.type=4, printlevel=2, iterprint=500)
	pred[xid==cvno,6] <- out * a$scale[1] + a$mean[1]
	res[cvno,6] <- sum((truth-pred[xid==cvno,6])^2)
	cat('\n\nPreliminary results for cvno =',cvno,'::',round(res[cvno,1:6],2),'\n\n')

	out <- DPMG(X=train, S=pr$mat[,,1], wl=wl[1], n=30, J=1000, 
			 Burn=5000, Thin=10, seed="patrick", kappa=1,
	         a=1, b=opt.beta, so.dir=so.dir, Xtest=test, 
			 yind=1, out.type=4, printlevel=2, iterprint=1000)
	pred[xid==cvno,7] <- out * a$scale[1] + a$mean[1]
	res[cvno,7] <- sum((truth-pred[xid==cvno,7])^2)

	cat('\n ***** \n ***** \n')
	cat('Results for cvno =',cvno,'::',round(res[cvno,],3),'\n')
	cat('\nTotals at cvno =',cvno,'::',round(colSums(res, na.rm=T),3))
	cat('\n ***** \n ***** ')
	save(res, pred, file="run1014d.Rdata")
}
cat('\n\nFinal results :',colSums(res),'\n')

	
# r <- 1:nrow(dat)
# r <- rep(1:50, length=nrow(dat))
# resmat <- matrix(NA, max(r), 6)
# predmat <- matrix(NA, length(r), 6)
# for (seedno in 1:max(r)){
# 	set.seed(seedno)
# 	# r <- (runif(nrow(dat)) < .75)
# 	tr <- dat[r != seedno,]
# 	te <- dat[r == seedno,]
# 	isr <- (r == seedno)
# 	a <- mvscale(tr, te)
# 	predmat[isr, 1] <- te[,1]
# 	resmat[seedno, 1] <- sse(te[,1], mean(tr[,1]))
#
# 	# LM
# 	a1 <- lm(Ozone ~ ., data=a$m1)
# 	p1 <- predict(a1, newdata=a$m2)
# 	predmat[isr, 2] <- p1 * a$scale[1] + a$mean[1]
# 	resmat[seedno, 2] <- sse(te[,1], predmat[isr, 2])
#
# 	# kNN
# 	a2 <- getpred.knn(a$m1, a$m2)
# 	predmat[isr, 3] <- a2$pred * a$scale[1] + a$mean[1]
# 	resmat[seedno, 3] <- sse(te[,1], predmat[isr, 3])
#
# 	# RF
# 	a3 <- getpred.rf(a$m1, a$m2)
# 	predmat[isr, 4] <- a3$pred * a$scale[1] + a$mean[1]
# 	resmat[seedno, 4] <- sse(te[,1], predmat[isr, 4])
#
# 	# MPDPM
# 	pr <- run.mclust_v2(X=a$m1, seedno=0, cmin=10, cmax=12)
# 	bl <- exp(pr$bic/pr$n); bl <- bl/sum(bl)
# 	wl <- pr$wt * rep(bl, 1:length(bl)); wl <- wl/sum(wl)
# 	opt.beta <- 1
#
# 	p4 <- MPDPM(X=a$m1, S=pr$mat, wl=wl, n=30, J=1000,
# 			 Burn=5000, Thin=10, seed="patrick",
# 	         a=1, b=opt.beta, so.dir=sodir, Xtest=a$m2,
# 			 yind=1, out.type=3, printlevel=2, iterprint=5000)
# 	# plot(rmse(a$m2[,1], p4))
# #	resmat[seedno, 5] <- sse(a$m2[,1], rowMeans(p4))/rat
# 	# rmse(a$m2[,1], 0.25*rowMeans(p4) + 0.75*p1)
# 	predmat[isr, 5] <- rowMeans(p4) * a$scale[1] + a$mean[1]
# 	resmat[seedno, 5] <- sse(te[,1], predmat[isr, 5])
#
#
# 	p5 <- DPMG(X=a$m1, S=pr$mat[,,1], wl=pr$wt[1], n=30, J=1000,
# 			Burn=5000, Thin=10, seed="patrick",
# 	        a=1, b=opt.beta, so.dir=sodir, Xtest=a$m2,
# 			yind=1, out.type=3, printlevel=2, iterprint=5000)
# #	resmat[seedno, 6] <- sse(a$m2[,1],rowMeans(p5))/rat
# 	predmat[isr, 6] <- rowMeans(p5) * a$scale[1] + a$mean[1]
# 	resmat[seedno, 6] <- sse(te[,1], predmat[isr, 6])
# 	cat('\n\n\n')
# 	isr2 <- which(isr)
# 	for (j in 1:nrow(te)){
# 		cat('Predictions for seedno =',seedno,':',j,':',isr2[j],'::',
# 			round(predmat[isr2[j],],2),'\n')
# 	}
# 	cat('Results for seedno =',seedno,'::',round(resmat[seedno,],3),'\n')
# 	cat('Total SSE ::',1/sum(!is.na(predmat[,1]))*
# 		round(apply(resmat,2,sum,na.rm=T),4),'\n')
# 	cat('\n\n\n')
# }
# cat('MSE ::',apply(resmat,2,mean))
# cat('SD ::',apply(resmat,2,sd))
# save(file='results_ds1b2.Rdata', predmat, resmat)
# # 1b = CV 30
# # 1b2 = CV 50
#
#
#
