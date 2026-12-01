setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/runfiles")
#source("../creation/creation_fxns.R")
source("../../kmixfun_v34.R")
source("../../otherfun.R")
sodir <- "../../code"
filecode <- "cc"

# cc2.R: same code as cc.R, to run seeds 18-25.
# cc2_2nd.R: same as cc2 (except seeds 19-25) but now writing to correct .Rdata, 
#		other was overwritten by cc.R.

library(MASS)
library(glmnet)
fileroot <- paste("../csvfiles/", filecode, sep="")
numfolds <- 25
res <- matrix(NA, numfolds, 2)
pred <- NULL

for (cvno in 10:17){
	set.seed(0)
	dat <- read.csv(paste(fileroot, "1f", cvno, 'a.csv', sep=''), header=F)
	n <- nrow(dat)
	d <- ncol(dat)
	train <- dat[3:n,]
	sm <- dat[1,1]
	ssd <- dat[2,1]
	test <- read.csv(paste(fileroot, "1f", cvno, 'b.csv', sep=''), header=F)
	truth <- test[,1]
	te_rf <- (truth - dat[1,1])/dat[2,1]
	#test[,1] <- NA
	
	# out.rf <- randomForest(x=train[,-1], y=train[,1],
	# 	xtest=test[,-1], ytest=te_rf,
	# 	ntree=1200, do.trace=100)
	# pred2 <- out.rf$test$predicted * ssd + sm
	# res[cvno,2] <- sum((truth-pred2)^2)
	res[cvno,1] <- sum((truth-mean(truth))^2)

	# names(train) <- paste('V', 1:d, sep="")
	# names(test) <- paste('V', 1:d, sep="")
	# out1 <- lm.ridge(V1 ~ ., data=train, lambda=c(0,exp(-100:20/10)))
	# isc <- which.min(out1$GCV)
	# print(isc)
	# print((out1$GCV[1] - out1$GCV[isc])/out1$GCV[isc])
	# pred1 <- out1$ym + out1$coef[,isc] %*% ((t(test[,-1]) - out1$xm)/out1$scales)
	# pred1 <- as.double(pred1)
	# pred3 <- pred1 * ssd + sm
	# res[cvno,3] <- sum((truth-pred3)^2)
	# # sum((test[,1]-pred1)^2)
	# # # [1] 171.7146
	# # sum((test[,1]-pred1)^2)/sum((test[,1]-mean(test[,1]))^2)
	# # # [1] 0.3527157
	#
	# out2 <- getpred.knn(train, test)
	# pred4 <- out2$pred * ssd + sm
	# res[cvno,4] <- sum((truth-pred4)^2)
	#
	# out.glm <- glmnet(as.matrix(train[,-1]), train[,1])
	# isc <- sum(out.glm$dev.ratio < .99*max(out.glm$dev.ratio))
	# pred.glm <- as.double(as.matrix(cbind(1, test[,-1])) %*%
	# 	coef(out.glm,s=out.glm$lambda[isc]))
	# pred5 <- pred.glm * ssd + sm
	# res[cvno,5] <- sum((truth-pred5)^2)
	#
	# cat('\n\nPreliminary results for cvno =',cvno,'::',round(res[cvno,1:5],4),'\n\n')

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

	#pr <- run.mclust_v2(X=train, sampsize=nrow(train), seedno=2015, cmax=30)
	# Need a subsample of rows for speed purposes:
	pr <- run.mclust_v2B(X=train, sampsize=4000, seedno=2015, cmax=50)
	savename <- paste("run_v3C_", filecode, "_mclust", cvno, ".Rdata", sep="")
	save(pr, file=savename)
	cat('Sample size is',pr$n,'\n')
	bl <- exp(pr$bic/pr$n); bl <- bl/sum(bl)
	wl <- pr$wt * rep(bl, 1:length(bl)); wl <- wl/sum(wl)
	opt.beta <- 1

	so.dir="../../code"
	out <- MPDPM(X=train, S=pr$mat, wl=wl, n=250, J=800,
			 Burn=2000, Thin=5, seed="patrick",
	         a=1, b=opt.beta, so.dir=so.dir, Xtest=test,
			 yind=1, out.type=4, printlevel=2, iterprint=1000)
	pred6 <- out * ssd + sm
	res[cvno,2] <- sum((truth-pred6)^2)
	cat('\n\n ==== Post-MPDPM results for cvno =',cvno,'::', res[cvno,], '\n\n')

	# out <- DPMG(X=train, S=pr$mat[,,1], wl=wl[1], n=200, J=800,
	# 		 Burn=4000, Thin=10, seed="patrick", kappa=1,
	#          a=1, b=opt.beta, so.dir=so.dir, Xtest=test,
	# 		 yind=1, out.type=4, printlevel=2, iterprint=1000)
	# pred7 <- out * ssd + sm
	# res[cvno,7] <- sum((truth-pred7)^2)

	cat('\n ***** \n ***** \n')
	cat('Results for cvno =',cvno,'::', res[cvno,],'\n')
	cat('\nTotals at cvno =',cvno,'::', colSums(res, na.rm=T))
	cat('\n ***** \n ***** ')

	savename <- paste("run_v3_", filecode, "_D5B.Rdata", sep="")
	pred <- rbind(pred, cbind(cvno, truth, pred6))
	save(res, pred, file=savename)
}
cat('\n\nFinal results :',colSums(res, na.rm=T),'\n')
	
	
	
	





