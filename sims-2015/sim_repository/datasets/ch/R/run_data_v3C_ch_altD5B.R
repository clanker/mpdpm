setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/runfiles")
#source("../creation/creation_fxns.R")
source("../../kmixfun_v34.R")
source("../../otherfun.R")
sodir <- "../../code"
filecode <- "ch"

library(MASS)
library(glmnet)
fileroot <- paste("../csvfiles/", filecode, sep="")
numfolds <- 10
res <- matrix(NA, numfolds, 2)
pred <- NULL

for (cvno in 6:10){ 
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
	
	res[cvno,1] <- sum((truth-mean(truth))^2)

	# out2 <- getpredv3.knn(train, test)
	# pred4 <- out2$pred * ssd + sm
	# res[cvno,4] <- sum((truth-pred4)^2)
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

	#pr <- run.mclust_v2B(X=train, sampsize=4000, seedno=2015, cmax=50)
	### pr already saved from run_data_v3C_ch_altD1 through altD3.
	savename <- paste("run_v3C_", filecode, "_mclust", cvno, ".Rdata", sep="")
	load(file=savename)
	
	bl <- exp(pr$bic/pr$n); bl <- bl/sum(bl)
	cat('Sample size is',pr$n,'\n')
	wl <- pr$wt * rep(bl, 1:length(bl)); wl <- wl/sum(wl)
	opt.beta <- 1

	so.dir="../../code"
	out <- MPDPM(X=train, S=pr$mat, wl=wl, n=300, J=1000,
			 Burn=2500, Thin=5, seed="patrick", 
	         a=1, b=opt.beta, so.dir=so.dir, Xtest=test,
			 yind=1, out.type=4, printlevel=2, iterprint=250)
	pred6 <- out * ssd + sm
	res[cvno,2] <- sum((truth-pred6)^2)
	cat('\n\n ==== Post-MPDPM results for cvno =',cvno,'::',res[cvno,],'\n\n')

	# out <- DPMG(X=train, S=pr$mat[,,1], wl=wl[1], n=200, J=800,
	# 		 Burn=4000, Thin=10, seed="patrick", kappa=1,
	#          a=1, b=opt.beta, so.dir=so.dir, Xtest=test,
	# 		 yind=1, out.type=4, printlevel=2, iterprint=500)
	# pred7 <- out * ssd + sm
	# res[cvno,7] <- sum((truth-pred7)^2)

	# cat('\n ***** \n ***** \n')
	# cat('Results for cvno =',cvno,'::',round(res[cvno,],2),'\n')
	# cat('\nTotals at cvno =',cvno,'::',round(colSums(res, na.rm=T),2))
	# cat('\n ***** \n ***** ')

	savename <- paste("run_v3C_", filecode, "_altD5B.Rdata", sep="")
	pred <- rbind(pred, cbind(cvno, truth, pred6))
	save(res, pred, file=savename)
}
cat('\n\nFinal results :',colSums(res),'\n')
	
	
	
	





