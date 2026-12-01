setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/datasets_v3/runfiles")
#source("../creation/creation_fxns.R")
source("../../kmixfun_v34.R")
source("../../otherfun.R")
sodir <- "../../code"
filecode <- "bm"

# file v3_bf4.R: as optimal c is 1, run with c=2.

library(MASS)
library(glmnet)
fileroot <- paste("../csvfiles/", filecode, sep="")
numfolds <- 1
res <- matrix(NA, numfolds, 4)
pred <- NULL

for (cvno in 1:numfolds){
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
	
	out.rf <- getpred.rf3(train, test, nlist=1:25)
	pred2 <- out.rf$pred * ssd + sm
	res[cvno,2] <- sum((truth-pred2)^2)
	res[cvno,1] <- sum((truth-mean(truth))^2)

	pred1 <- getpred.ridge(train, test)
	pred3 <- pred1 * ssd + sm
	res[cvno,3] <- sum((truth-pred3)^2)

	out2 <- getpredv3.knn(train, test)
	pred4 <- out2$pred * ssd + sm
	res[cvno,4] <- sum((truth-pred4)^2)

	savename <- paste("run_v3_FINAL", filecode, "_alt.Rdata", sep="")
	pred <- rbind(pred, cbind(cvno, pred2, pred3, pred4))
	save(res, pred, file=savename)
}
cat('\n\nFinal results :',colSums(res),'\n')
	
	
	
	





