## Final KMix p=6 simulations.
##
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3")
source("kmixfun_v34.R")
source("otherfun.R")

##library(parallel)
library(locfit)
sodir <- "code/"

### THIS EFFORT WAS ABORTED.
### FUNCTION locfit CAUSES MEMORY MAPPING PROBLEMS FOR LARGE DATA (d=8).
### R CRASHES.

Xdim=8; seedno=1

##    for (caseno in 1:10){

thisdir <- paste('tc_v3/tc',Xdim,'_',caseno,'/',sep='')

## X <- datagen_v3.fun(Xdim=Xdim, caseno=caseno, seedno=seedno)
train <-  read.table(file=paste(thisdir,"train",seedno,".csv",sep=''),
 header=F, sep=',')
test <-  read.table(file=paste(thisdir,"test",seedno,".csv",sep=''),
    header=F, sep=',')
cat("For ",Xdim,"/",caseno,"/",seedno,": dimension of train is:",
    dim(train),", and test is:",dim(test),"\n")

set.seed(0)
cvid = rep(1:20, length=nrow(train))

train <- as.matrix(train)
test <- as.matrix(test)
bdwd = 1.2
dmat = matrix(NA, nrow(test), nrow(train))
for (j in 1:nrow(train))
    dmat[,j] = dmvnorm(test[,-1], train[j,-1], bdwd^2 * diag(ncol(train)-1))

for (i in 1:nrow(test)){
    if (i %% 10 == 0) cat(i,'')
    out1 = locfit(V1 ~ . + 1, data=as.data.frame(train), weights=dmat[i,])
    pred1 = predict(out1)


pred1 = predict(out1, dtest[,-1])
indx = !is.na(pred1)
sum((pred1[indx] - test[indx,1])^2)/sum((mean(test[indx,1]) - test[indx,1])^2)




















            ## ## this saves the first rows of the test cases, to ensure the EM results are the same
            ## write.table(matrix(c(Xdim,caseno,seedno,as.double(train[1,])),nrow=1),
            ##             file="runv3_tr1.csv",sep=',',append=TRUE,row.names=F,col.names=F)
            ## write.table(matrix(c(Xdim,caseno,seedno,as.double(test[1,])),nrow=1),
            ##             file="runv3_te1.csv",sep=',',append=TRUE,row.names=F,col.names=F)

set.seed(2015)
totaltime1 <- system.time({
    myprior <- run.mclust_v2(train, sampsize=2000, seedno=seedno, cmax=12, printlevel=2)
                    ##        opt.beta <- 1/find.alpha(myprior$prob)
                    ## removed opt.beta so reduce parameterization.
                    opt.beta=1
                    })
totaltime1 <- as.double(totaltime1[1])

            ## This was original version:
            Burn=50; J=50; Thin=3

            set.seed(2015)
            totaltime3 <- system.time({
                pred.mix1 <- MPDPM(X=train, S=myprior$mat, wl=myprior$wt, n=40, 
                   Burn=Burn, J=J, Thin=Thin,
                   printlevel=2, iterprint=25000, a=1, b=opt.beta,
                   seed=paste("seed",seedno,sep=""), so.dir=sodir,
                   Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
                })
            totaltime3 <- as.double(totaltime3[1])
            err1 <- sq.err(pred.mix1,y=test[,1],printout=F)
            cat("     +=+",Xdim,"+",caseno,"+  MPDPM-extended finished for seedno",seedno,"::::::: error ",round(err1,5),
                ":: in",totaltime3,"sec...\n")

            
            set.seed(2015)
            totaltime2 <- system.time({
                pred.mix2 <- DPMG(X=train, S=myprior$mat[,,1], wl=myprior$wt, n=40, 
                  kappa=1, Burn=Burn, J=J, Thin=Thin,
                  printlevel=2, iterprint=25000, a=1, b=opt.beta,
                  seed=paste("seed",seedno,sep=""), so.dir=sodir,
                  Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
                })
            totaltime2 <- as.double(totaltime2[1])
            err2 <- sq.err(pred.mix2,y=test[,1],printout=F)
            cat("     +=+",Xdim,"+",caseno,"+  DPMG-extended finished for seedno",seedno,": error ",round(err2,5),
                ":: in",totaltime1+totaltime2,"sec...\n")

            set.seed(2015)

            totaltime4 <- system.time({
                pred.knn <- getpred.knn(train, test, yind=1)
                })
            totaltime4 <- as.double(totaltime4[1])
            err3 <- sq.err(pred.knn$pred,y=test[,1],printout=F)
            cat("     +=+",Xdim,"+",caseno,"+  kNN finished for seedno",seedno,"::::::: error ",round(err3,5),
                ":: in",totaltime4,"sec...\n")

            cat(" #####################################################################################\n")
            cat(" ===== ",Xdim,"",caseno,"",seedno,":: errors ::",round(err1,5),
                round(err2,5),round(err3,5)," :: ",round(err1/err2,4),round(err1/err3,4)," =====\n")
            cat(" #####################################################################################\n")

            write.table(matrix(c(Xdim, caseno, seedno, opt.beta, err1, err2, err3, totaltime1,
             sum((test[,1]-mean(test[,1]))^2), sum((train[,1]-mean(train[,1]))^2),
             totaltime1+totaltime2, totaltime3, totaltime4,
             myprior$rl[1:8], err1/err2), nrow=1),
            file="results_v34BS.csv",sep=',',append=TRUE,row.names=F,col.names=F)
        }
        return(NULL)
    }
out <- mclapply(1:8, function(i){run.testcases(Xdim=8, seedno=i)},mc.cores=2)

out <- mclapply(1:4, function(i){run.testcases(Xdim=16, seedno=i)},mc.cores=2)
