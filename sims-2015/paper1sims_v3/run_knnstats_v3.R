## Final KMix p=6 simulations.
##
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3")
source("kmixfun_v34.R")

library(FNN)
getpredv3.knn <- function(train, test, yind=1){
    kr <- 1:40 * 3
    kr <- kr[kr < nrow(train)/2]
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    kmin <- kr[which.min(kres)]
    cat(' kNN: initial k =', kmin, '...')
    kr <- (kmin-14):(kmin+14)
    kr <- kr[kr > 0]
    if (kmin >= 90){
        kr <- 15:40 * 5
        kr <- kr[kr < nrow(train)/2]
        kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
        kmin <- kr[which.min(kres)]
        kr <- seq(kmin-18,kmin+18,by=2)
    }
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    names(kres) <- kr 
    cat(' with best k =', kr[which.min(kres)], ' (', kr[1], '--', kr[length(kr)], ')\n')
    return(list(
        pred=knn.reg(train[,-yind], test=as.matrix(test[,-yind]), y=train[,yind], kr[which.min(kres)])$pred,
        k=kr[which.min(kres)], val=kres)
           )
}



library(parallel)
sodir <- "code/"

## run.testcases <- function(Xdim, seedno){
for (Xdim in c(8,16)){
    for (seedno in 1:25){
        for (caseno in 1:10){

            thisdir <- paste('tc_v3/tc',Xdim,'_',caseno,'/',sep='')

            ## X <- datagen_v3.fun(Xdim=Xdim, caseno=caseno, seedno=seedno)
            train <-  read.table(file=paste(thisdir,"train",seedno,".csv",sep=''),
                                 header=F, sep=',')
            test <-  read.table(file=paste(thisdir,"test",seedno,".csv",sep=''),
                                header=F, sep=',')
            cat("For ",Xdim,"/",caseno,"/",seedno,": dimension of train is:",
                dim(train),", and test is:",dim(test),"\n")

            ## ## this saves the first rows of the test cases, to ensure the EM results are the same
            ## write.table(matrix(c(Xdim,caseno,seedno,as.double(train[1,])),nrow=1),
            ##             file="runv3_tr1.csv",sep=',',append=TRUE,row.names=F,col.names=F)
            ## write.table(matrix(c(Xdim,caseno,seedno,as.double(test[1,])),nrow=1),
            ##             file="runv3_te1.csv",sep=',',append=TRUE,row.names=F,col.names=F)

            # set.seed(2015)
            # totaltime1 <- system.time({
            #     myprior <- run.mclust_v2(train, sampsize=2000, seedno=seedno, cmax=3, printlevel=2)
            #     ## ##        opt.beta <- 1/find.alpha(myprior$prob)
            #     ## ## removed opt.beta so reduce parameterization.
            #     opt.beta=1
            # })
            # totaltime1 <- as.double(totaltime1[1])

            # Burn=2500; J=1000; Thin=5
            # if (caseno %% 2 == 1){
            #     Burn=5000; Thin=10
            # }
            
            # set.seed(2015)
            # totaltime2 <- system.time({
            #     ## pred.kmix <- MPDPM(X=train, S=myprior$mat, wl=myprior$wt, n=40, Burn=Burn, J=J, Thin=Thin,
            #     ##                    printlevel=2, iterprint=25000, a=1, b=opt.beta,
            #     ##                    seed=paste("seed",Xdim,caseno,seedno,sep=""), so.dir=sodir,
            #     ##                    Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
            # })
            # totaltime2 <- as.double(totaltime2[1])
            # if (caseno %in% 3:4){
            #     errin <- read.csv('results_v34B.csv', header=F)
            # } else {
            #     errin <- read.csv('results_v34.csv', header=F)
            # }
            # rowno <- intersect(intersect(which(errin$V1 == Xdim), which(errin$V2 == caseno)), which(errin$V3 == seedno)) 
            # err1 <- errin$V5[rowno]
            # cat("     +=+",Xdim,"+",caseno,"+  KMix finished for seedno",seedno,": error ",round(err1,5),
            #     ":: in",totaltime1+totaltime2,"sec...\n")

            # Burn=5000; J=1000; Thin=5
            # if (caseno %% 2 == 1){
            #     Burn=10000; Thin=10
            # }
            # set.seed(2015)
            # totaltime3 <- system.time({
            #     pred.bmix <- DPMG(X=train, S=myprior$mat[,,1], wl=myprior$wt, n=40,
            #                       kappa=1, Burn=Burn, J=J, Thin=Thin,
            #                       printlevel=2, iterprint=25000, a=1, b=opt.beta,
            #                       seed=paste("seed",seedno,sep=""), so.dir=sodir,
            #                       Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
            # })
            # totaltime3 <- as.double(totaltime3[1])
            # err2 <- sq.err(pred.bmix,y=test[,1],printout=F)
            # cat("     +=+",Xdim,"+",caseno,"+  BMix finished for seedno",seedno,"::::::: error ",round(err2,5),
            #     " (",round(err1/err2,3),") :: in",totaltime3,"sec...\n")

            set.seed(2015)

            totaltime4 <- system.time({
                pred.knn <- getpredv3.knn(train, test, yind=1)
            })
            totaltime4 <- as.double(totaltime4[1])
            err3 <- sq.err(pred.knn$pred, y=test[,1], printout=F)
            kval <- pred.knn$k
            cat("     +=+",Xdim,"+",caseno,"+  kNN finished for seedno",seedno,"::::::: error ",round(err3,5),
                " (",kval,") :: in",totaltime4,"sec...\n")

            # cat(" #####################################################################################\n")
            # cat(" ===== ",Xdim,"",caseno,"",seedno,":: errors ::",round(err1,5),
            #     round(err2,5),round(err3,5)," :: ",round(err1/err2,4),round(err1/err3,4)," =====\n")
            cat(" #####################################################################################\n")

            write.table(matrix(c(Xdim, caseno, seedno, err3, kval, totaltime4), nrow=1),
                        file="results_knnv3.csv",sep=',',append=TRUE,row.names=F,col.names=F)
        }
        ## return(NULL)
    }

}
## out <- mclapply(1:25, function(i){run.testcases(Xdim=6, seedno=i)},mc.cores=5)
