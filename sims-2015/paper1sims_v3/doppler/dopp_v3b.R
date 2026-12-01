# file v3b for 10, 1 clusters (plot 2)
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/doppler")
## This is a test file to see how the prior for y in the mixture should be composed.
source("../kmixfun_v34.R")
## but use the kmix2.so file from this directory:
sodir <- "../code"
library(parallel)

runtest.fun <- function(seedno){

    yind <- 1
    N <- 2048
    ## great results: seedno=2013, N=2048*2, N/16
    x <- (1:N)/N
    set.seed(seedno)
    x <- sample(x)  # to have randomized order to x
    r1 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
    set.seed(seedno)
    y1 <- r1 + rnorm(length(r1),0,.1)
    train <- cbind(y1, x)
    x <- (1:5000)/5000
    r2 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
    test <- cbind(r2, x)

    cat("For ",seedno,": dimension of train is:",dim(train),", and test is:",dim(test),"\n")

    set.seed(2015)
    totaltime1 <- system.time({
        myprior <- run.mclust_v2(train, sampsize=2048, seedno=seedno, cmax=10, printlevel=1)
        ## ##        opt.beta <- 1/find.alpha(myprior$prob)
        ## ## removed opt.beta so reduce parameterization.
        opt.beta <- 1
    })
    totaltime1 <- as.double(totaltime1[1])

    Burn=500; J=100; Thin=5

    set.seed(2015)
    totaltime2 <- system.time({
        pred.kmix <- MPDPM(X=train, S=myprior$mat, wl=myprior$wt, n=40, Burn=Burn, J=J, Thin=Thin,
                           printlevel=2, iterprint=25000, a=1, b=opt.beta,
                           seed=paste("seed",seedno,sep=""), so.dir=sodir,
                           Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
    })
    totaltime2 <- as.double(totaltime2[1])
    err1 <- sq.err(pred.kmix,y=test[,1],printout=F)
    cat("     +=+",seedno,"+ MPDPM-10 finished ::::: error ",round(err1,5),":: in",totaltime2,"sec...\n")
    write.table(matrix(c(seedno, err1, pred.kmix), nrow=1),
                file="dopp_v3b_mpdpm10.csv",sep=',',append=TRUE,row.names=F,col.names=F)


    set.seed(2015)
    Burn=500; J=100; Thin=5
    myprior$mat[,,2] <- myprior$mat[,,1]
    totaltime3 <- system.time({
        pred.bmix <- MPDPM(X=train, S=myprior$mat[,,1:2], wl=myprior$wt[1:2], n=40,
                          Burn=Burn, J=J, Thin=Thin,
                          printlevel=2, iterprint=25000, a=1, b=opt.beta,
                          seed=paste("seed",seedno,sep=""), so.dir=sodir,
                          Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
    })
    totaltime3 <- as.double(totaltime3[1])
    err2 <- sq.err(pred.bmix,y=test[,1],printout=F)
    cat("     +=+",seedno,"+  MPDPM-01 finished ::::: error ",round(err2,5)," (",round(err1/err2,4),
        ") :: in",totaltime3,"sec...\n")
    write.table(matrix(c(seedno, err2, pred.bmix), nrow=1),
                file="dopp_v3b_mpdpm01.csv",sep=',',append=TRUE,row.names=F,col.names=F)

}

out <- mclapply(1:25, runtest.fun, mc.cores=3)
