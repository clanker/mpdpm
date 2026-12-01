## Final KMix p=6 simulations.
##
setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3")
source("kmixfun_v34.R")
source("otherfun.R")

library(parallel)
sodir <- "code/"

## run.testcases <- function(Xdim, seedno){
for (Xdim in 16){
    for (seedno in 1:25){

        ## added code to rerun from 16/12/9
        caserange = 1:10
        if (seedno < 12){
            caserange = rep(0,0)
        } else if (seedno == 12){
            caserange = 9:10
        }
        ## end added code
        
        for (caseno in caserange){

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

            set.seed(2015)
            totaltime1 <- system.time({
                myprior <- run.mclust_v2(train, sampsize=2000, seedno=seedno, cmax=3, printlevel=2)
                ## ##        opt.beta <- 1/find.alpha(myprior$prob)
                ## ## removed opt.beta so reduce parameterization.
                opt.beta=1
            })
            totaltime1 <- as.double(totaltime1[1])

            Burn=2500; J=1000; Thin=5
            if (caseno %% 2 == 1){
                Burn=5000; Thin=10
            }
            
            Burn=5000; J=1000; Thin=5
            if (caseno %% 2 == 1){
                Burn=10000; Thin=10
            }
            set.seed(2015)
            totaltime3 <- system.time({
                pred.bmix <- DPMG(X=train, S=myprior$mat[,,1], wl=myprior$wt, n=40,
                                  kappa=1, Burn=Burn, J=J, Thin=Thin,
                                  printlevel=2, iterprint=25000, a=1, b=opt.beta,
                                  seed=paste("seed",seedno,sep=""), so.dir=sodir,
                                  Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
            })
            totaltime3 <- as.double(totaltime3[1])
            err2 <- sq.err(pred.bmix,y=test[,1],printout=F)
            cat("     +=+",Xdim,"+",caseno,"+  BMix finished for seedno",seedno,"::::::: error ",round(err2,5),
               " :: in",totaltime3,"sec...\n")

            write.table(matrix(c(Xdim, caseno, seedno, err2, totaltime3), nrow=1),
                        file="results_v39C.csv",sep=',',append=TRUE,row.names=F,col.names=F)
        }
        ## return(NULL)
    }


}
## out <- mclapply(1:25, function(i){run.testcases(Xdim=6, seedno=i)},mc.cores=5)
