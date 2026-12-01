library(FNN)
library(mda)
library(randomForest)
library(gbm)
getpred.em <- function(X, lambda, mu, sigma, yind){
    d <- ncol(X)
    n <- length(lambda)
    xind <- setdiff(1:d, yind)

    parmat <- matrix(NA, 1+d+d^2, n)
    parmat[1,] <- lambda
    for (j in 1:n){
        parmat[1+1:d,j] <- mu[[j]]
        parmat[-(1:(d+1)),j] <- as.double(sigma[[j]])
    }
    as.double(iterpred.fun(parmat, mat=X[,xind], d=d, xind=xind, yind=yind))
}
getpredv3.knn <- function(train, test, yind=1){
    kr <- 1:40 * 3
    kr <- kr[kr < nrow(train)/2]
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    kmin <- kr[which.min(kres)]
    cat(' kNN: initial k =', kmin, '...')
    kr <- (kmin-14):(kmin+14)
    kr <- kr[kr > 0]
    if (kmin >= 90){
        kr <- 15:50 * 5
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
getpred.knn <- function(train, test, yind=1){
    kr <- 1:30 * 5
    kr <- kr[kr < nrow(train)/2]
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    kmin <- kr[which.min(kres)]
    cat(' kNN: initial k =', kmin, '...')
    kr <- (kmin-10):(kmin+10)
    kr <- kr[kr > 0]
    if (kmin >= 140){
        kr <- 10:20 * 10
        kr <- kr[kr < nrow(train)/2]
        kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
        kmin <- kr[which.min(kres)]
        kr <- seq(kmin-15,kmin+15,by=3)
    }
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    names(kres) <- kr 
    cat(' with best k =', kr[which.min(kres)], ' (', kr[1], '--', kr[length(kr)], ')\n')
    return(list(
        pred=knn.reg(train[,-yind], test=as.matrix(test[,-yind]), y=train[,yind], kr[which.min(kres)])$pred,
        k=kr[which.min(kres)], val=kres)
           )
}
getpred.knncl <- function(train, test, yind=1){
    kr <- 1:20 * 5
    kr <- kr[kr < nrow(train)/2]
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    kmin <- kr[which.min(kres)]
    cat(' kNN: initial k =', kmin, '...')
    kr <- (kmin-10):(kmin+10)
    kr <- kr[kr > 0]
    if (kmin >= 80){
        kr <- 6:25 * 10
        kr <- kr[kr < nrow(train)/2]
        kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
        kmin <- kr[which.min(kres)]
        kr <- seq(kmin-15,kmin+15,by=3)
    }
    kres <- sapply(kr, function(i){knn.reg(train[,-yind], test=NULL, y=train[,yind], k=i)$PRESS})
    names(kres) <- kr 
    cat(' with best k =', kr[which.min(kres)], ' (', kr[1], '--', kr[length(kr)], ')\n')
    return(list(
        pred=knn.reg(train[,-yind], test=as.matrix(test[,-yind]), y=train[,yind], kr[which.min(kres)])$pred,
        k=kr[which.min(kres)], val=kres)
           )
}
getpred.mars <- function(train, test, yind=1, startval=NULL, seedno=0, cvfolds=5, intlevel=NULL){
    ## if intlevel != NULL, then run just for that interaction level
    set.seed(seedno)
    N <- nrow(train)
    if (!is.null(intlevel)){
        warning("May not be good idea to use specified intlevel.")
        if (intlevel > (ncol(train)-1)){
            cat('\nNote: reducing getpred.mars:\'intlevel\' to d-1.\n')
            intlevel <- ncol(train)-1
        }   
        idx <- sample(1:nrow(train),min(nrow(train),1000+nrow(train)/10))
        datt <- as.data.frame(train[idx,])
        datu <- as.data.frame(test)
        names(datt)[yind] <- "Yind"
        names(datu)[yind] <- "Yind"
        if (intlevel <= 1){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ . - 1, data=datt))
            datu <- model.matrix(Yind ~ . - 1, data=datu)
        } else if (intlevel <= 2){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*. - 1, data=datu)
        } else if (intlevel <= 3){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*. - 1, data=datu)
        } else if (intlevel <= 4){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*. - 1, data=datu)
        } else if (intlevel <= 5){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*. - 1, data=datu)
        } else if (intlevel <= 6){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*.*. - 1, data=datu)
        } else if (intlevel <= 7){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=datu)
        } else if (intlevel <= 8){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=datu)
        } else if (intlevel <= 9){
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=datu)
        } else {
            datt <- cbind(V1=datt$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=datt))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=datu)
        }
        out <- mars(x=datt[,-1], y=datt[,1], degree=1, penalty=log(nrow(train)), trace.mars=F)
        return(list(pred=predict(out, newdata=datu)))
    } else {
        isx <- sample(1:cvfolds, nrow(train), replace=TRUE)
        if (is.null(startval)){
            startval <- round(ncol(train)/2 + .5)
            downpenalty <- uppenalty <- 0
            downadvantage <- upadvantage <- 0            
        } else {
            downpenalty <- uppenalty <- 1
            downadvantage <- upadvantage <- 1            
        }
        intres <- matrix(1:(ncol(train)-1),ncol(train)-1,2)
        intres[,2] <- Inf
        downpenalty <- uppenalty <- 0
        downadvantage <- upadvantage <- 0
        train <- as.data.frame(train)
        test <- as.data.frame(test)
        names(train)[yind] <- "Yind"
        names(test)[yind] <- "Yind"
        cat("Starting downward search.\n")

        for (intlevel in startval:1){
            if (intlevel == 1){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ . - 1, data=train))
            } else if (intlevel == 2){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*. - 1, data=train))
            } else if (intlevel == 3){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*. - 1, data=train))
            } else if (intlevel == 4){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*. - 1, data=train))
            } else if (intlevel == 5){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*. - 1, data=train))
            } else if (intlevel == 6){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*. - 1, data=train))
            } else if (intlevel == 7){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=train))
            } else if (intlevel == 8){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=train))
            } else if (intlevel == 9){
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=train))
            } else {
                datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=train))
            }
            intres[intlevel,2] <- 0
            for (cvno in 1:cvfolds){
                out <- mars(x=datt[isx != cvno,-1], y=datt[isx != cvno,1], degree=1,
                            penalty=log(sum(isx == cvno)), trace.mars=F)
                intres[intlevel,2] <- intres[intlevel,2] +
                    sum((predict(out, newdata=datt[isx == cvno,-1]) - train$Yind[isx == cvno])^2)/N
            }
            cat("  Interaction depth =",intlevel,"  SSE:",intres[intlevel,2],"\n")
            
            if (intres[intlevel,2] > min(intres[,2])){
                downpenalty <- downpenalty + 1
            } else if(intres[intlevel+1,2] < Inf){
                downadvantage <- downadvantage + 1
            }
            if (downpenalty == 2){
                break
            }
        }
        cat("Stopping downward search.  [", downadvantage, "]\n")
        
        if (downadvantage < 2){
            cat("Starting upward search.\n")

            for (intlevel in (startval+1):min(10,ncol(train)-1)){
                if (intlevel == 2){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*. - 1, data=train))
                } else if (intlevel == 3){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*. - 1, data=train))
                } else if (intlevel == 4){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*. - 1, data=train))
                } else if (intlevel == 5){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*. - 1, data=train))
                } else if (intlevel == 6){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*. - 1, data=train))
                } else if (intlevel == 7){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=train))
                } else if (intlevel == 8){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=train))
                } else if (intlevel == 9){
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=train))
                } else {
                    datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=train))
                }
                intres[intlevel,2] <- 0
                for (cvno in 1:cvfolds){
                    out <- mars(x=datt[isx != cvno,-1], y=datt[isx != cvno,1], degree=1,
                                penalty=log(sum(isx == cvno)), trace.mars=F)
                    intres[intlevel,2] <- intres[intlevel,2] +
                        sum((predict(out, newdata=datt[isx == cvno,-1]) - train$Yind[isx == cvno])^2)/N
                }
                cat("  Interaction depth =",intlevel,"  SSE:",intres[intlevel,2],"\n")

                if (intres[intlevel,2] > min(intres[,2])){
                    uppenalty <- uppenalty + 1
                    if (intres[intlevel,2] > 1.1*min(intres[,2])){
                        uppenalty <- uppenalty + 1
                    }
                } else {
                    upadvantage <- upadvantage + 1
                }
                if (uppenalty + downadvantage == 2){
                    break
                }
            }
        }
        cat("Stopping upward search.  [", upadvantage, "]\n")

        intlevel <- which.min(intres[,2])
        if (intlevel == 1){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ . - 1, data=train))
            datu <- model.matrix(Yind ~ . - 1, data=test)
        } else if (intlevel == 2){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*. - 1, data=test)
        } else if (intlevel == 3){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*. - 1, data=test)
        } else if (intlevel == 4){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*. - 1, data=test)
        } else if (intlevel == 5){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*. - 1, data=test)
        } else if (intlevel == 6){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*.*. - 1, data=test)
        } else if (intlevel == 7){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*. - 1, data=test)
        } else if (intlevel == 8){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*. - 1, data=test)
        } else if (intlevel == 9){
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*.*. - 1, data=test)
        } else {
            datt <- cbind(V1=train$Yind, model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=train))
            datu <- model.matrix(Yind ~ .*.*.*.*.*.*.*.*.*. - 1, data=test)
        }
        out <- mars(x=datt[,-1], y=datt[,1], degree=1, penalty=log(nrow(train)), trace.mars=F)
        cat("Making predictions for interaction depth =",intlevel,"...\n")
        return(list(pred=predict(out, newdata=datu),depth=intlevel,intres=intres))
    }
}
old.getpred.gbm <- function(train, test, yind=1, nstart=1000, seedno=0, cvparts=10){
    resmat <- matrix(NA, 2, ncol(train)-1)
    NT <- 100
    shrinkval <- 0.05
    set.seed(seedno)
    isx2 <- sample(1:cvparts, nrow(train), replace=T)
    restart <- TRUE
    shrinkset <- FALSE
    intstart <- 1
    while(restart){
	cat('Running GBM with shrinkage =', round(shrinkval,4),'...\n')
	restart <- FALSE
        for (intdep in intstart:(ncol(train)-1)){
            if (intdep == 1) ntrees <- nstart*1.5 else ntrees <- nstart
            ntres <- rep(0,NT)
            names(ntres) <- round(ntrees*(1:NT)/NT)
            for (isx2no in 1:max(isx2)){
                fit2 <- gbm.fit(x=train[isx2 != isx2no,-yind],y=train[isx2 != isx2no,yind],
                    distribution="gaussian",shrinkage=shrinkval,
                    n.trees=ntrees, interaction.depth=intdep,
                    n.minobsinnode=10,verbose=F,bag.fraction=.5)
                for (nt in 1:NT){
                    pred2 <- predict(fit2, train[isx2 == isx2no,-1], n.trees=round(ntrees*nt/NT))
                    ntres[nt] <- ntres[nt] + sum((pred2 - train[isx2 == isx2no,yind])^2)
                }
                ntmin <- round(which.min(ntres)*ntrees/NT)
            }
            cat("  Final SSE for", intdep, "interactions: ",resmat[1,intdep]<-min(ntres), 
                "at ntmin=", resmat[2,intdep] <- ntmin, "\n")

            if (!shrinkset & (intdep == 1 & !(ntmin %in% round(.75*nstart):nstart))){
                restart <- TRUE
                if (ntmin > nstart) shrinkval <- shrinkval * ntmin / nstart
                if (ntmin < 0.75*nstart) shrinkval <- shrinkval * ntmin / nstart / 0.75
                break
            }

            shrinkset <- TRUE
            
            if (ntmin == ntrees){
                restart <- TRUE
                intstart <- intdep
                nstart <- round(2*nstart,-1)
                break
            }	
        }
    }
    intmin <- which.min(resmat[1,])
    ntmin <- resmat[2,intmin]
    fit2 <- gbm.fit(x=train[,-yind],y=train[,yind],distribution="gaussian",shrinkage=shrinkval,
        n.trees=ntmin,interaction.depth=intmin,n.minobsinnode=10,
        verbose=F,bag.fraction=.5)
    return(list(pred=predict(fit2, test[,-yind], n.trees=ntmin), trees=ntmin, intlevel=intmin, resmat=resmat))
}
getpred.gbm <- function(train, test, yind=1, nstart=1000, seedno=0){
    warning("This method will likely be slow. Perhaps use this to find shrinkage value and then try getpred.gbm2().")
    resmat <- matrix(NA, 2, ncol(train)-1)
    resmat[1,] <- Inf
    shrinkval <- 0.05
    set.seed(seedno)
    restart <- TRUE
    shrinkset <- FALSE
    collist <- c(yind,setdiff(1:ncol(train),yind))
    intstart <- 1
    sumerr <- 0
    while(restart){
	cat('  Running GBM with shrinkage =', round(shrinkval,4),'...\n')
	restart <- FALSE
        for (intdep in intstart:(ncol(train)-1)){
            if (intdep == 1) ntrees <- nstart*1.5 else ntrees <- nstart
            out <- gbm(V1~.,data=as.data.frame(train[,collist]),
                       distribution="gaussian",shrinkage=shrinkval,
                       n.trees=ntrees, interaction.depth=intdep,cv.folds=5,
                       n.minobsinnode=10,verbose=F,bag.fraction=.5)
            resmat[2,intdep] <- ntmin <- which.min(out$cv.error)
            resmat[1,intdep] <- out$cv.error[ntmin]


            if (!shrinkset & (intdep == 1 & !(ntmin %in% round(.75*nstart):nstart))){
                restart <- TRUE
                if (ntmin > nstart) shrinkval <- shrinkval * ntmin / nstart
                if (ntmin < 0.75*nstart) shrinkval <- shrinkval * ntmin / nstart / 0.75
                cat("  ----- MSE for", intdep, "interactions: ", resmat[1,intdep], 
                    "at ntmin=", resmat[2,intdep], "\n")
                break
            }

            ## shrinkset <- TRUE

            ## if (ntmin > .95*length(out$cv.error)){
            ##     moretrees <- TRUE
            ##     while (moretrees){
            ##         out <- gbm.more(out, n.new.trees=round(.2*ntrees))
            ##     resmat[2,intdep] <- ntmin <- which.min(out$cv.error)
            ##     resmat[1,intdep] <- out$cv.error[ntmin]
            ##     cat("  ----- MSE for", intdep, "interactions: ", resmat[1,intdep], 
            ##         "at ntmin=", resmat[2,intdep], "\n")
            ##     cat(length(out$cv.error),'\n')
            ## }

            cat("  Final MSE for", intdep, "interactions: ", resmat[1,intdep], 
                "at ntmin=", resmat[2,intdep])

            sumerr <- sumerr + (resmat[1,intdep]/min(resmat[1,]) - 1)
            cat("  cumulative percent error =", round(sumerr*100,1),"%\n") 

            if (sumerr > .1) break
        }
    }
    intmin <- which.min(resmat[1,])
    ntmin <- resmat[2,intmin]
    cat("Making predictions for", ntmin,"trees with depth of", intmin,"...\n")
    out <- gbm.fit(x=train[,-yind],y=train[,yind],distribution="gaussian",shrinkage=shrinkval,
        n.trees=ntmin,interaction.depth=intmin,n.minobsinnode=10,verbose=F,bag.fraction=.5)
    return(list(pred=predict(out, test[,-yind], n.trees=ntmin), trees=ntmin, intlevel=intmin, resmat=resmat))
}
getpred.gbm2 <- function(train, test, yind=1, nstart=2000, shrinkval=.01, seedno=0){
    ## with set shrinkage
    resmat <- matrix(NA, 2, ncol(train)-1)
    resmat[1,] <- Inf
    set.seed(seedno)
    restart <- TRUE
    collist <- c(yind,setdiff(1:ncol(train),yind))
    intstart <- 1
    sumerr <- 0
    cat('  Running GBM with shrinkage =', round(shrinkval,4),'...\n')
    while(restart){
	restart <- FALSE
        for (intdep in intstart:(ncol(train)-1)){
            if (intdep == 1) ntrees <- nstart
            out <- gbm(V1~.,data=as.data.frame(train[,collist]),
                       distribution="gaussian",shrinkage=shrinkval,
                       n.trees=ntrees, interaction.depth=intdep,cv.folds=5,
                       n.minobsinnode=10,verbose=F,bag.fraction=.5)
            resmat[2,intdep] <- ntmin <- which.min(out$cv.error)
            resmat[1,intdep] <- out$cv.error[ntmin]

            cvcutoff <- 1.01*min(out$cv.error)
            ntcutoff <- min(which(out$cv.error < cvcutoff))

            if (intdep == 1){
                ntrees <- 2*ntcutoff
                cat('  ntrees =', ntrees, '  while minimum at', which.min(out$cv.error), '\n')
            } else {
                if (ntcutoff > .9*ntrees){
                    ntrees <- 1.25*ntrees
                    cat('  Expanding trees by 25%\n')
                } else if (ntmin < .75*ntrees){
                    ntrees <- .9*ntrees
                    cat('  Reducing trees by 10%\n')
                }
            }

            cat("  Final MSE for", intdep, "interactions: ", resmat[1,intdep], 
                "at ntmin=", resmat[2,intdep], " with 1% cutoff at", ntcutoff,"trees\n")

            sumerr <- sumerr + (resmat[1,intdep]/min(resmat[1,]) - 1)
            cat("  cumulative percent error =", round(sumerr*100,1),"%\n") 

            if (sumerr > .05) break
        }
    }
    intmin <- which.min(resmat[1,])
    ntmin <- resmat[2,intmin]
    cat("Making predictions for", ntmin,"trees with depth of", intmin,"...\n")
    out <- gbm.fit(x=train[,-yind],y=train[,yind],distribution="gaussian",shrinkage=shrinkval,
        n.trees=ntmin,interaction.depth=intmin,n.minobsinnode=10,verbose=F,bag.fraction=.5)
    return(list(pred=predict(out, test[,-yind], n.trees=ntmin), trees=ntmin, intlevel=intmin, resmat=resmat))
}
getpred.stumps <- function(train, test, yind=1, nstart=1000, seedno=0){
    warning("This method will likely give poor results. Try getpred.gbm2().")
    shrinkval <- 0.05
    set.seed(seedno)
    restart <- TRUE
    collist <- c(yind,setdiff(1:ncol(train),yind))
    resmat <- rep(NA, 2)
    intstart <- 1
    sumerr <- 0
    while(restart){
	cat('  Running GBM with shrinkage =', round(shrinkval,4),'...\n')
	restart <- FALSE
        intdep <- 1
        
        if (intdep == 1) ntrees <- nstart*1.5 else ntrees <- nstart
        out <- gbm(V1~.,data=as.data.frame(train[,collist]),
                   distribution="gaussian",shrinkage=shrinkval,
                   n.trees=ntrees, interaction.depth=intdep,cv.folds=5,
                   n.minobsinnode=10,verbose=F,bag.fraction=.5)
        resmat[2] <- ntmin <- which.min(out$cv.error)
        resmat[1] <- out$cv.error[ntmin]

        if (intdep == 1 & !(ntmin %in% round(.75*nstart):nstart)){
            restart <- TRUE
            if (ntmin > nstart) shrinkval <- shrinkval * ntmin / nstart
            if (ntmin < 0.75*nstart) shrinkval <- shrinkval * ntmin / nstart / 0.75
            cat("  ----- MSE for", intdep, "interactions: ", resmat[1], 
                "at ntmin=", resmat[2], "\n")
        }
    }
    cat("  Final MSE for", intdep, "interactions: ", resmat[1], 
        "at ntmin=", resmat[2], "\n")

    intmin <- 1
    ntmin <- resmat[2]
    cat("Making predictions for", ntmin,"trees with depth of", intmin,"...\n")
    out <- gbm.fit(x=train[,-yind],y=train[,yind],distribution="gaussian",shrinkage=shrinkval,
        n.trees=ntmin,interaction.depth=intmin,n.minobsinnode=10,verbose=F,bag.fraction=.5)
    return(list(pred=predict(out, test[,-yind], n.trees=ntmin), trees=ntmin, intlevel=intmin, resmat=resmat))
}
getpred.rf <- function(train, test, yind=1, nlist=NULL, seedno=0, ntrees=500, forestsize=50){
	m <- round(sqrt(ncol(train))) 
	mlist <- seq(ceiling(m/2.5), min(ceiling(1.5*m),ncol(train)-2))
	ml <- length(mlist)
	if (is.null(nlist)){nlist <- c(2,3,5,8,12,18,25,40)}
	nl <- length(nlist)
	mlist <- rep(mlist, nl) 
	nlist <- rep(nlist, each=ml)
	res <- rep(Inf, length(nlist))	
	minres <- Inf
	for (i in 1:length(nlist)){
		try({
			outrf <- fun.rf(train, test, yind, seedno, ntrees, forestsize, mtry=mlist[i], nodesize=nlist[i])
			res[i] <- outrf$ooberr	
			if (res[i] <= minres){
				cat(sprintf('NEW MINIMUM: mtry=%i  nodesize=%i, OOB error=%2.3f. (ntrees=%i, slope=%1.4f)\n',
				  mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
				minres <- res[i]
			} else {
				# cat(sprintf('mtry=%i  nodesize=%i, OOB error=%2.3f, ntrees=%i, slope=%1.4f\n',
				# 	mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
			}
		})
	}
	res2 <- 1/5*(c(0, 0, res) + c(0, res, 0) + c(res, 0, 0))
	res2 <- res2[2:(length(res2)-1)]
	z <- rep(0, ml)
	res2 <- 1/5*(c(z, z, res) + 3*c(z, res2, z) + c(res, z, z))
	res2 <- res2[(ml+1):(length(res2)-ml)]
	res3 <- as.matrix(cbind(mlist, nlist, res2))
	for (i in 1:2){
		isx <- which(res3[,i] %in% c(min(res3[,i]),max(res3[,i])))
		res3 <- res3[-isx,]
	}
	ismin <- which.min(res3[,3])
	cat('Running a random forest with', res3[ismin,1], 'variables and', res3[ismin,2], 'nodesize...\n')
	outrf <- fun.rf(train, test, yind, seedno, ntrees, forestsize, mtry=res3[ismin,1], nodesize=res3[ismin,2])
    return(list(pred=outrf$pred,ntrees=outrf$ntrees,slope=outrf$slope,ooberr=outrf$ooberr))
}
getpred.rf2 <- function(train, test, yind=1, mlist=NULL, nlist=NULL, seedno=0, ntrees=500, forestsize=50){
	if (nrow(train) > 12000){
		set.seed(seedno)
		istr2 <- sample(1:nrow(train), round(0.5*nrow(train)))
		train2 <- train[istr2,]
	} else {
		train2 <- train
	}
	m <- round(sqrt(ncol(train))) 
	## notekeeping: set max to 3 just for "ch" data set
	##mlist <- seq(max(ceiling(m/2),3), min(ceiling(2.5*m),ncol(train)-2))
	if (is.null(mlist)){mlist <- seq(ceiling(m/3), min(ceiling(3*m),ncol(train)-2))}
	ml <- length(mlist)
	if (is.null(nlist)){nlist <- c(1,3,5,7,9,12,15,20)}
	nl <- length(nlist)
	mlist <- rep(mlist, nl) 
	nlist <- rep(nlist, each=ml)
	res <- rep(Inf, length(nlist))	
	minres <- Inf
	for (i in 1:length(nlist)){
		try({
			outrf <- fun.rf(train2, test, yind, seedno, ntrees, forestsize, mtry=mlist[i], nodesize=nlist[i])
			res[i] <- outrf$ooberr	
			if (res[i] <= minres){
				cat(sprintf('\nNEW MINIMUM: mtry=%i  nodesize=%i, OOB error=%6e. (ntrees=%i, slope=%1.4f)\n',
				    mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
				minres <- res[i]
			} else {
				cat(sprintf(' ..... mtry=%i  nodesize=%i, OOB error=%6e, ntrees=%i, slope=%1.4f\n',
					mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
				# cat('.')
			}
		})
	}
	# res2 <- 1/5*(c(0, 0, res) + c(0, res, 0) + c(res, 0, 0))
	# res2 <- res2[2:(length(res2)-1)]
	# z <- rep(0, ml)
	# res2 <- 1/5*(c(z, z, res) + 3*c(z, res2, z) + c(res, z, z))
	# res2 <- res2[(ml+1):(length(res2)-ml)]
	# res3 <- as.matrix(cbind(mlist, nlist, res2))
	# for (i in 1:2){
	# 	isx <- which(res3[,i] %in% c(min(res3[,i]),max(res3[,i])))
	# 	res3 <- res3[-isx,]
	# }
	# ismin <- which.min(res3[,3])
	# cat('Running a random forest with', res3[ismin,1], 'variables and', res3[ismin,2], 'nodesize...\n')
	# outrf <- fun.rf(train, test, yind, seedno, ntrees, forestsize, mtry=res3[ismin,1], nodesize=res3[ismin,2])
	ismin <- which.min(res)
	cat('\nRunning a random forest with', mlist[ismin], 'variables and', nlist[ismin], 'nodesize...\n')
	outrf <- fun.rf(train, test, yind, seedno, 2*ntrees, forestsize, mtry=mlist[ismin], nodesize=nlist[ismin])
    return(list(pred=outrf$pred,ntrees=outrf$ntrees,slope=outrf$slope,ooberr=outrf$ooberr))
}
fun.rf <- function(train, test, yind=1, seedno=0, ntrees=500,
	forestsize=50, mtry=NULL, nodesize=5, exitval=0, verbose=FALSE){
    set.seed(seedno)
	if(is.null(mtry)){mtry <- round(sqrt(ncol(train)))}
    pred.tr <- matrix(NA, nrow(train), round(ntrees/forestsize))
    pred.te <- matrix(NA, nrow(test), ncol(pred.tr))
    mse.tr <- rep(NA, ncol(pred.tr))
    for (j in 1:ncol(pred.tr)){
        outrf <- randomForest(x=train[,-yind], y=train[,yind],
                              xtest=test[,-yind], ytest=test[,yind],
                              mtry=mtry, ntree=forestsize,
                              do.trace=FALSE, nodesize=nodesize)
        if (j == 1){
            pred.tr[,j] <- outrf$pred
            pred.te[,j] <- outrf$test$pred
            mse.tr[j] <- sum((pred.tr[,j] - train[,yind])^2) / nrow(train)
            ##if (verbose) cat(j*forestsize,'trees:',mse.tr[j],'== ')
        } else {
            pred.tr[,j] <- ((j-1)*pred.tr[,j-1] + outrf$pred) / j
            pred.te[,j] <- ((j-1)*pred.te[,j-1] + outrf$test$pred) / j
            mse.tr[j] <- sum((pred.tr[,j] - train[,yind])^2) / nrow(train)
            ##if (verbose) cat(j*forestsize,'trees:',mse.tr[j],'== ')
        }
    }
    cmat <- data.frame(x=1:ncol(pred.tr)/4, y=mse.tr)
    ## test to see if the RF is still improving significantly
    lmcoef <- lm(y~x,data=cmat[(nrow(cmat)-4):nrow(cmat),])$coef
    if (verbose) cat('  RF slope with', nrow(cmat)*forestsize,'trees: ', lmcoef[2] / lmcoef[1], '\n')
    while(-1 * lmcoef[2] / lmcoef[1] > exitval){
        pred.tr <-  cbind(pred.tr, matrix(NA, nrow(train), 4))
        pred.te <-  cbind(pred.te, matrix(NA, nrow(test), 4))
        mse.tr <- c(mse.tr, rep(NA, 4))
        for (j in (ncol(pred.tr)-3):ncol(pred.tr)){
            outrf <- randomForest(x=train[,-yind], y=train[,yind],
                                  xtest=test[,-yind], ytest=test[,yind],
                                  mtry=mtry, ntree=forestsize,
                                  do.trace=FALSE, nodesize=nodesize)
            pred.tr[,j] <- ((j-1)*pred.tr[,j-1] + outrf$pred) / j
            pred.te[,j] <- ((j-1)*pred.te[,j-1] + outrf$test$pred) / j
            mse.tr[j] <- sum((pred.tr[,j] - train[,yind])^2) / nrow(train)
            ##if (verbose) cat(j*forestsize,'trees:',mse.tr[j],'== ')
        }
        cmat <- data.frame(x=1:ncol(pred.tr)/4, y=mse.tr)
        ## test to see if the RF is still improving significantly
        lmcoef <- lm(y~x,data=cmat[(nrow(cmat)-4):nrow(cmat),])$coef
        if (verbose) cat('  RF slope with', nrow(cmat)*forestsize,'trees: ', lmcoef[2] / lmcoef[1], '\n')
    }
	## changed ooberr calculation on 11/11, it was incorrect before. Should have made results worse.
    return(list(pred=pred.te[,j],ntrees=ncol(pred.tr)*forestsize,slope=as.double(lmcoef[2]/lmcoef[1]),
		ooberr=sum((train[,yind] - pred.tr[,ncol(pred.tr)])^2))) 
}
getpred.rf3 <- function(train, test, yind=1, nlist=NULL, seedno=0, ntrees=500, forestsize=50){
	if (nrow(train) > 12000){
		set.seed(seedno)
		istr2 <- sample(1:nrow(train), round(0.5*nrow(train)))
		train2 <- train[istr2,]
	} else {
		train2 <- train
	}
	m <- round(sqrt(ncol(train))) 
	## notekeeping: set max to 3 just for "ch" data set, always prefers 5+ so can exclude 2 as a choice.
	##mlist <- seq(max(ceiling(m/2),3), min(ceiling(2.5*m),ncol(train)-2))
	mlist <- seq(ceiling(m/3), min(ceiling(3.3*m),ncol(train)-1))
	ml <- length(mlist)
	if (is.null(nlist)){nlist <- c(1,3,5,7,9,12,15,20)}
	nl <- length(nlist)
	mlist <- rep(mlist, nl) 
	nlist <- rep(nlist, each=ml)
	res <- rep(Inf, length(nlist))	
	minres <- Inf
	for (i in 1:length(nlist)){
		try({
			outrf <- fun.rf(train2, test, yind, seedno, ntrees, forestsize, mtry=mlist[i], nodesize=nlist[i])
			res[i] <- outrf$ooberr	
			if (res[i] <= minres){
				cat(sprintf('\nNEW MINIMUM: mtry=%i  nodesize=%i, OOB error=%6e. (ntrees=%i, slope=%1.4f)\n',
				    mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
				minres <- res[i]
			} else {
				cat(sprintf(' ..... mtry=%i  nodesize=%i, OOB error=%6e, ntrees=%i, slope=%1.4f\n',
					mlist[i], nlist[i], res[i], outrf$ntrees, outrf$slope))
				# cat('.')
			}
		})
	}
	# res2 <- 1/5*(c(0, 0, res) + c(0, res, 0) + c(res, 0, 0))
	# res2 <- res2[2:(length(res2)-1)]
	# z <- rep(0, ml)
	# res2 <- 1/5*(c(z, z, res) + 3*c(z, res2, z) + c(res, z, z))
	# res2 <- res2[(ml+1):(length(res2)-ml)]
	# res3 <- as.matrix(cbind(mlist, nlist, res2))
	# for (i in 1:2){
	# 	isx <- which(res3[,i] %in% c(min(res3[,i]),max(res3[,i])))
	# 	res3 <- res3[-isx,]
	# }
	# ismin <- which.min(res3[,3])
	# cat('Running a random forest with', res3[ismin,1], 'variables and', res3[ismin,2], 'nodesize...\n')
	# outrf <- fun.rf(train, test, yind, seedno, ntrees, forestsize, mtry=res3[ismin,1], nodesize=res3[ismin,2])
	ismin <- which.min(res)
	cat('\nRunning a random forest with', mlist[ismin], 'variables and', nlist[ismin], 'nodesize...\n')
	outrf <- fun.rf(train, test, yind, seedno, 2*ntrees, forestsize, mtry=mlist[ismin], nodesize=nlist[ismin])
    return(list(pred=outrf$pred,ntrees=outrf$ntrees,slope=outrf$slope,ooberr=outrf$ooberr))
}
getpred.ridge <- function(train, test, llist=NULL){
	d <- ncol(train)
	names(train) <- paste('V', 1:d, sep="")
	names(test) <- paste('V', 1:d, sep="")
	if (is.null(llist)) {llist <- c(0,exp(-200:100/20))}
	out1 <- lm.ridge(V1 ~ ., data=train, lambda=llist)
	isc <- which.min(abs(llist-out1$kHKB))
	optlambda <- llist[isc]
	cat('Optimal lambda is', optlambda, 'with kHKB =', out1$kHKB, 
		' ( column', isc, 'of', length(llist), ')\n')
	print(out1$GCV[isc]/out1$GCV[1])
	pred1 <- out1$ym + out1$coef[,isc] %*% ((t(test[,-1]) - out1$xm)/out1$scales)
	return(as.double(pred1))
}
