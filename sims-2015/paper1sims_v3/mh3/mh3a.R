## file: mh3
## test run of ebcp function
source("../ebcp.R")
library(mclust)
library(cluster)
library(MASS)
library(mvtnorm)
library(dummies)
library(e1071)
library(locfit)
library(mgcv)
library(FNN)
library(randomForest)
library(stats)

numseeds=10
numruns=10
resmat = matrix(NA, numseeds, 32)

## write.table(as.data.frame(matrix(resmat[1,],0,50)), file="runs/ressave.txt", append=F, row.names=F, col.names=F)

for (seedno in 1:numseeds){
    N = 2500
    nclust = 48
    set.seed(seedno)
    x = runif(5*N, -2*pi, 2*pi)
    y = runif(5*N, -2*pi, 2*pi)
    z = (1-x^2-y^2)*exp(-0.5*(x^2+y^2))
    z[1:N] = z[1:N] + rnorm(N,0,.2)
    dat = cbind(z,x,y)
    train = dat[1:N,]
    test = dat[-(1:N),]
    d = ncol(train)

    cmax = 36
    priorwt = NULL
    priormat = array(NA, dim=c(d,d,sum(1:cmax)))
    set.seed(seedno)
    biclist = rep(NA,cmax)
    biclimit = -Inf
    bicstop = FALSE
    k = 0
    while (k < cmax & !bicstop){
        k = k + 1
	out = Mclust(train, G=k,
            modelNames=c("VVV", "EEV", "VEV", "VVI")) #,"EVI", "VEI"))
	cat(out$modelName,out$bic,"/ ")
        if (k==2) biclimit = as.double(out$bic)
        if (out$bic < biclimit & k >= 16) bicstop = TRUE
	biclist[k] = out$bic
	priorwt = c(priorwt, out$param$pro)
	priormat[,,1:k+sum(1:k)-k] = out$param$variance$sigma[,,]
    }
    priormat = priormat[,,1:sum(1:k)]
    biclist = biclist[1:k]
    bicrank = rank(biclist)
    for (i in 1:k){
	isrange=1:i+sum(1:i)-i
	priorwt[isrange] = priorwt[isrange] * bicrank[i] 
    }
    print(bicrank)
    print(round(priorwt,2))
    save(N, seedno, train, test, nclust, priorwt, priormat, biclist,
         file=paste("runs/testcase",seedno,".dat",sep=""))
    write.table(as.data.frame(matrix(NA,0,ncol(resmat))), file="runs/ressave.txt", append=F, row.names=F, col.names=F)

    #load(file=paste("runs/testcase",seedno,".dat",sep=""))

    ## knn regression
    kr = 1:39
    set.seed(seedno)
    kres2 = rep(NA, length(kr))
    names(kres2) = kr
    for (kno in 1:length(kr))
        kres2[kno] = knn.reg(train[,-1], test=NULL, train[,1], k=kr[kno])$PRESS
    print(kres2)
    cat("\nKNN: at k =",kr[which.min(kres2)], min(kres2)/sum((mean(train[,1]) - train[,1])^2),'\n')

    yknn = knn.reg(train[,-1], test[,-1], train[,1], kr[which.min(kres2)])$pred
    knnerr = sum((yknn - test[,1])^2)/sum((mean(test[,1]) - test[,1])^2)
    resmat[seedno,1]=knnerr
    cat("knn error ", knnerr, "\n")

    yknn1 = knn.reg(train[,-1], test[,-1], train[,1], 1)$pred
    resmat[seedno,2]=sum((yknn1 - test[,1])^2)/sum((mean(test[,1]) - test[,1])^2)
    ## end knn

    ## start locfit
    sq.err = function(x,y=test[,1]){sum((x-y)^2)/sum((mean(y)-y)^2)}
    trylf <- function(par, X, ind, deg) {
        out <- tryCatch(
            {
                fit = locfit(V1 ~ lp(V2,V3,nn=par,deg=deg), data=X[!ind,])
                pred = predict(fit, X[ind,-1])
                val = sum((pred - X[ind,1])^2)
                return(val)
            },
            error=function(cond) {
                message(paste("locfit does not complete for par =", par))
                message(cond,". ",sep="")
                return(10^10)
            },
            warning=function(cond) {
                message(paste("warning caused for par =", par))
                message(cond)
                                        # Choose a return value in case of warning
                return(val)
            }
            )    
        return(out)
    }
    
    fitfun.tc <- function(par, X, deg, k){
	sumerr=0
        cat("par =",par,":")
	for (cvno in 1:k){
            incv = (cvid == cvno)
            out1 = trylf(par, X=X, ind=incv, deg=deg)
            sumerr=sumerr+out1
            if (sumerr > 1e9) break
	}
        cat(sumerr,"")
	return(sumerr)
    }
    
    k = 5
    dtrain = as.data.frame(train)
    dtest = as.data.frame(test)
    names(dtrain)=names(dtest)=c("V1","V2","V3")
    set.seed(seedno)
    cvid = sample(rep(1:k,nrow(train)/k))
    optpar=optim(.05,fitfun.tc,method="Brent",lower=0,upper=.5,control=list(reltol=.0001),X=dtrain,deg=1,k=k)
    cat("\nPar 1 optimum:", optpar$par,"\n")
    fit1 = locfit(V1 ~ lp(V2,V3,nn=optpar$par,deg=1), data=dtrain)
    pred1 = predict(fit1, dtest[,-1])
    resmat[seedno,3]=optpar$par
    resmat[seedno,4]=sq.err(pred1)
    
    cvid = sample(rep(1:k,nrow(train)/k))
    optpar=optim(.1,fitfun.tc,method="Brent",lower=0,upper=.5,control=list(reltol=.0002),X=dtrain,deg=2,k=k)
    cat("\nPar 2 optimum:", optpar$par,"\n")
    fit1 = locfit(V1 ~ lp(V2,V3,nn=optpar$par,deg=2), data=dtrain)
    pred1 = predict(fit1, dtest[,-1])
    resmat[seedno,5]=optpar$par
    resmat[seedno,6]=sq.err(pred1)

    cvid = sample(rep(1:k,nrow(train)/k))
    optpar=optim(.1,fitfun.tc,method="Brent",lower=0,upper=.5,control=list(reltol=.0004),X=dtrain,deg=3,k=k)
    cat("\nPar 3 optimum:", optpar$par,"\n")
    fit1 = locfit(V1 ~ lp(V2,V3,nn=optpar$par,deg=3), data=dtrain)
    pred1 = predict(fit1, dtest[,-1])
    resmat[seedno,7]=optpar$par
    resmat[seedno,8]=sq.err(pred1)
    ## end locfit

    
    for (qnum in 1:numruns){
        out <- ebcp(X=train, S=priormat, wl=priorwt, n=nclust, rho=d-2+2*qnum,
                    Burn=5000, B=1000, Thin=20, seed=paste("seed",100*seedno+qnum,sep=""))
                                        #train
                                        #test
                                        #out$index
                                        #out$phi
                                        #Mu
                                        #out$mu
                                        #Sigma
                                        #out$sigma
                                        #out$M


        set.seed(0)
        p = dim(out$mu)[2]

                                        # iterate over all samples, i=1, ..., I
        lik = matrix(NA, nrow(test), nclust)
        lik0 = matrix(NA, nrow(train), nclust)
        predmat = lik
        predmat0 = lik0
        pred = matrix(NA, nrow(test), nrow(out$index))
        pred0 = matrix(NA, nrow(train), nrow(out$index))
        err0 = rep(NA, nrow(out$index))
        for (i in 1:nrow(out$index)){
            ## 	if ((i+1) %% 50 == 0){
            ## 		cat(i,"")
            ## 		cat(sum((rowMeans(pred[,1:(i-1)]) - oracle)^2)/
            ## 			sum((mean(oracle) - oracle)^2),"")
            ## 		}
            phi = 1
            phi2 = 1
            for (j in 1:nclust){
		if (j < nclust){
                    phi = phi2 * out$phi[i, j]
                    phi2 = phi2 * (1 - out$phi[i, j])
		} else {
                    phi = phi2
		}
		meanvect = out$mu[i,,j]
		sigmat <- diag(d)
		sigmat[upper.tri(sigmat, diag=TRUE)] <- as.double(out$sigma[i,,j])
		sigmat <- sigmat + t(sigmat) - diag(diag(sigmat))
		if (d > 2){
                    Xinv = ginv(sigmat[-1,-1])
                    xdiff = t(test[,-1]) - meanvect[2:d]
                    xdiff0 = t(train[,-1]) - meanvect[2:d]
                    lik[,j] = dmvnorm(t(xdiff), sigma=sigmat[-1,-1])*phi
                    lik0[,j] = dmvnorm(t(xdiff0), sigma=sigmat[-1,-1])*phi
                    predmat[,j] = meanvect[1] + t(sigmat[1,2:d]) %*% Xinv %*% xdiff
                    predmat0[,j] = meanvect[1] + t(sigmat[1,2:d]) %*% Xinv %*% xdiff0
		} else {
                    lik[,j] = dnorm(test[,-1], mean=meanvect[2], sd=sqrt(sigmat[2,2]))*phi
                    lik0[,j] = dnorm(train[,-1], mean=meanvect[2], sd=sqrt(sigmat[2,2]))*phi
                    predmat[,j] = meanvect[1] + (sigmat[1,2]/sigmat[2,2]) * (test[,2]-meanvect[2])
                    predmat0[,j] = meanvect[1] + (sigmat[1,2]/sigmat[2,2]) * (train[,2]-meanvect[2])
		}
            }
            rs = rowSums(lik)
            rs0 = rowSums(lik0)
            pmat = lik/rs
            pmat0 = lik0/rs0
            pred[,i] = rowSums(pmat * predmat)
            pred0[,i] = rowSums(pmat0 * predmat0)
            err0[i] = sum((pred0[,i] - train[,1])^2) 
        }
        
        yhat = rowMeans(pred)
                                        #bcerr = sum((yhat - oracle)^2)/sum((mean(oracle) - oracle)^2)
        bcerr = sum((yhat - test[,1])^2)/sum((mean(test[,1]) - test[,1])^2)
        rank0 = length(err0) + 1 - rank(err0)
        yhat0 = (1/sum(rank0)) * (pred %*% matrix(rank0,ncol=1))
        bcerr2 = sum((yhat0 - test[,1])^2)/sum((mean(test[,1]) - test[,1])^2)
        
        resmat[seedno, 10+qnum] = bcerr
        resmat[seedno, 20+qnum] = bcerr2
        cat("bc error ", bcerr, "\n")
        cat("bc2 error ", bcerr2, "\n")
        ##resmat[seedno, 30+qnum] = bcerr2
        
        indtrack = matrix(0,nrow(out$index),nclust)
        for (j in 1:nclust)
            indtrack[,j] = as.double(rowSums(out$index == (j-1)))
        pdf(paste("runs/mem",seedno,"run",qnum,".pdf",sep=""))
        par(mfrow=c(1,1), mar=c(1,1,0.1,0.1)*4)
        plot(c(1,nrow(indtrack)), c(0,1.0*sqrt(max(indtrack))),xlab='sample',ylab='membership',type='n')
        abline(h=sqrt(N/15), lwd=10, col='orange') 
        for (j in 1:nclust){
            ksm = ksmooth(1:nrow(indtrack), indtrack[,j], bandwidth=10,x.points=1:nrow(indtrack))	
            lines(1:nrow(indtrack),sqrt(ksm$y),lwd=2,col=j)
        }
        itertest = setdiff(seq(0,nrow(out$index),by=50),0)
        for (j in seq(2,ceiling(sqrt(N/5)),by=2))
            for (k in itertest)
		text(k,j,sum(indtrack[k,]>j^2))
        points(1:nrow(out$index),sqrt(rank0)/2,pch=16,col='orange',cex=.6) 
        dev.off()
        
        save(resmat, file="runs/saveresmat.dat")
    }
   
    write.table(as.data.frame(matrix(resmat[seedno,],nrow=1)), file="runs/ressave.txt", append=T, row.names=F, col.names=F)
    print(resmat)
}
