## Here are the functions to call within R to run K-Mix (kernel mixture GMMs)
##   or the Bayesian implementation with diffuse prior "bmix"
library(mclust)
library(MixSim)
library(MASS)
library(mvtnorm)
## sq.err <- function(x,y=test[,1],printout=TRUE){
## phi2p.fun <- function(phi){
## indivpred.fun <- function(par, mat, d, xind, yind){
## iterpred.fun <- function(par2, mat, d, xind, yind){
## getpred.fun <- function(parmat, mat, d=NULL, n=n, yind=NULL){
## get.sse <- function(par, p0){
## find.alpha <- function(prob){
## trymclust <- function(Xmat,kclust){
## run.mclust <- function(X, sampsize=NULL, seedno=NULL, cmax=NULL, printlevel=2){
## KMix <- function(X, S, wl, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
##                  iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
## BMix <- function(X, S, wl, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
##                  iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind=1, out.type=4){
## datagen.fun <- function(Xdim, caseno, seedno){
## KMix.mod and BMix.mod are not more efficient, restarts are unnecessary for the Gibbs sampler.

sq.err <- function(x,y=test[,1],printout=TRUE){
    if (printout) {
        cat("Error is: ",sum((x-y)^2)/sum((mean(y)-y)^2),"\n")
    } else {
        return(sum((x-y)^2)/sum((mean(y)-y)^2))
    }
}
phi2p.fun <- function(phi){
    ## converts phi variables to mixture proportions p
    phi <- cbind(phi,1)
    k <- ncol(phi)
    phi2 <- 1 - phi
    for (j in 2:k){
        phi2[,j] <- phi2[,j-1] * phi2[,j]
        phi[,j] <- phi2[,j-1] * phi[,j]
    }	
    return(phi)
}
indivlik.fun <- function(par, mat, d, xind, yind){
    ## likelihood calculation
    return(par[1] * mvtnorm::dmvnorm(mat, mean=par[1+xind], 
                            sigma=as.matrix(matrix(par[-(1:(d+1))],d,d)[-yind,-yind])))
}
indivpred.fun <- function(par, mat, d, xind, yind){
    ## predicted value calculation
    sig <- matrix(par[-(1:(d+1))],d,d)
    return(sig[yind,-yind] %*% solve(sig[-yind,-yind]) %*% (t(mat) - par[1+xind]) + par[1+yind])
}
iterpred.fun <- function(par2, mat, d, xind, yind){
    ## get prediction per iteration
    lik <- apply(par2, 2, indivlik.fun, mat=as.matrix(mat), d=d, xind, yind)
    lik[,1] <- lik[,1] + 1e-300
    pred <- apply(par2, 2, indivpred.fun, mat=mat, d=d, xind, yind)
    rowSums( pred * lik * (1 / rowSums(lik)) )
}
getpred.fun <- function(parmat, mat, d=NULL, n=n, yind=NULL){
    ## get overall prediction: the mean of all iteration predicted values
    if (is.null(d)) {d <- ncol(mat)}
    if (is.null(yind)) {yind <- d}
    xind <- setdiff(1:d,yind)
    apply(parmat[,1:n,], 3, iterpred.fun, mat=mat[,xind], d=d, xind=xind, yind=yind)
}
get.sse <- function(par, p0){
    p0 <- p0[order(p0, decreasing=TRUE)]
    if (length(p0) < 100) {
        p0 <- c(p0, rep(0,100-length(p0)))
    } else p0 <- p0[1:100]
    sum((p0 - par^(0:99)/(par+1)^(1:100))^2)
}
find.alpha <- function(probmat, ranklist, G=3){
    ranklist <- setdiff(ranklist, 1)
    alphaval <- rep(NA, G)
    for (i in 1:G){
        k <- ranklist[i]
        alphaval[i] <- optimize(get.sse, c(0,5), p0=probmat[k,1:k])$min
        if (alphaval[i] > 4)
            alphaval[i] <- optimize(get.sse, c(0,50), p0=probmat[k,1:k])$min
    }
    ## return(weighted.mean(alphaval,w=G:1))
    return(mean(alphaval))
}
trymclust <- function(Xmat,kclust,d){
    tryCatch({
        if (d==1)
            out <- Mclust(Xmat, G=kclust)
        else
            out <- Mclust(Xmat, G=kclust, modelNames=c("VVV", "EEV", "VEV", "VVI", "EVI", "VEI"))
        return(out)
    }, error=function(cond) {
        message(cond,"\n")
        return(0)
    })
}
run.mclust <- function(X, sampsize=NULL, seedno=NULL, cmax=NULL, printlevel=2){
    ## output 'prob' = mixture proportions for best BIC, used to find optimal a/b ratio
    d <- ncol(X)
    if (is.null(cmax)) cmax <- 3*d
    if (!is.null(seedno)) set.seed(seedno)
    if (is.null(sampsize)) sampsize <- nrow(X)
    if (sampsize > nrow(X)) sampsize <- nrow(X)
    idx <- sample(1:nrow(X), sampsize)
    idx <- idx[order(idx)]
    Xsub <- X[idx,]
    priorwt <- NULL
    priormat <- array(NA, dim=c(d,d,sum(1:cmax)))
    biclist <- rep(NA,cmax)
    biclimit <- bestbic <- -Inf
    bicstop <- FALSE
    prokeep <- matrix(NA, cmax, cmax)
    k <- 0
    if (printlevel > 1) cat(cmax,":: ",sep="")
    while (k < cmax & !bicstop){
        k <- k + 1
        out <- trymclust(Xmat=Xsub, kclust=k, d=d)
        if (is.list(out)){
            if (k==1) biclimit <- as.double(out$bic)
            if (out$bic < biclimit & k >= 12) bicstop <- TRUE
            biclist[k] <- out$bic
            prokeep[k,1:k] <- out$param$pro
            if (out$bic >= bestbic){
                bestbic <- out$bic
            }
            if (printlevel > 1) cat(k,out$modelName,round(out$bic - biclimit,1),"/ ")
            priorwt <- c(priorwt, out$param$pro)
            priormat[,,1:k+sum(1:k)-k] <- out$param$variance$sigma[,,]
        } else {
            bicstop <- TRUE
            k <- k - 1
        }
    }
    if (printlevel > 1) cat("\n")
    priormat <- priormat[,,1:sum(1:k)]
    biclist <- biclist[1:k]
    bicrank <- rank(biclist)
    for (i in 1:k){
	isrange <- 1:i+sum(1:i)-i
	priorwt[isrange] <- priorwt[isrange] * bicrank[i] 
    }

    ranklist <- (1:length(biclist))[order(biclist,decreasing=T)]
    rankn <- min(length(ranklist),8)
    if (printlevel > 0){
        cat("For seedno", seedno, "mclust finished (", length(biclist),
            ")  Best bic groups are: ", ranklist[1:rankn], "\n")
    }
    return(list(mat = priormat, wt = priorwt, bic = biclist, prob=prokeep, rl=ranklist))
}
MPDPM <- function(X, S, wl, n=NULL, Burn=500, J=250, Thin=2, rho=NULL, a=1, b=1, seed="patrick",
                  iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
    ## Runs the K-Mix algorithm (in C code)
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+2) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of kmix.so file
    ## so.file = the kmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "mpdpm2.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    Smat <- matrix(NA, k*(k+1)/2+1, L)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,] <- S[i,j,]
    Smat[k*(k+1)/2+1,] <- wl

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("mpdpm",
              as.integer(c(N,k,n,rho,L,Burn,Thin,J,iterprint,printlevel)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use (this will eventually be done in C itself)
    ## ind is fine; split par (parameter values) into phi, mu, sigma
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
DPMG <- function(X, S, wl, n=NULL, Burn=500, J=250, Thin=2, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
    ## FINAL FOR S RUNS.
    ## Runs the K-Mix algorithm (in C code)
    ## X = N-by-d data matrix
    ## S = d-by-d prior covariance matrix
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+2) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of kmix.so file
    ## so.file = the kmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "dpmg2.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- 1

    ## format covariance matrix and weight input for C program
    Smat <- matrix(NA, k*(k+1)/2+1, L)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,1] <- S[i,j]
    Smat[k*(k+1)/2+1,L] <- 1
    kappa <- 1
    
    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("dpmg",
              as.integer(c(N,k,n,rho,L,Burn,Thin,J,iterprint,printlevel)),
              as.double(c(a,b,kappa)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(colMeans(X)),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use (this will eventually be done in C itself)
    ## ind is fine; split par (parameter values) into phi, mu, sigma
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
KMixInit <- function(X, S, wl, initval, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
    ## Runs the K-Mix algorithm (in C code)
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+2) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of kmix.so file
    ## so.file = the kmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "kmixinit.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    Smat <- matrix(NA, k*(k+1)/2+1, L)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,] <- S[i,j,]
    Smat[k*(k+1)/2+1,] <- wl

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("KMixInit",
              as.integer(c(N,k,n,rho,L,Burn,Thin,J,iterprint)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(stack(as.data.frame(initval))$values),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed),
              as.integer(printlevel)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use (this will eventually be done in C itself)
    ## ind is fine; split par (parameter values) into phi, mu, sigma
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
KMixInitA <- function(X, S, wl, initval, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
    ## InitA has initialization but does not use mean kernels, mean kernel centered at mean(x).
    ## Runs the K-Mix algorithm (in C code)
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+2) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of kmix.so file
    ## so.file = the kmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "kmixinit1.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    Smat <- matrix(NA, k*(k+1)/2+1, L)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,] <- S[i,j,]
    Smat[k*(k+1)/2+1,] <- wl

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("KMixInitA",
              as.integer(c(N,k,n,rho,L,Burn,Thin,J,iterprint)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(stack(as.data.frame(initval))$values),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed),
              as.integer(printlevel)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use (this will eventually be done in C itself)
    ## ind is fine; split par (parameter values) into phi, mu, sigma
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
KMixInitB <- function(X, S, wl, initval, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind, out.type=4){
    ## InitB has initialization but does not use mean kernels, and uses a mean far away.
    ## Runs the K-Mix algorithm (in C code)
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+2) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of kmix.so file
    ## so.file = the kmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "kmixinit2.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    Smat <- matrix(NA, k*(k+1)/2+1, L)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,] <- S[i,j,]
    Smat[k*(k+1)/2+1,] <- wl

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("KMixInitB",
              as.integer(c(N,k,n,rho,L,Burn,Thin,J,iterprint)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(stack(as.data.frame(initval))$values),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed),
              as.integer(printlevel)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use (this will eventually be done in C itself)
    ## ind is fine; split par (parameter values) into phi, mu, sigma
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
BMix <- function(X, S, wl, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind=1, out.type=4){
    ## Runs the K-Mix algorithm but recoded with only a single mean and covariance kernel
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+1) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of bmix.so file
    ## so.file = the bmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "bmix.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    ## DON'T NEED TO ALTER prior covariance matrices, bmix.c code only uses FIRST MATRIX (l=0)
    Smat <- matrix(NA, k*(k+1)/2+1, 1)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,1] <- S[i,j,1]
    Smat[k*(k+1)/2+1,1] <- wl[1]

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("BMix",
              as.integer(c(N,k,n,rho,1,Burn,Thin,J,iterprint)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(colMeans(X)),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed),
              as.integer(printlevel)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use
    ## ind is fine; split par (parameter values) into phi, mu, sigma; keep M for checking purposes only
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
BMixInit <- function(X, S, wl, initval, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1, seed="patrick",
                 iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL, Xtest, yind=1, out.type=4){
    ## Runs the K-Mix algorithm but recoded with only a single mean and covariance kernel
    ## X = N-by-d data matrix
    ## S = d-by-d-by-L prior covariance matrices
    ## wl = weights on prior covariance matrices
    ## par = parameter matrix values (columns are component values, rows are p, mu[1:k], sigma[1:kk])
    ## Burn = burn-in iterations
    ## J = samples
    ## Thin = thinning iterations per sample
    ## rho = Wishart prior d.f. parameter (default=d+1) 
    ## a,b = beta prior parameters 
    ## seed = starting seed phrase
    ## iterprint = print progress statements if printlevel > 0
    ## printlevel = {0 NONE, 1, 2 DETAILED} for level of printout information 
    ## so.dir = character string for path of bmix.so file
    ## so.file = the bmix.so file
    ## Xtest = data matrix for the test set
    ## yind = index of response (to be predicted)
    ## out.type = output level:
    ##   1-K-Mix output parameters as list
    ##   2-K-Mix output parameters as array
    ##   3-prediction matrix for Y
    ##   4-prediction vector for Y (rowMeans of prediction matrix)
    
    ## error checking
    if (!(out.type %in% 1:4)) stop("Error: out.type must be in 1:4")
    if (is.null(n)) n <- ncol(X)*2
    if (is.null(rho)) rho <- ncol(X)+2
    if (is.null(so.dir)) so.dir <- paste(getwd(),"/code",sep="")
    if (so.dir == "pwd") so.dir <- getwd()
    if (substr(so.dir,nchar(so.dir),nchar(so.dir)) != "/")
        so.dir <-paste(so.dir, "/", sep="")
    if (is.null(so.file)) so.file <- "bmixinit.so"
    if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, ncol=1)
    
    ##-set up parameters for C program
    N <- nrow(X)
    k <- ncol(X)
    L <- dim(S)[3]

    ## format covariance matrix and weight input for C program
    ## DON'T NEED TO ALTER prior covariance matrices, bmix.c code only uses FIRST MATRIX (l=0)
    Smat <- matrix(NA, k*(k+1)/2+1, 1)
    for (i in 1:k)
	for (j in 1:i)
            Smat[sum(1:i)-i+j,1] <- S[i,j,1]
    Smat[k*(k+1)/2+1,1] <- wl[1]

    ## load C program
    dyn.load(paste(so.dir, so.file, sep=""))

    ## call C program
    out <- .C("BMixInit",
              as.integer(c(N,k,n,rho,1,Burn,Thin,J,iterprint)),
              as.double(c(a,b)),
              as.double(stack(as.data.frame(t(X)))$values),
              as.double(stack(as.data.frame(Smat))$values),
              as.double(colMeans(X)),
              as.double(stack(as.data.frame(initval))$values),
              ind = integer(N*J),
              phi = double((n-1)*J),
              mu = double(n*k*J),
              sigma = double(n*k*(k+1)/2*J),
              as.character(seed),
              as.integer(printlevel)
              )

    ## unload C program
    dyn.unload(paste(so.dir, so.file, sep=""))

    ## reformat C output for easier use
    ## ind is fine; split par (parameter values) into phi, mu, sigma; keep M for checking purposes only
    phimat <- matrix(out$phi,J,n-1,byrow=T)
    muvect <- matrix(out$mu,J,n*k,byrow=T)
    sigmawidth <- k*(k+1)/2 
    sigmavect <- matrix(out$sigma,J,n*sigmawidth,byrow=T)
    mumat <- array(NA, dim=c(J,k,n))
    sigmamat <- array(NA, dim=c(J,sigmawidth,n))
    for (i in 1:n){
        mumat[,,i] <- muvect[,1:k+(i-1)*k]
        sigmamat[,,i] <- sigmavect[,1:sigmawidth+(i-1)*sigmawidth]
    }

    ## return C output to R program
    if (out.type == 1){
        indmat <- matrix(out$ind,J,N,byrow=T)
        return(list(index=indmat, phi=phimat, mu=mumat, sigma=sigmamat))
    }
    if (out.type > 1){
        J <- dim(mumat)[1]
        d <- dim(mumat)[2]
        n <- dim(mumat)[3]

        parmat <- array(NA, dim=c(1+d+d^2,n,J))
        pmat <- phi2p.fun(phimat)
        parmat[1,,] <- t(pmat)
        parmat[1+1:d,,] <- sapply(1:J, function(i){mumat[i,,]})
        sm <- diag(d)
        sm[upper.tri(sm, diag=TRUE)] <- 1:(d*(d+1)/2)
        sm[sm == 0] <- t(sm)[sm == 0]
        parmat[-(1:(d+1)),,] <- sapply(1:J, function(i){sapply(1:n, function(k){(sigmamat[i,,k])})[as.double(sm),]})
    }
    if (out.type == 2) return(parmat)
    if (out.type > 2){
        pred <- matrix(NA, nrow(Xtest), J)
        if (printlevel > 1) cat("Making predictions ")

        SN <- ceiling(nrow(Xtest) / 5000)
        for (segno in 1:SN){ 
            seg <- seq(ceiling((segno-1)*nrow(Xtest)/SN+1e-9), segno*nrow(Xtest)/SN, by=1)
            pred[seg,] <- getpred.fun(parmat, mat=Xtest[seg,], d=d, n=n, yind=yind)
            if (printlevel > 1) cat("* ")
        }
        if (printlevel > 1) cat("\n")
    }
    if (out.type == 3) return(pred)
    if (out.type == 4) return(rowMeans(pred))
}
KMix.mod <- function(X, S, wl, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1,
                     seed="patrick", iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL,
                     Xtest, yind=1, out.type=4, ntry=NULL, cvfolds=4, seedno=2014){
    set.seed(seedno)
    if (is.null(ntry)) ntry <- ncol(X)
    startseed <- seed

    res <- rep(NA, ntry)
    for (tryno in 1:ntry){
        out <- KMix(X=X, S=S, wl=wl, n=n, Burn=250, J=50, Thin=5, rho=rho, a=a, b=b,
                        seed=paste(startseed,tryno,sep=""), iterprint=10000, printlevel=0,
                        so.dir=so.dir, so.file=so.file, Xtest=X, yind=yind, out.type=4)
        res[tryno] <- sum((out - X[,yind])^2)
    }
    if (ntry > 1) tryvar <- sd(res)/mean(res) else tryvar <- NA
    out <- KMix(X=X, S=S, wl=wl, n=n, Burn=Burn, J=J, Thin=Thin, rho=rho, a=a, b=b,
                    seed=paste(startseed,which.min(res),sep=""),
                    iterprint=iterprint, printlevel=printlevel,
                    so.dir=so.dir, so.file=so.file, Xtest=Xtest, yind=yind, out.type=out.type)
    return(list(out=out, var=tryvar, ind=which.min(res)))
}
BMix.mod <- function(X, S, wl, n=NULL, Burn=1000, J=100, Thin=10, rho=NULL, a=1, b=1,
                     seed="patrick", iterprint=1000, printlevel=1, so.dir=NULL, so.file=NULL,
                     Xtest, yind=1, out.type=4, ntry=NULL, cvfolds=4, seedno=2014){
    set.seed(seedno)
    if (is.null(ntry)) ntry <- ncol(X)
    startseed <- seed

    res <- rep(NA, ntry)
    for (tryno in 1:ntry){
        out <- BMix(X=X, S=S, wl=wl, n=n, Burn=250, J=50, Thin=5, rho=rho, a=a, b=b,
                        seed=paste(startseed,tryno,sep=""), iterprint=10000, printlevel=0,
                        so.dir=so.dir, so.file=so.file, Xtest=X, yind=yind, out.type=4)
        res[tryno] <- sum((out - X[,yind])^2)
    }
    if (ntry > 1) tryvar <- sd(res)/mean(res) else tryvar <- NA
    out <- BMix(X=X, S=S, wl=wl, n=n, Burn=Burn, J=J, Thin=Thin, rho=rho, a=a, b=b,
                    seed=paste(startseed,which.min(res),sep=""),
                    iterprint=iterprint, printlevel=printlevel,
                    so.dir=so.dir, so.file=so.file, Xtest=Xtest, yind=yind, out.type=out.type)
    return(list(out=out, var=tryvar, ind=which.min(res)))
}
datagen.fun <- function(Xdim, caseno, seedno){
    ## generate test cases for Xdim
    ## 1-6 (r), 7-12 (u), 13-18 (s)
    ## seedno 1-25
    
    G <- 8
    unif <- spur <- FALSE
    if (caseno %in% 7:12) unif <- TRUE
    if (caseno %in% 13:18) spur <- TRUE
    omega <- 0.02
    if (floor((caseno-1)/3) %% 2 == 1) omega <- 0.05
    klist <- c(200,500,1250)
    k <- klist[(caseno-1) %% 3 + 1]
    
    noisevar <- 0
    p <- Xdim + 1
    if (spur){
        noisevar <- round(Xdim / 3)
        p <- p - noisevar
    }

    ## sample size from Banks (2003). k=4 is his small set, to
    ##   show how well the method performs under sparse conditions
    ## k=10 is the medium-sized case, for a plentiful data comparison
    ## (it's Bayesian, so should focus on smallish data conditions)
    ## And test points always 10000 in Banks (2003) no matter the dimension.
    Ntr <- ceiling(k * (6/5)^Xdim)   ## changed from 2^Xdim * k
    Nte <- 5000 * (Xdim / 6)  #+ unif*2500  ## reduced from 10000 for testing speed

    set.seed(seedno)
    a <- MixSim(BarOmega = omega, K=G, p=p)

    ## phi determines mixing proportions based on stick-breaking method with
    ##    alpha=2G and beta=G^2
    set.seed(seedno)
    phi <- rbeta(G,2*G,G^2)
    for (i in 2:G)
        phi[i] <- (1-sum(phi[1:(i-1)]))*phi[i]
    phi[G] <- 1-sum(phi[1:(G-1)])
    phi <- phi[sample(1:G)]

    set.seed(seedno)
    b <- simdataset(Ntr+Nte,phi,a$Mu,a$S,n.noise=noisevar)

    set.seed(seedno)
    xid <- sample(1:nrow(b$X))
    X <- b$X[xid,]
    mem <- b$id[xid]

    train <- X[1:Ntr,]
    test <- X[-(1:Ntr),]
    
    if (unif){
        train <- cbind(NA, matrix(runif(Ntr*Xdim,0,1), nrow=Ntr, ncol=Xdim))
        test <- cbind(NA, matrix(runif(Nte*Xdim,0,1), nrow=Nte, ncol=Xdim))
        ptrue <- ytrue <- matrix(0, nrow(train), G)
        for (g in 1:G)
            ptrue[,g] <- mvtnorm::dmvnorm(train[,2:p], mean=a$Mu[g,-1], sigma=a$S[-1,-1,g])
        ptrue <- ptrue/rowSums(ptrue)
        for (g in 1:G){
            Xinv <- solve(a$S[-1,-1,g])
            xdiff <- t(train[,2:p]) - a$Mu[g,-1]
            ytrue[,g] <- a$Mu[g,1] + t(a$S[1,-1,g]) %*% Xinv %*% xdiff
        }
        ## sigma=0.1 is middle value of error variance range given in Banks (2003) 
        train[,1] <- rowSums(ytrue * ptrue) + rnorm(nrow(train),0,0.1)
    }

    ## for test set, both MVN and Uniform have Y = conditional mean
    ptrue <- ytrue <- matrix(0, nrow(test), G)
    for (g in 1:G)
	ptrue[,g] <- mvtnorm::dmvnorm(test[,2:p], mean=a$Mu[g,-1], sigma=a$S[-1,-1,g])
    ptrue <- ptrue/rowSums(ptrue)
    for (g in 1:G){
	Xinv <- solve(a$S[-1,-1,g])
	xdiff <- t(test[,2:p]) - a$Mu[g,-1]
	ytrue[,g] <- a$Mu[g,1] + t(a$S[1,-1,g]) %*% Xinv %*% xdiff
    }
    test[,1] = rowSums(ytrue * ptrue)
    
    colarrange = 1:ncol(train)
    if (spur) colarrange = c(1,sample(2:ncol(train)))

    return(list(tr=train[,colarrange], te=test[,colarrange], 
    		mem.tr=mem[1:Ntr], mem.te=mem[-(1:Ntr)]))
}
