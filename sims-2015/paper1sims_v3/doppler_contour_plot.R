## This is for making the Doppler plots for dissertation

## analyze results for Doppler testcases
##

## See file analyze_1103.R for previous work,
## as this file is just to make the contour plot for the paper1_v3.
##

####
# Start here for doppler_contour_plot.R
####
library(plotrix)
ellipse.ci <- function(dat, mat, p, col, lwd){
	g=svd(mat)
	d=atan(g$u[2,1]/g$u[2,2])*180/pi
	q=qnorm(1-(1-p)/2)
	draw.ellipse(dat[2],dat[1],
		q*sqrt(pi/2*g$d[2]),q*sqrt(pi/2*g$d[1]),
		angle=d, border=col, lwd=lwd)		
}

setwd("/Users/clanker/Documents/Archive13/research/final/doppler")
source("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/kmixfun_v34.R")
sodir <- "/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/code"
N <- 2048
x <- 1:N/N
y1 <- r1 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
seedno <- 1
set.seed(seedno)
y1 <- y1 + rnorm(N, 0, .1)

yind <- 1
cmax <- 30
nclust <- 40
train <- cbind(y1, x)

## ## reorder obs
## train <- train[order(train[,2]),]
## test <- test[order(test[,2]),]

myprior <- run.mclust(X=train, sampsize=N, seedno=seedno, cmax=cmax, printlevel=2)
opt.beta <- 1  #/find.alpha(myprior$prob)
cat("opt.beta is",opt.beta,"\n")

J=200;Thin=1;Burn=0
## Call the empirical Bayes clustering post-processor code
yout <- MPDPM(X=train, S=myprior$mat, wl=myprior$wt, n=nclust, 
			 Burn=Burn, J=J, Thin=Thin,
             a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
             iterprint=2000, printlevel=2,
             so.dir=sodir, Xtest=train,
             yind=yind, out.type=2)
			 
pdf("/Users/clanker/Dropbox/writeup/plots/doppler/contour_v3.pdf", width=6, height=2)
par(mfrow=c(1,3),las=1,omi=c(1.5,2,1,.25)/10,mai=c(.5,.1,.5,.1)/2,yaxt='n',xaxt='n',xpd=NA)
set.seed(seedno)
idsamp <- 1:N
##x3 = c(seq(1,0,,N2/4)^.333,rep(0,3*N2/4))
##x2 = c(seq(0,.85,,N2/4)^.667,rep(.85,N2/4),seq(.85,0,,N2/2))
##x1 = c(rep(0,N2/4),sqrt(seq(0,.85,,N2/4)),seq(.85,1,,N2/2))
for (i in c(1,20,200)){
	dat <- yout
	plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), 
		ylim=c(-.75,.75), pch=16, cex=1/3, col='grey75',xlab="",ylab="",
		main = paste("Iteration",i))
		#		main = if (i == 1) paste("After",i,"iteration") else paste("After",i,"iterations"))
	for (j in 1:nclust){
		mem = dat[1,j,i]
		if (mem < .02) next
		mem = mem * 10 + .2
		##nc2 = round((mem)^1*length(x1))
		##if (nc2 > length(x1)) nc2 <- length(x1)
		##col = rgb(x1[nc2],x2[nc2],x3[nc2])
		##		if (mem == 0)
		col = 'grey25'
		meanvect = dat[2:3,j,i]
		sigmat <- matrix(dat[4:7,j,i],2,2)
		ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=mem)
		if (i == 20)
			mtext("x",1,0.75,at=.5)
		if (i == 1)
			mtext("y",2,0.75,at=0)
	}
}
dev.off()

####
#   End work here for doppler_contour_plot.R
####
####









 dat <- bout3
 plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), pch=1, cex=.5,
      main="covariance divisor = 12")
 for (j in 1:nclust){
     mem = dat[1,j,i]
     if (mem < 40/N) next
     mem <- mem*N/N2
     nc2 = round(mem^1*length(x1))
     if (nc2 > length(x1)) nc2 <- length(x1)
     col = rgb(x1[nc2],x2[nc2],x3[nc2])
     ##		if (mem == 0)
     col = 'grey70'
     meanvect = dat[2:3,j,i]
     sigmat <- matrix(dat[4:7,j,i],2,2)
     ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
 }
 dat <- bout4
 plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), pch=1, cex=.5,
      main="covariance divisor = 24")
 for (j in 1:nclust){
     mem = dat[1,j,i]
     if (mem < 40/N) next
     mem <- mem*N/N2
     nc2 = round(mem^1*length(x1))
     if (nc2 > length(x1)) nc2 <- length(x1)
     col = rgb(x1[nc2],x2[nc2],x3[nc2])
     ##		if (mem == 0)
     col = 'grey70'
     meanvect = dat[2:3,j,i]
     sigmat <- matrix(dat[4:7,j,i],2,2)
     ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
 }
 dat <- boutinit2
 plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), pch=1, cex=.5)
 for (j in 1:nclust){
     mem = dat[1,j,i]
     if (mem < 40/N) next
     mem <- mem*N/N2
     nc2 = round(mem^1*length(x1))
     if (nc2 > length(x1)) nc2 <- length(x1)
     col = rgb(x1[nc2],x2[nc2],x3[nc2])
     ##		if (mem == 0)
     col = 'grey70'
     meanvect = dat[2:3,j,i]
     sigmat <- matrix(dat[4:7,j,i],2,2)
     ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
 }
 dat <- boutinit3
 plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), pch=1, cex=.5)
 for (j in 1:nclust){
     mem = dat[1,j,i]
     if (mem < 40/N) next
     mem <- mem*N/N2
     nc2 = round(mem^1*length(x1))
     if (nc2 > length(x1)) nc2 <- length(x1)
     col = rgb(x1[nc2],x2[nc2],x3[nc2])
     ##		if (mem == 0)
     col = 'grey70'
     meanvect = dat[2:3,j,i]
     sigmat <- matrix(dat[4:7,j,i],2,2)
     ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
 }
 dat <- boutinit4
 plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), pch=1, cex=.5)
 for (j in 1:nclust){
     mem = dat[1,j,i]
     if (mem < 40/N) next
     mem <- mem*N/N2
     nc2 = round(mem^1*length(x1))
     if (nc2 > length(x1)) nc2 <- length(x1)
     col = rgb(x1[nc2],x2[nc2],x3[nc2])
     ##		if (mem == 0)
     col = 'grey70'
     meanvect = dat[2:3,j,i]
     sigmat <- matrix(dat[4:7,j,i],2,2)
     ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
 }
 dev.off()






J=2;Thin=1;Burn=0
badout <- BMix(X=train, S=myprior$mat[,,1:3], wl=myprior$wt[1:3],
             n=nclust, Burn=0, J=2, Thin=1,
             a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
             iterprint=2000, printlevel=2,
             so.dir=sodir, Xtest=test,
             yind=yind, out.type=2)

J=100;Thin=1;Burn=0
mat0 <- myprior$mat
mat0[,,1] <- mat0[,,1] / 4
boutinit1 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=yout[-6,,dim(yout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
bout1 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=badout[-6,,dim(badout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)

J=100;Thin=10;Burn=0
mat0 <- myprior$mat
mat0[,,1] <- mat0[,,1] / 36
boutinit2 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=yout[-6,,dim(yout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
bout2 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=badout[-6,,dim(badout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
mat0 <- myprior$mat
mat0[,,1] <- mat0[,,1] / 144
boutinit3 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=yout[-6,,dim(yout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
bout3 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=badout[-6,,dim(badout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
mat0 <- myprior$mat
mat0[,,1] <- mat0[,,1] / 576
boutinit4 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=yout[-6,,dim(yout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)
bout4 <- BMixInit(X=train, S=mat0, wl=myprior$wt, initval=badout[-6,,dim(badout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
                     a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
                     iterprint=2000, printlevel=2,
                     so.dir=sodir, Xtest=test,
                     yind=yind, out.type=2)


## bout_1000 <- BMix(X=train, S=mat0, wl=myprior$wt, n=nclust, Burn=Burn, J=J, Thin=Thin,
##                      a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
##                      iterprint=2000, printlevel=2,
##                      so.dir=sodir, Xtest=test,
##                      yind=yind, out.type=2)
## bout_init <- BMixInit(X=train, S=myprior$mat, wl=myprior$wt, initval=yout[-6,,dim(yout)[3]], n=nclust, Burn=Burn, J=J, Thin=Thin,
##                      a=1, b=opt.beta, seed=paste("seed",seedno,sep=""),
##                      iterprint=2000, printlevel=2,
##                      so.dir=sodir, Xtest=test,
##                      yind=yind, out.type=2)

## bout <- BMix(X=train, S=myprior$mat[,,1:3], wl=myprior$wt[1:3],
##              n=nclust, Burn=Burn, J=J, Thin=Thin,
##              a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##              iterprint=2000, printlevel=2,
##              so.dir=sodir, Xtest=test,
##              yind=yind, out.type=2)

## J=24*4;Thin=1;
## kout <- KMixInit(X=train, S=myprior$mat[,,1:36], wl=myprior$wt[1:36], initval=yout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)

## J=24*4;Thin=1;
## kout <- KMixInit(X=train, S=myprior$mat[,,1:36], wl=myprior$wt[1:36], initval=yout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)

## J=24*4;Thin=1000;
## koutA <- KMixInitA(X=train, S=myprior$mat[,,1:300], wl=myprior$wt[1:300], initval=yout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)
## J=24*4;Thin=1000;
## koutA2 <- KMixInitA(X=train, S=myprior$mat[,,1:300], wl=myprior$wt[1:300], initval=bout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)

## J=24*4;Thin=1000;
## koutB <- KMixInitB(X=train, S=myprior$mat[,,1:300], wl=myprior$wt[1:300], initval=yout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)
## J=24*4;Thin=100;
## koutB2 <- KMixInitB(X=train, S=myprior$mat[,,1:300], wl=myprior$wt[1:300], initval=bout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)
## ## lest you think you do not need the mean kernels, see contour_mixB2.pdf

## myprior2 <- myprior$mat
## myprior2[,,2] <- myprior2[,,1]

## J=24*2;Thin=4;
## train2 <- rbind(train,train,train,train,train,train,train,train,train,train,
##                 train,train,train,train,train,train,train,train,train,train,
##                 train,train,train,train,train,train,train,train,train,train,
##                 train,train,train,train,train,train,train,train,train,train)
## kout2 <- KMixInit(X=jitter(train2,20), S=myprior2[,,1:2], wl=rep(1,2), initval=yout[-6,,dim(yout)[3]],
##                  n=nclust, Burn=Burn, J=J, Thin=Thin,
##                  a=1, b=opt.beta, seed=paste("patrick",seedno,sep=""),
##                  iterprint=2000, printlevel=2,
##                  so.dir=sodir, Xtest=test, yind=yind, out.type=2)

pdf("/Users/clanker/Dropbox/writeup/plots/doppler/contour1.pdf", width=8, height=5)
par(mfrow=c(3,3),las=1,mar=c(1,1,3,1)/2,yaxt='n',xaxt='n')
set.seed(seedno)
idsamp <- sample(1:nrow(train),2048/4)  # shows 25% of points
N=2048
N2 = 250
nclust=24
x3 = c(seq(1,0,,N2/4)^.333,rep(0,3*N2/4))
x2 = c(seq(0,.85,,N2/4)^.667,rep(.85,N2/4),seq(.85,0,,N2/2))
x1 = c(rep(0,N2/4),sqrt(seq(0,.85,,N2/4)),seq(.85,1,,N2/2))
iterlist <- c(1,10,100)
dat <- yout
for (i in iterlist){
	iterno <- (i-1)*Thin+Burn+1
	plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), 
		main=paste("iteration #", iterno,sep=""), pch=1, cex=.5)
	for (j in 1:nclust){
		mem = dat[1,j,i]
		if (mem < 40/N) next
		mem <- mem*N/N2
		nc2 = round(mem^1*length(x1))
		if (nc2 > length(x1)) nc2 <- length(x1)
		col = rgb(x1[nc2],x2[nc2],x3[nc2])
#		if (mem == 0)
			col = 'grey70'
		meanvect = dat[2:3,j,i]
		sigmat <- matrix(dat[4:7,j,i],2,2)
		ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
	}
}
dat <- bout1
for (i in iterlist){
	iterno <- (i-1)*Thin+Burn+1
	plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), 
		main=paste("iteration #", iterno,sep=""), pch=1, cex=.5)
	for (j in 1:nclust){
		mem = dat[1,j,i]
		if (mem < 40/N) next
		mem <- mem*N/N2
		nc2 = round(mem^1*length(x1))
		if (nc2 > length(x1)) nc2 <- length(x1)
		col = rgb(x1[nc2],x2[nc2],x3[nc2])
#		if (mem == 0)
			col = 'grey70'
		meanvect = dat[2:3,j,i]
		sigmat <- matrix(dat[4:7,j,i],2,2)
		ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
	}
}
dat <- boutinit1
for (i in iterlist){
	iterno <- (i-1)*Thin+Burn+1
	plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), 
		main=paste("iteration #", iterno,sep=""), pch=1, cex=.5)
	for (j in 1:nclust){
		mem = dat[1,j,i]
		if (mem < 40/N) next
		mem <- mem*N/N2
		nc2 = round(mem^1*length(x1))
		if (nc2 > length(x1)) nc2 <- length(x1)
		col = rgb(x1[nc2],x2[nc2],x3[nc2])
#		if (mem == 0)
			col = 'grey70'
		meanvect = dat[2:3,j,i]
		sigmat <- matrix(dat[4:7,j,i],2,2)
		ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+4*mem)
	}
}
dev.off()




### END PLOTS
###


pdf("contour1.pdf", width=8.5, height=11)
numplots=24
dat <- bout
N2 = 200
nclust=16
par(mfrow=c(6,4),las=1,mar=c(2,3,3,1)/4,xaxt='n')
x3 = c(seq(1,0,,N2/4)^.333,rep(0,3*N2/4))
x2 = c(seq(0,.85,,N2/4)^.667,rep(.85,N2/4),seq(.85,0,,N2/2))
x1 = c(rep(0,N2/4),sqrt(seq(0,.85,,N2/4)),seq(.85,1,,N2/2))
iterlist <- round(seq(1,dim(dat)[3],length=numplots))
for (i in iterlist){
	iterno <- (i-1)*Thin+Burn+1
	plot(train[idsamp,2], train[idsamp,1], xlim=c(0,1), ylim=c(-1,1), 
		main=paste("iter #", iterno), pch=16, cex=.4, col='black')
	for (j in 1:nclust){
		mem = dat[1,j,i]
		if (mem < 10/N) next
		mem <- mem*N/N2
#		nc = round(log(mem+1)/maxmem*N - 1)+1
		nc2 = round(mem^1*length(x1))
		if (nc2 > length(x1)) nc2 <- length(x1)
#		col = rgb(x1[nc],x2[nc],x3[nc])
		col = rgb(x1[nc2],x2[nc2],x3[nc2])
		if (mem == 0)
			col = 'grey70'
		meanvect = dat[2:3,j,i]
		sigmat <- matrix(dat[4:7,j,i],2,2)
		ellipse.ci(meanvect, sigmat, p=.9, col=col, lwd=.5+2*mem)
	}
	## for (j in 1:10){
	## 	mem = j/10
	## 	nc2 = round(mem^1*length(x1))	
	## 	if (mem == 0)
	## 		col = 'grey70'
	## 	else
	## 		col = rgb(x1[nc2],x2[nc2],x3[nc2])	
	## 	text(1.075, .75-.15*j, round(mem*N2), col=col, cex=1.1)		
	## }
}
dev.off()

###
### End making plots
###


Xdim=6
caseno=4
for (seedno in 1:5){
        X <- datagen.fun(Xdim=Xdim, caseno=caseno, seedno=seedno)
        train <- X$tr
        test <- X$te
        cat("For ",caseno,"/",seedno,": dimension of train is:",dim(train),", and test is:",dim(test),"\n")

        set.seed(2014)
        totaltime1 <- system.time({
        myprior <- run.mclust(train, sampsize=1000, seedno=seedno, cmax=12, printlevel=2)
        opt.beta <- 1/find.alpha(myprior$prob)
    })
        totaltime1 <- as.double(totaltime1[1])

        set.seed(2014)
        totaltime2 <- system.time({
        pred.kmix <- KMix(X=train, S=myprior$mat, wl=myprior$wt, n=32, Burn=250, J=200, Thin=5,
                          printlevel=2, iterprint=25000, a=1, b=opt.beta,
                          seed=paste("seed",seedno,sep=""), so.dir=sodir,
                          Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
    })
        totaltime2 <- as.double(totaltime2[1])
        err1 <- sq.err(pred.kmix,y=test[,1],printout=F)
        cat("     +=+",Xdim,"+",caseno,"+  KMix finished for seedno",seedno,": error ",round(err1,5),
            ":: in",totaltime2,"sec...\n")

        set.seed(2014)

        totaltime3 <- system.time({
        pred.bmix <- BMix(X=train, S=myprior$mat[,,1:3]/10, wl=myprior$wt[1:3], n=48, Burn=1000, J=400, Thin=10,
                           printlevel=2, iterprint=25000, a=1, b=opt.beta,
                           seed=paste("seed",seedno,sep=""), so.dir=sodir,
                           Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
    })
        totaltime3 <- as.double(totaltime3[1])
        err2 <- sq.err(pred.bmix,y=test[,1],printout=F)
        cat("     +=+",Xdim,"+",caseno,"+  BMix finished for seedno",seedno,"::::::: error ",round(err2,5),
            " (",round(err1/err2,3),") :: in",totaltime3,"sec...\n")

        totaltime3 <- system.time({
        pred.bmix <- BMix(X=train, S=myprior$mat[,,1:3]/100, wl=myprior$wt[1:3], n=48, Burn=1000, J=400, Thin=10,
                           printlevel=2, iterprint=25000, a=1, b=opt.beta,
                           seed=paste("seed",seedno,sep=""), so.dir=sodir,
                           Xtest=cbind(NA, test[,-1]), yind=1, out.type=4)
    })
        totaltime3 <- as.double(totaltime3[1])
        err2 <- sq.err(pred.bmix,y=test[,1],printout=F)
        cat("     +=+",Xdim,"+",caseno,"+  BMix finished for seedno",seedno,"::::::: error ",round(err2,5),
            " (",round(err1/err2,3),") :: in",totaltime3,"sec...\n")
    }
