g<-rgamma(10000,2,2);x1<-sapply(1/g, function(i) rmvnorm(1,sigma=i*diag(2)));x1<-t(x1);plot(x1)
sum(rowSums(x1^2) > 20)
x<-rmvt(10000, diag(2), df=4);plot(x)
sum(rowSums(x^2) > 20)
x2<-rmvt(1000000, diag(2), df=4)
sum(rowSums(x2^2) > 10)
## about 81700/1M obs > 10, 8.2%
sum(rowSums(x2^2) > 20)
## about 27800/1M obs > 20, 2.8%
sum(rowSums(x2^2) > 30)
## about 13800/1M obs > 30, 1.4%
sum(rowSums(x2^2) > 40)
## about 8000/1M obs > 40, 0.8%

x<-rmvnorm(10000, sigma=diag(2));plot(x)
sum(rowSums(x^2) > 20)
x2<-rmvnorm(1000000, sigma=diag(2))
sum(rowSums(x2^2) > 10)
## about 6600/1M obs > 10, 0.7% 
sum(rowSums(x2^2) > 20)
## about 40/1M obs > 20, 0.004%
sum(rowSums(x2^2) > 30)
## no observations > 30

## 8 dimensions
x<-rmvt(10000, diag(8), df=4);plot(x[,1:2])
sum(rowSums(x^2) > 80)
x2<-rmvt(1000000, diag(8), df=4)
sum(rowSums(x2^2) > 80)
## about 20800/1M obs > 80, 2.08%
cols=sample(1:8,2);sum(rowSums(x2[,cols]^2) > 20)
## same 2.8% as before
g<-rgamma(10000,2,2);x1<-sapply(1/g, function(i) rmvnorm(1,sigma=i*diag(8)));x1<-t(x1);plot(x1[,1:2])
sum(rowSums(x1^2) > 80)
## this is working, so I'll use rmvt to get summaries

x2<-rmvt(1000000, diag(8), df=4)
sum(rowSums(x2^2) > 20)
## about 196000/1M obs > 20, 19.6%
sum(rowSums(x2^2) > 40)
## about 68600/1M obs > 40, 6.9%
sum(rowSums(x2^2) > 60)
## about 34600/1M obs > 60, 3.6%
sum(rowSums(x2^2) > 80)
## about 20700/1M obs > 80, 2.1%
sum(rowSums(x2^2) > 100)
## about 13800/1M obs > 100, 1.4%
sum(rowSums(x2^2) > 120)
## about 9900/1M obs > 120, 1.0%

x2<-rmvnorm(1000000, sigma=diag(8))
sum(rowSums(x2^2) > 20)
## about 10400/1M obs > 20, 1.0%
sum(rowSums(x2^2) > 40)
## about 4/1M obs > 40


g<-rgamma(100000,2,1);x1<-sapply(1/g, function(i) rmvnorm(1,sigma=i*diag(16)));x1<-t(x1);plot(x1[,1:2])
sum((s1<-rowSums(x1^2)) > 100)
sum(s1 > 200)
sum(s1 > 500)
par(mfrow=c(3,1), mar=c(2,3,2,1)*1.5, xpd=T)
h1=hist(s1,breaks=seq(0,10000,by=2.5),xlim=c(0,100),ylim=c(0,.07),prob=T,col='red',
 main='Euclidean distance to R-16 points drawn from scale-reweighted IGamma(2,1) MVN (standard MVN)\n1.2% of points greater than 100')

#plot(seq(2.5,4997.5,by=5),h1$density,xlim=c(0,200),ylim=c(0,.1))

x2<-rmvt(1000000, diag(16), df=7)
sum((s2<-rowSums(x2^2)) > 100)
sum(s2 > 200)
sum(s2 > 500)
h2=hist(s2,breaks=seq(0,100000,by=2.5),xlim=c(0,100),ylim=c(0,.07),prob=T,
 main='Euclidean distance to R-16 points drawn from m.v. t-7, equivalent to scale-reweighted IGamma(3.5,3.5) MVN\n1.0% of points greater than 100')


x3<-rmvnorm(1000000, sigma=diag(16))
s3<-rowSums(x3^2)
hist(s3,breaks=seq(0,1000,by=2.5),xlim=c(0,100),ylim=c(0,.07),prob=T,col='blue',
 main='Euclidean distance to R-16 points drawn from standard MVN\n0.002% of points greater than 50')

x4<-rmvnorm(1000000, sigma=diag(8))
s4<-rowSums(x4^2)
h4=hist(s4,breaks=seq(0,1000,by=5),xlim=c(0,200),ylim=c(0,.06),prob=T,col='blue',plot=F)
round(head(h4$dens,10),3)

round(head(h1$dens,10),3)

hist(s3,breaks=seq(0,200,by=1),xlim=c(0,50),ylim=c(0,.07),prob=T,col='blue',
 main='Euclidean distance to R-16 points drawn from standard MVN\n0.4% of points greater than 35')

x5<-rmvt(1000000, diag(16), df=50)
sum((s5<-rowSums(x5^2)) > 35)
h5=hist(s5,breaks=seq(0,1000,by=1),xlim=c(0,50),ylim=c(0,.07),prob=T,
 main='Euclidean distance to R-16 points drawn from m.v. t-50\n1.8% of points greater than 35 (0.64% for univariate)')
round(head(h5$dens,10),3)

x5<-rmvt(1000000, diag(16), df=140)
sum((s5<-rowSums(x5^2)) > 35)
h5=hist(s5,breaks=seq(0,1000,by=1),xlim=c(0,50),ylim=c(0,.07),prob=T,
 main='Euclidean distance to R-16 points drawn from m.v. t-140\n0.8% of points greater than 35 (0.50% for univariate)')
round(head(h5$dens,10),3)

## planning the next simulations
x3<-rmvnorm(1000000, sigma=diag(16))
s3<-rowSums(x3^2)
sapply(6:12*5, function(i) sum(s3 > i)/length(s3))

x2<-rmvt(1000000, diag(16), df=8)
s2<-rowSums(x2^2)
sapply(6:12*5, function(i) sum(s2 > i)/length(s2))

## checking to see if it is the same before creating the test cases:
g<-rgamma(1000000,4,4);x1<-sapply(1/g, function(i) rmvnorm(1,sigma=i*diag(16)));x1<-t(x1)
s1<-rowSums(x1^2)
sapply(6:12*5, function(i) sum(s1 > i)/length(s1))
## tail checking:
sapply(1:10*50, function(i) sum(s2 > i)/length(s2))
sapply(1:10*50, function(i) sum(s1 > i)/length(s1))
# > sapply(1:10*50, function(i) sum(s2 > i)/length(s2))
 # [1] 0.053411 0.006331 0.001553 0.000582 0.000265 0.000134 0.000075 0.000050 0.000034 0.000023
# > sapply(1:10*50, function(i) sum(s1 > i)/length(s1))
 # [1] 0.053382 0.006658 0.001679 0.000603 0.000280 0.000148 0.000079 0.000045 0.000030 0.000016

X = matrix(0, 0, 16)
delta <- 1/rgamma(100000,4,4)
delvals <- tabulate(ceiling(delta*20))
		for (i in 1:length(delvals)){
			if (length(delvals[i]) == 0){
                next
            } else {
                nsim = max(delvals[i], 10000)
                vpi = c(.5,.5)
                vmu = matrix(0,2,16)
                vsig = array(0,dim=c(16,16,2))
                vsig[,,1] = diag(16)
                vsig[,,2] = diag(16)
                b1 <- simdataset(nsim,vpi,vmu,((i-.5)/20)*vsig)
                drawrows <- sample(1:nsim, delvals[i])
                X <- rbind(X, b1$X[drawrows,])
            }
        }
sX<-rowSums(X^2)
sapply(1:10*50, function(i) sum(s2 > i)/length(s2))
sapply(1:10*50, function(i) sum(s1 > i)/length(s1))
sapply(1:10*50, function(i) sum(sX > i)/length(sX))


## why I chose df=8:
> sapply(6:12*5, function(i) sum(s3 > i)/length(s3))
[1] 0.018198 0.004067 0.000793 0.000148 0.000022 0.000005 0.000000
> x2<-rmvt(1000000, diag(16), df=8)
> s2<-rowSums(x2^2)
> sapply(6:12*5, function(i) sum(s2 > i)/length(s2))
[1] 0.185009 0.131431 0.095374 0.070641 0.053177 0.040819 0.031777
## 1. MVN .98 quantile is mvt-8 .80 quantile
## 2. MVN .999 quantile is mvt-8 .90 quantile
## 3. MVN > .9999 quantile is mvt-8 .95 quantile

