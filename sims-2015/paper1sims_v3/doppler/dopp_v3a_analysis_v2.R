setwd("/Users/clanker/Documents/Archive13/research/final/paper1sims_v3/doppler")
a <- read.csv("dopp_v3a_mpdpm.csv", header=F)
b <- read.csv("dopp_v3a_dpmg.csv", header=F)
a2 <- read.csv("dopp_v3b_mpdpm10.csv", header=F)
a3 <- read.csv("dopp_v3b_mpdpm01.csv", header=F)

# N <- 2048
# x <- (1:N)/N
# set.seed(seedno)
# x <- sample(x)  # to have randomized order to x
# r1 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
# set.seed(seedno)
# y1 <- r1 + rnorm(length(r1),0,.1)
# train <- cbind(y1, x)
x <- (1:5000)/5000
r2 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
test <- cbind(r2, x)

## plot for paper 1
pdf('dopp_v3a_plot1_v2.pdf', width=6, height=4.5)
plot(test[,2], test[,1], type='l', lwd=8, col='grey80',
    xlab='x', ylab='Predicted Value', las=1, ylim=c(-.55,.55))
for (i in 1:nrow(a))
    lines(test[,2], a[i, -(1:2)], lty=1, lwd=.75, col='black')
for (i in 1:nrow(a))
    lines(test[,2], b[i, -(1:2)], lty=2, lwd=1, col='grey25')
legend('bottomright', c('Doppler Function','Mixture Prior Bayes','Standard Bayes'),
    col=c('grey80','black','grey25'), lty=c(1,1,2), lwd=c(8,.75,1), cex=.65)
dev.off()

x <- (1:5000)/5000
r2 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
e1 <- e2 <- e3 <- e4 <- rep(NA, nrow(a))
for (i in 1:nrow(a)){
    e1[i] <- sum((r2 - a[i,-(1:2)])^2)/length(r2)
    e2[i] <- sum((r2 - b[i,-(1:2)])^2)/length(r2)
    e3[i] <- sum((r2 - a2[i,-(1:2)])^2)/length(r2)
    e4[i] <- sum((r2 - a3[i,-(1:2)])^2)/length(r2)
    cat(i, e1[i], e2[i], e3[i], e4[i], '\n')
}

mean(e1)
# .003648
mean(e2)
# .04738
mean(e3)
# .00776
mean(e4)
# .04039

apply(sqrt(cbind(e1, e2, e3, e4)), 2, mean)
        e1         e2         e3         e4 
0.06015937 0.21733548 0.08749441 0.20085184 
apply(sqrt(cbind(e1, e2, e3, e4)), 2, sd)
         e1          e2          e3          e4 
0.005444242 0.012096014 0.010216480 0.006923864 


d1 <- read.csv("dopp_v3c_mpdpm.csv", header=F)
d2 <- read.csv("dopp_v3c_dpmg.csv", header=F)
x <- (1:5000)/5000
r2 <- sqrt(x) * sqrt(1-x) * sin(2.1*pi/(x+.05))
e5 <- e6 <- rep(NA, 16)
for (i in 1:16){
    e5[i] <- sum((r2 - d1[i,-(1:2)])^2)/length(r2)
    e6[i] <- sum((r2 - d2[i,-(1:2)])^2)/length(r2)
    cat(i, e5[i], e6[i], '\n')
}

mean(e5)
sd(e5)
# .002086
# .000517
mean(e6)
sd(e6)
# .03546
# .00879


# go to "/Users/clanker/Documents/Archive13/research/final/doppler"
# to get out3s data
# N = 1000
# covlist <- c('820', '171',' 78',' 36',' 21',' 10','  6','  3','  1','NM') 
# x3 = c(seq(1,0,,N/4)^.333,rep(0,3*N/4))
# x2 = c(seq(0,.85,,N/4)^.667,rep(.85,N/4),seq(.85,0,,N/2))
# x1 = c(rep(0,N/4),sqrt(seq(0,.85,,N/4)),seq(.85,1,,N/2))
pdf("dopp_v3a_plot2_v2.pdf",width=6,height=4.5)
par(las=1) #, mar=c(4,4,.5,.5))
plot(test[,2],r2,type='l',xlab='x',lwd=8, col='grey80',ylab='Predicted Value', 
    ylim=c(-.5,.5), xlim=c(0,1.025))
lines(test[,2],colMeans(a[,-(1:2)]),lwd=1.5)
#   main='Prediction with varied covariance matrix input',col='grey60')
##lines(test[,2],test[,1],col='green',lwd=4)
lines(test[,2],colMeans(a2[,-(1:2)]),lwd=3,lty=1)
lines(test[,2],colMeans(a3[,-(1:2)]),lwd=2,lty=2)
lines(test[,2],colMeans(b[,-(1:2)]),lwd=1.25,lty=3, col='grey25')
#lines(test[,2],rowMeans(out3s[[10]]),lwd=4)
legend('bottomright', c("Doppler Function", "Mixture Prior Bayes, c = 30",
    "Mixture Prior Bayes, c = 10", "Mixture Prior Bayes, c = 1", "Standard Bayes"),
    lty=c(1,1,1,2,3),lwd=c(10,1.5,3,2,1.25),cex=.65,
    col=c('grey80','black','black','black','grey25'))
dev.off()


## plot for paper 1
pdf('dopp_v3a_comb_v2.pdf', width=10, height=5)
par(las=1, omi=c(1,1,1,1)/4, mfrow=c(1,2))
par(mai=c(.75,1,.25,.05))
plot(test[,2], test[,1], type='l', lwd=8, col='grey80',
    xlab='x', ylab='Predicted Value', las=1, ylim=c(-.55,.55))
for (i in 1:nrow(a))
    lines(test[,2], a[i, -(1:2)], lty=1, lwd=.75, col='black')
for (i in 1:nrow(a))
    lines(test[,2], b[i, -(1:2)], lty=2, lwd=1, col='grey25')
legend('bottomright', c('Doppler Function','Mixture Prior Bayes','Standard Bayes'),
    col=c('grey80','black','grey25'), lty=c(1,1,2), lwd=c(8,.75,1), cex=.65)

par(mai=c(.75,.05,.25,.25))
plot(test[,2],r2,type='l',xlab='x',lwd=8, col='grey80',ylab='Predicted Value', 
    ylim=c(-.5,.5), xlim=c(0,1.075), yaxt='n')
lines(test[,2],colMeans(a[,-(1:2)]),lwd=1.5)
#   main='Prediction with varied covariance matrix input',col='grey60')
##lines(test[,2],test[,1],col='green',lwd=4)
lines(test[,2],colMeans(a2[,-(1:2)]),lwd=3,lty=1)
lines(test[,2],colMeans(a3[,-(1:2)]),lwd=2,lty=2)
lines(test[,2],colMeans(b[,-(1:2)]),lwd=1.25,lty=3, col='grey25')
#lines(test[,2],rowMeans(out3s[[10]]),lwd=4)
legend('bottomright', c("Doppler Function", "Mixture Prior Bayes, c = 30",
    "Mixture Prior Bayes, c = 10", "Mixture Prior Bayes, c = 1", "Standard Bayes"),
    lty=c(1,1,1,2,3),lwd=c(10,1.5,3,2,1.25),cex=.65,
    col=c('grey80','black','black','black','grey25'))
dev.off()

