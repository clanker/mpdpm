setwd("~/Documents/Archive13/research/final/paper1sims_v3")

##  Results are saved in 'v3results.Rdata'
####
##  p=8 simulations
####

a <- read.csv("results_v34.csv", header=F)
## results from 10 scenarios in dim=8, all 25 seeds

a1 <- read.csv("results_v34B.csv", header=F)
## B results are reruns for "uniform"--now t-dsn; complete replacement:
for (i in 1:nrow(a1)){
    isx <- (a$V1 == a1$V1[i] & a$V2 == a1$V2[i] & a$V3 == a1$V3[i])
    if (sum(isx) > 1) stop('In B: Too many matches.')
    a[isx,] <- a1[i,]
}

a1 <- read.csv("results_v38C.csv", header=F)
## C results are reruns for "BMix"--unimodal MVN prior (complete results for all 10 & 25)
for (i in 1:nrow(a1)){
    isx <- (a$V1 == a1$V1[i] & a$V2 == a1$V2[i] & a$V3 == a1$V3[i])
    if (sum(isx) > 1) stop('In C: Too many matches.')
    a$V6[isx] <- a1$V4[i]
    a$V12[isx] <- a1$V5[i]
}

## below: V5 is KMix (Mixture prior), V6 is BMix (Unimodal prior),
##        V7 is kNN,
if (TRUE){
    cat('************************\n Ratio of KMix to kNN\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V7[isx]))
    }
    cat('************************\n Ratio of KMix to BMix\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V6[isx]))
    }
    cat('************************\n Ratio of BMix to kNN\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V6[isx] / a$V7[isx]))
    }
    cat('************************\n KMix results\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx]))
    }
}

## show extreme values for KMix:
for (j in c(3)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V5/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}
## show extreme values for BMix:
for (j in c(3,4,9,10)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V6/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}

## Values for GMM errors, placed in column V4. (Formerly optbeta, now always 1.)
a2 <- read.csv("ressave150611/resfinal8.csv", header=F)
## first 16 seeds, 5 scenarios (larger data only)
isx <- (a2$V2 != 4)
## remove scenario 4 as that is simulation B & C.
a1 <- a2[isx,]
a2 <- read.csv("ressave150611/resfinal8B.csv", header=F)
## only scenario 4, seeds 1:8
a1 <- rbind(a1, a2)
a2 <- read.csv("ressave150611/resfinal8C.csv", header=F)
## seeds 9:25 for scenario 4, seeds 17:25 for all other large data scenarios
a1 <- rbind(a1, a2)

## add the GMM results to the above 'a'
a$V4 <- NA   # GMM error
a$V23 <- NA  # GMM time
a$V24 <- NA  # optimal k
a$V25 <- NA  # max k tried
for (i in 1:nrow(a1)){
    isx <- (a$V1 == a1$V1[i] & a$V2 == a1$V2[i] & a$V3 == a1$V3[i])
    if (sum(isx) > 1) stop('In GMM: Too many matches.')
    a[isx,c(4,23:25)] <- a1[i,4:7]
}

## show results
if (TRUE){
    cat('************************\n Ratio of GMM to kNN\n************************\n')  
    for (i in 1:5*2){
        isx <- (a$V2 == i)
        print(summary(a$V4[isx] / a$V7[isx]))
    }
    cat('************************\n Ratio of KMix to GMM\n************************\n')  
    for (i in 1:5*2){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V4[isx]))
    }
}

## show extreme values for GMM:
for (j in c(4)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V4/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}

p8 <- a

####
##  p=16 simulations
####

a <- read.csv("results_v35.csv", header=F)
## results from 1,2,5,6 scenarios in dim=16, all 25 seeds

a1 <- read.csv("results_v36.csv", header=F)
## results from 3,4,7-10 scenarios in dim=16, all 25 seeds (but 3,4 incorrect)
isx <- (a1$V2 > 4)
a1 <- a1[isx,]
a <- rbind(a, a1)

a1 <- read.csv("results_v35B.csv", header=F)
## results from 3,4 scenarios in dim=16, new t-dsn simulations
a <- rbind(a, a1)

a1 <- read.csv("results_v39C.csv", header=F)
## results from all scenarios in dim=16, corrected BMix (Unimodal prior)

for (i in 1:nrow(a1)){
    isx <- (a$V1 == a1$V1[i] & a$V2 == a1$V2[i] & a$V3 == a1$V3[i])
    if (sum(isx) > 1) stop('In d=16 BMix: Too many matches.')
    a$V6[isx] <- a1$V4[i]
    a$V12[isx] <- a1$V5[i]
}

## below: V5 is KMix (Mixture prior), V6 is BMix (Unimodal prior),
##        V7 is kNN,
if (TRUE){
    cat('************************\n Ratio of KMix to kNN\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V7[isx]))
    }
    cat('************************\n Ratio of KMix to BMix\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V6[isx]))
    }
    cat('************************\n Ratio of BMix to kNN\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V6[isx] / a$V7[isx]))
    }
    cat('************************\n KMix results\n************************\n')  
    for (i in 1:10){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx]))
    }
}

## show extreme values for KMix:
for (j in integer(0)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V5/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}
## show extreme values for BMix:
for (j in c(2,3,5,6,9,10)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V6/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}

## Values for GMM errors, placed in column V4. (Formerly optbeta, now always 1.)
a2 <- read.csv("ressave150611/resfinal16.csv", header=F)
## first 8 seeds, 5 scenarios (larger data only), but ...
## ... remove scenario 4 as that is simulation B & C.
isx <- (a2$V2 != 4)
a1 <- a2[isx,]
a2 <- read.csv("ressave150611/resfinal16B.csv", header=F)
## only scenario 4, seeds 1:7
a1 <- rbind(a1, a2)
a2 <- read.csv("ressave150611/resfinal16C.csv", header=F)
## seeds 8:25 for scenario 4, seeds 9:25 for all other large data scenarios (10:25 for 2)
a1 <- rbind(a1, a2)

## add the GMM results to the above 'a'
a$V4 <- NA   # GMM error
a$V23 <- NA  # GMM time
a$V24 <- NA  # optimal k
a$V25 <- NA  # max k tried
for (i in 1:nrow(a1)){
    isx <- (a$V1 == a1$V1[i] & a$V2 == a1$V2[i] & a$V3 == a1$V3[i])
    if (sum(isx) > 1) stop('In GMM d=16: Too many matches.')
    a[isx,c(4,23:25)] <- a1[i,4:7]
}

## show results
if (TRUE){
    cat('************************\n Ratio of GMM to kNN\n************************\n')  
    for (i in 1:5*2){
        isx <- (a$V2 == i)
        print(summary(a$V4[isx] / a$V7[isx]))
    }
    cat('************************\n Ratio of KMix to GMM\n************************\n')  
    for (i in 1:5*2){
        isx <- (a$V2 == i)
        print(summary(a$V5[isx] / a$V4[isx]))
    }
}

## show extreme values for GMM:
for (j in c(10)){
    cat('   Column', j, '::\n')
    isx <- which(a$V2 == j)
    asubset <- a[isx, ]
    avalues <- asubset$V4/asubset$V7 
    aq <- as.double(c(.1, .9) %*% range(avalues))
    print(asubset[avalues > aq, 1:16])
}

p16 <- a
#save(p8, p16, file="v3results.Rdata")

####
##  Continue analyses.
####
load("v3results.Rdata")

d8s <- cbind(seed=rep(1:25,each=5), scenario=rep(1:5,25),sqrt(mse8[seq(1,250,2),]))
d8l <- cbind(seed=rep(1:25,each=5), scenario=rep(1:5,25),sqrt(mse8[seq(2,250,2),]))
d16s <- cbind(seed=rep(1:25,each=5), scenario=rep(1:5,25),sqrt(mse16[seq(1,250,2),]))
d16l <- cbind(seed=rep(1:25,each=5), scenario=rep(1:5,25),sqrt(mse16[seq(2,250,2),]))
save(d8s, d8l, d16s, d16l, file="rmse_ebgmm_v3.Rdata")

## Add LOESS results
l1r <- read.csv("loess/loess1a_res8.csv", header=F)
l1e <- read.csv("loess/loess1a_d8.csv", header=F)
all(l1e$V6 == p8$V9)
summary(l1e$V6 - p8$V9)
# MSE is V5/5000

# confirm that the second run gave the same results
l1e2 <- read.csv("loess/loess1a2_d8.csv", header=F)
l1resid <- read.csv("loess/loess1a2_err8.csv", header=F)
# must remove lines of these files
l1e2 <- l1e2[-1,]
l1e2 <- l1e2[-(122:213),]
l1resid <- l1resid[-1,]
l1resid <- l1resid[-(122:213),]
summary(l1e - l1e2)
rm(l1e2)

l2r <- read.csv("loess/loess1b_res16.csv", header=F)
l2e <- read.csv("loess/loess1b_d16.csv", header=F)

ord <- order(p16[,2])
p16b <- p16[ord,]
ord <- order(p16b[,3])
p16b <- p16b[ord,]

summary(l2e$V6 - p16b$V9)

## set up mse8 and mse16
mse8 <- mse16 <- as.data.frame(matrix(NA, nrow=250, ncol=0))
mse8$M <- p8$V5 * p8$V9 / 5000
mse8$B <- p8$V6 * p8$V9 / 5000
mse8$G <- p8$V4 * p8$V9 / 5000
mse8$K <- p8$V7 * p8$V9 / 5000
mse8$L <- l1e$V5 / 5000
mse16$M <- p16b$V5 * p16b$V9 / 5000
mse16$B <- p16b$V6 * p16b$V9 / 5000
mse16$G <- p16b$V4 * p16b$V9 / 5000
mse16$K <- p16b$V7 * p16b$V9 / 5000
mse16$L <- l2e$V5 / 5000

r8 <- r16 <- as.data.frame(matrix(NA, nrow=250, ncol=0))
r8$B <- mse8$B / mse8$M
r8$G <- mse8$G / mse8$M
r8$K <- mse8$K / mse8$M
r8$L <- mse8$L / mse8$M
r16$B <- mse16$B / mse16$M
r16$G <- mse16$G / mse16$M
r16$K <- mse16$K / mse16$M
r16$L <- mse16$L / mse16$M

####
# VERSION 1 of V3 plots
####

plotdir <- "/Users/clanker/Dropbox/writeup/plots/"

resmat <- matrix(NA, 100, 2)
resmat[,1] <- p8$V24[p8$V2 %in% c(2,4,6,8)]
resmat[,2] <- p16b$V24[p16b$V2 %in% c(2,4,6,8)]

pdf(paste(plotdir,"statsv3_gmm1.pdf",sep=''),width=9, height=3)
par(mar=c(3.5,6,1,1), las=1, xpd=F, yaxt='n')
boxplot(resmat[,2:1],las=1,main='', horizontal=T, #col=c(2,3,7), 
  pars = list(boxwex = 0.6, staplewex = 0.6, outwex = 0.5),
  cex=1, lwd=1.5, lty=1, xlim=c(.5,2.5) )
mtext("number of mixture components",1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=2:1)
# par(xpd=T)
# lines(c(5.5,10),c(3.5,3.5),lwd=3)
# par(xpd=F)
dev.off()

kmat <- read.csv('results_knnv3.csv', header=F)
resmat <- matrix(NA, 125, 2)

resmat[,1] <- kmat$V5[kmat$V1 == 8 & kmat$V2 %% 2 == 1]
resmat[,2] <- kmat$V5[kmat$V1 == 16 & kmat$V2 %% 2 == 1]
# for table in paper:
colMeans(resmat[seq(1,125,5),])

resmat[,1] <- kmat$V5[kmat$V1 == 8 & kmat$V2 %% 2 == 0]
resmat[,2] <- kmat$V5[kmat$V1 == 16 & kmat$V2 %% 2 == 0]
# for table in paper:
colMeans(resmat[seq(1,125,5),])


pdf(paste(plotdir,"statsv3_knn1.pdf",sep=''),width=9, height=3)
par(mar=c(3.5,6,1,1), las=1, xpd=F, yaxt='n')
boxplot(resmat[,2:1],las=1,main='', horizontal=T, #col=c(2,3,7), 
  pars = list(boxwex = 0.6, staplewex = 0.6, outwex = 0.5),
  cex=1, lwd=1.5, lty=1, xlim=c(.5,2.5) )
mtext("optimal number of neighbors",1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=2:1)
dev.off()


####
# Start testing:
####
sep1 <- rep(c(.1,-.1),10)

pdf(paste(plotdir,"statsv3_res_151115.pdf",sep=''),width=10, height=5)
par(las=1, omi=c(0.05,0.8,0.05,0.4)*1.25, mai=c(.25,.02,.25,.02)*2)
par(mfrow=c(1,5))

resmat <- matrix(NA, 25, 20)
for (i in 1:10){
    resmat[,i] <- p8$V5[seq(i,250,10)]
    resmat[,10+i] <- p16b$V5[seq(i,250,10)]
}

boxplot(sqrt(resmat[,20:1]), at=c(0:9+.5,11:20)+sep1, las=1, main='', 
    horizontal=T, col=c('grey80','white'), xaxt="s", yaxt="n",
    pars = list(boxwex = 0.5, staplewex = 0.75, outwex = 0.5),
    cex=1.5, lwd=1.5, lty=1, xlim=c(.75,19.75), ylim=c(0.037,1.03))
par(xpd=T)
mtext("RMSE",1,2.2, cex=.75)
mtext("Mixture Prior Bayes",3,.5,cex=.875)
par(xpd=NA)
ann1 <- paste("Scenario", 1:5)
for (i in 1:5){
    text(-.275, 11-2*i, ann1[i], cex=1.25)
    text(-.275, 21.5-2*i, ann1[i], cex=1.25)
}
par(xpd=F)
abline(v=1, lty=3)
abline(h=10.25,lwd=5)
abline(h=c(seq(2,8,2),seq(12.5,18.5,2)))

resmat <- matrix(NA, 25, 20)
for (i in 1:5){
    resmat[,2*i] <- r8[seq(2*i,250,10),2]
    resmat[,10+2*i] <- r16[seq(2*i,250,10),2]
}

sep1 <- rep(0,5)
boxplot(sqrt(resmat[,20:1]), at=c(0:9+.5,11:20)+sep1, las=1, main='', 
    horizontal=T, col='grey80', xaxt="s", yaxt="n",
    pars = list(boxwex = 0.5, staplewex = 0.75, outwex = 0.5),
    cex=1.5, lwd=1.5, lty=1, xlim=c(.75,19.75), ylim=c(.72,1.99))
    mtext("Relative RMSE",1,2.2, cex=.75)
    mtext("Gaussian Mixture Models",3,.5,cex=.875)
abline(h=10.25,lwd=5)
abline(h=c(seq(2,8,2),seq(12.5,18.5,2)))
abline(v=1, lty=3)

plotname <- c("bayes", "knn", "loclin")
labelinfo <- c("Standard Bayes", "k-Nearest Neighbors", "Local Linear Regression")
cols <- c(1,3,4)
for (k in 1:3){
    resmat <- matrix(NA, 25, 20)
    for (i in 1:10){
        resmat[,i] <- r8[seq(i,250,10),cols[k]]
        resmat[,10+i] <- r16[seq(i,250,10),cols[k]]
    }

    boxplot(sqrt(resmat[,20:1]), at=c(0:9+.5,11:20)+sep1, las=1, main='', 
        horizontal=T, col=c('grey80','white'), xaxt="s", yaxt="n",
        pars = list(boxwex = 0.5, staplewex = 0.75, outwex = 0.5),
        cex=1.5, lwd=1.5, lty=1, xlim=c(.75,19.75), ylim=c(.72,1.99))
    par(xpd=T)
    mtext("Relative RMSE",1,2.2, cex=.75)
    mtext(labelinfo[k],3,.5,cex=.875)
    par(xpd=F)
    abline(h=10.25,lwd=5)
    abline(v=1, lty=3)
    abline(h=c(seq(2,8,2),seq(12.5,18.5,2)))
}

par(xpd=NA)
text(2.2,15.5, "8 predictors",srt=-90, cex=1.5)
text(2.2,5, "16 predictors",srt=-90, cex=1.5)
par(xpd=F)
dev.off()

####
# :End testing.
####


####
# VERSION 2 of V3 plots
####

plotdir <- "/Users/clanker/Dropbox/writeup/plots/"

resmat <- matrix(NA, 100, 2)
resmat[,1] <- p8$V24[p8$V2 %in% c(2,4,6,8)]
resmat[,2] <- p16b$V24[p16b$V2 %in% c(2,4,6,8)]

pdf(paste(plotdir,"statsv3_gmmVer2.pdf",sep=''),width=6, height=1.5)
par(mar=c(3.5,6,1,1), las=1, xpd=F, yaxt='n')
boxplot(resmat[,2:1],las=1,main='', horizontal=T, #col=c(2,3,7), 
  pars = list(boxwex = 0.6, staplewex = 0.6, outwex = 0.5),
  cex=1, lwd=1.5, lty=1, xlim=c(.5,2.75) )
mtext("number of mixture components",1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=2:1)
# par(xpd=T)
# lines(c(5.5,10),c(3.5,3.5),lwd=3)
# par(xpd=F)
dev.off()

kmat <- read.csv('results_knnv3.csv', header=F)
resmat <- matrix(NA, 125, 2)
resmat[,1] <- kmat$V5[kmat$V1 == 8 & kmat$V2 %% 2 == 0]
resmat[,2] <- kmat$V5[kmat$V1 == 16 & kmat$V2 %% 2 == 0]

pdf(paste(plotdir,"statsv3_knnVer2.pdf",sep=''),width=6, height=1.5)
par(mar=c(3.5,6,1,1), las=1, xpd=F, yaxt='n')
boxplot(resmat[,2:1],las=1,main='', horizontal=T, #col=c(2,3,7), 
  pars = list(boxwex = 0.6, staplewex = 0.6, outwex = 0.5),
  cex=1, lwd=1.5, lty=1, xlim=c(.5,2.5) )
mtext("optimal number of neighbors",1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=2:1)
dev.off()


resmat <- matrix(NA, 25, 20)
for (i in 1:10){
    resmat[,i] <- p8$V5[seq(i,250,10)]
    resmat[,10+i] <- p16b$V5[seq(i,250,10)]
}

sep1 <- rep(c(.1,-.1),10)
pdf(paste(plotdir,"statsv3_mseVer2.pdf",sep=''),width=6, height=3.75)
par(mar=c(3.5,6,1,6), las=1, xpd=F, yaxt='n')
boxplot(resmat[,20:1], at=c(0:9+.5,11:20)+sep1, las=1, main='', horizontal=T, col=c('grey80','white'), 
  pars = list(boxwex = 0.5, staplewex = 0.8, outwex = 0.25),
  cex=1, lwd=1.5, lty=1, xlim=c(.75,19.75), ylim=c(.0378,.99)*max(resmat))
mtext("mean squared error",1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=c(15.5,5))
abline(h=10.25,lwd=5)
abline(h=c(seq(2,8,2),seq(12.5,18.5,2)))
ann1 <- paste("Scenario", 1:5)
par(xpd=T)
for (i in 1:5){
    text(1.175*max(resmat), 11-2*i, ann1[i])
    text(1.175*max(resmat), 21.5-2*i, ann1[i])
}
par(xpd=F)
dev.off()

plotname <- c("bayes", "knn", "loclin")
labelinfo <- c("diffuse prior Bayes", "k-nearest neighbors", "local linear regression")
cols <- c(1,3,4)
for (k in 1:3){
    resmat <- matrix(NA, 25, 20)
    for (i in 1:10){
        resmat[,i] <- r8[seq(i,250,10),cols[k]]
        resmat[,10+i] <- r16[seq(i,250,10),cols[k]]
    }

    sep1 <- rep(c(.1,-.1),10)
    pdf(paste(plotdir,"msev3_",plotname[k],"Ver2.pdf",sep=''),width=6, height=3.75)
    par(mar=c(3.5,6,1,6), las=1, xpd=F, yaxt='n')
    boxplot(resmat[,20:1], at=c(0:9+.5,11:20)+sep1, las=1, main='', horizontal=T, col=c('grey80','white'), 
      pars = list(boxwex = 0.6, staplewex = 0.8, outwex = 0.5),
      cex=1, lwd=1.5, lty=1, xlim=c(.75,19.75), ylim=.037*2.5*c(1,-1)+c(.5,3))
    mtext(paste("relative mean squared error for",labelinfo[k]),1,2)
    mtext(c("8 predictors","16 predictors"),2,.5,at=c(15.5,5))
    abline(h=10.25,lwd=5)
    abline(h=c(seq(2,8,2),seq(12.5,18.5,2)))
    ann1 <- paste("Scenario", 1:5)
    abline(v=1, lty=3)
    par(xpd=T)
    for (i in 1:5){
        text(3.325, 11-2*i, ann1[i])
        text(3.325, 21.5-2*i, ann1[i])
    }
    par(xpd=F)
    dev.off()
}

resmat <- matrix(NA, 25, 10)
for (i in 1:5){
    resmat[,i] <- r8[seq(2*i,250,10),2]
    resmat[,5+i] <- r16[seq(2*i,250,10),2]
}

sep1 <- rep(0,5)
pdf(paste(plotdir,"msev3_gmmVer2.pdf",sep=''),width=6, height=3)
par(mar=c(3.5,6,1,6), las=1, xpd=F, yaxt='n')
boxplot(resmat[,10:1], at=c(0:4+.5,6:10)+sep1, las=1, main='', horizontal=T, col='grey80', 
  pars = list(boxwex = 0.6, staplewex = 0.8, outwex = 0.5),
  cex=1, lwd=1.5, lty=1, xlim=c(.375,10.125), ylim=.037*2.5*c(1,-1)+c(.5,3))
mtext(paste("relative mean squared error for Gaussian mixture models"),1,2)
mtext(c("8 predictors","16 predictors"),2,.5,at=c(8,2.5))
abline(h=5.25,lwd=5)
ann1 <- paste("Scenario", 1:5)
abline(v=1, lty=3)
par(xpd=T)
for (i in 1:5){
    text(3.325, 5.5-i, ann1[i])
    text(3.325, 11-i, ann1[i])
}
par(xpd=F)
dev.off()





####
##  END ANALYSIS
####


a<-read.csv("dim18/kbgm_v2c1.csv",header=F)
a<-rbind(a,read.csv("dim18/kbgm_v2c1b.csv",header=F))
a<-rbind(a,read.csv("dim18/kbgm_v2c2.csv",header=F))
a<-rbind(a,read.csv("dim18/kbgm_v2c3.csv",header=F))
a<-rbind(a,read.csv("dim18/kbgm_v2c4.csv",header=F))
a <- a[-c(108,110,111),]

d<-read.csv("gmfinal18.csv",header=F)
b1<-sapply(1:18,function(i) a[which(a[,2]==i),5])
b2<-sapply(1:18,function(i) a[which(a[,2]==i),6])
gm<-b1<-b2<-matrix(NA,25,18)
for (i in 1:nrow(d)) gm[d[i,3],d[i,2]]<-d[i,4]
for (i in 1:nrow(a)) {b1[a[i,3],a[i,2]]<-a[i,5]; b2[a[i,3],a[i,2]]<-a[i,6]}
d3<-read.csv("other/resknn.csv",header=F)
d4<-read.csv("other/resrf.csv",header=F)
d3 <- d3[d3$V1==18,]
d4 <- d4[d4$V1==18,]
b3<-b4<-matrix(NA,25,18)
for (i in 1:nrow(d3)) b3[d3[i,3],d3[i,2]]<-d3[i,5]
for (i in 1:nrow(d4)) b4[d4[i,3],d4[i,2]]<-d4[i,6]

pdf("results18.pdf",width=10, height=6)
par(mfrow=c(2,2), mar=c(3,3,5,1), las=1)
cols <- 5
##gm[1:4,5]<-c(.05292, .05780, .0431, .0528)
res1 <- as.matrix(log(gm[,cols])-log(b1[,cols]))
## colnames(res1) <- "M2"
## boxplot(res1,las=1,main='improvement in log(error rates)\nvs. 
##    EM Gaussian mixture',ylim=c(min(min(res1,na.rm=T),0),max(res1,na.rm=T)))

cols <- 5
res0 <- as.matrix(log(gm[,cols])-log(b1[,cols]))
r1 <- range(res0,na.rm=T)
r1[1] <- min(r1[1],0)
res1 <- matrix(-99, nrow(res0), 9)
res1[,2] <- res0[,1] 
colnames(res1) <- c("","M2","","","","","","","")
boxplot(res1,las=1,main='improvement in log(error rates)\nvs. EM Gaussian mixture', ylim=r1)
abline(h=0, col='red', lwd=2);abline(h=.693, col='red', lty=3)
abline(v=c(3.5,6.5),lwd=.5)

points(1:9, colMeans(res1,na.rm=T) + (-2)*apply(res1,2,sd,na.rm=T)/sqrt(nrow(res1)), pch="-", cex=3, col='red')
points(1:9, colMeans(res1,na.rm=T) + 2*apply(res1,2,sd,na.rm=T)/sqrt(nrow(res1)), pch="-", cex=3, col='red')
## points(2, mean(res1) + (-2)*sd(res1)/sqrt(sum(!is.na(res1))), pch="-", cex=3, col='red')
## points(2, mean(res1) + 2*sd(res1)/sqrt(sum(!is.na(res1))), pch="-", cex=3, col='red')


cols <- c(4:9,16:18)
res2 <- log(b2[,cols])-log(b1[,cols])
colnames(res2) <- c("M1","M2","M3","U1","U2","U3","N1","N2","N3")
boxplot(res2,las=1,main='improvement in log(error rates)\nvs. single prior')
abline(h=0, col='red', lwd=2);abline(h=.693, col='red', lty=3)
abline(v=c(3.5,6.5),lwd=.5)

points(1:9, colMeans(res2) + (-2)*apply(res2,2,sd)/sqrt(ncol(res2)), pch="-", cex=3, col='red')
points(1:9, colMeans(res2) + 2*apply(res2,2,sd)/sqrt(ncol(res2)), pch="-", cex=3, col='red')

## d0<-read.csv("kmix6res0.csv",header=F)
## b0<-matrix(NA,25,18)
## for (i in 1:nrow(a)) b0[d0[i,3],d0[i,2]]<-d0[i,5]
## res0 <- b1[,cols]/b0[,cols]
## colnames(res0) <- c("M1","M2","M3","U1","U2","U3","N1","N2","N3")
## boxplot(res0,las=1,main='K-Mix:K-Mix-rho0 ratio of MSE')
## abline(h=1, col='red')
## abline(v=c(3.5,6.5),lwd=.5)
## (1-apply(res0,2,mean,na.rm=T))*sqrt(25)/apply(res0,2,sd,na.rm=T)

## points(1:9, colMeans(res0,na.rm=T) + (-2)*apply(res0,2,sd,na.rm=T)/sqrt(ncol(res0)), pch="-", cex=3, col='red')
## points(1:9, colMeans(res0,na.rm=T) + 2*apply(res0,2,sd,na.rm=T)/sqrt(ncol(res0)), pch="-", cex=3, col='red')

res3 <- log(b3[,cols])-log(b1[,cols])
res4 <- log(b4[,cols])-log(b1[,cols])
## res3 <- b1[,cols]/b3[,cols]
## res4 <- b1[,cols]/b4[,cols]

colnames(res3) <- c("M1","M2","M3","U1","U2","U3","N1","N2","N3")
boxplot(res3,las=1,main='improvement in log(error rates) vs. kNN', ylim=c(min(min(res3),0),max(res3)))
abline(h=0, col='red', lwd=2);abline(h=.693, col='red', lty=3)
abline(v=c(3.5,6.5),lwd=.5)

points(1:9, colMeans(res3) + (-2)*apply(res3,2,sd)/sqrt(ncol(res3)), pch="-", cex=3, col='red')
points(1:9, colMeans(res3) + 2*apply(res3,2,sd)/sqrt(ncol(res3)), pch="-", cex=3, col='red')

colnames(res4) <- c("M1","M2","M3","U1","U2","U3","N1","N2","N3")
boxplot(res4,las=1,main='improvement in log(error rates)\nvs. random forests', ylim=c(min(min(res4),0),max(res4)))
abline(h=0, col='red', lwd=2);abline(h=.693, col='red', lty=3)
abline(v=c(3.5,6.5),lwd=.5)
points(1:9, colMeans(res4) + (-2)*apply(res4,2,sd)/sqrt(ncol(res4)), pch="-", cex=3, col='red')
points(1:9, colMeans(res4) + 2*apply(res4,2,sd)/sqrt(ncol(res4)), pch="-", cex=3, col='red')
dev.off()



> b1/b2
 [1]  4.016176  3.870666  5.346032  7.345760  5.647740  7.502877  7.458462
 [8] 12.291923 13.219722  6.609550  8.724067 14.874955  4.496622  3.603336
[15]  3.896228  4.738201  5.338513  7.073940
> (1-b1)
 [1] 0.47173738 0.49420159 0.27130975 0.38181517 0.41179112 0.20214338
 [7] 0.28762577 0.23371303 0.24801041 0.26171498 0.27196467 0.25944610
[13] 0.54464055 0.51555508 0.29319175 0.36550713 0.34777025 0.03425132
> (1-b1)/b2*5
 [1] 17.932184 18.909601  9.952312 22.685144 19.769244  9.504570 15.057014
 [8] 18.744822 21.799694 11.715112 16.294800 26.056503 26.891315 19.173678
[15]  8.080988 13.647483 14.232532  1.254425
