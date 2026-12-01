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
