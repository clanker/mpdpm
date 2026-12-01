mvhist <- function(x, cols=NULL, bins=20){
	if (length(cols)==0) cols <- 1:ncol(x)
	par(mfrow=c(ceiling(length(cols)/4),4), mai=c(1,1,1,.5)/4)
	for (j in cols)
		hist(x[,j], bins, main=sprintf('#%i %s', j, names(x)[j]))
}
mvlog <- function(x, cols){
	for (j in cols){
		if (min(x[,j]) == 0){ 
			x[,j] <- log10(x[,j] + 1)
		} else {
			x[,j] <- log10(x[,j])
		}
	}
	return(x)
}
midpoints <- function(x){
	n <- length(x)
	return(0.5*(x[1:(n-1)]+x[2:n]))
}
mvcomp <- function(x1, x2, cols=NULL){
	if (length(cols)==0) cols <- 1:ncol(x1)
	par(mfrow=c(ceiling(length(cols)/4),4), 
		mai=c(1,1,1,.5)/4, omi=c(3,2,3,2)/12)
	for (j in cols){
		a <- hist(c(x1[,j], x2[,j]), breaks=12, plot=F)
		a1 <- hist(x1[,j], breaks=a$breaks, plot=F)
		a2 <- hist(x2[,j], breaks=a$breaks, plot=F)
		vx <- range(c(x1[,j], x2[,j]), na.rm=T)
		vx <- vx + .5 * c(-1,1) * diff(a$breaks[1:2])
		vy <- c(.037, 1) * max(c(a1$density, a2$density))
		dy <- 0.025 * vy[2]
		# .037 above so zero is at bottom of plot

		# prevent hidden bars:
		isoverlap <- which(a1$density <= a2$density &
			a1$density > a2$density - dy & a1$density > 0)	
		a1$density[isoverlap] <- a2$density[isoverlap] - dy
		a1$density[a1$density < 0] <- 0
		isoverlap <- which(a2$density < a1$density &
			a2$density > a1$density - dy)
		a2$density[isoverlap] <- a1$density[isoverlap] - dy			
		a2$density[a2$density < 0] <- 0

		ispos <- which(a1$density > 0)
		plot(midpoints(a1$breaks)[ispos], a1$density[ispos], 
			type='p', pch='-', xlim=vx, ylim=vy, cex=2.5, col='red', 
			main=sprintf('#%i %s', j, names(x1)[j]))
		abline(h=0, col='grey75')
		ispos <- which(a2$density > 0)
		points(midpoints(a2$breaks)[ispos], a2$density[ispos], 
			pch='-', cex=2.5, col='blue')
		dx <- diff(vx)*.04
		text(vx[1]+dx, vy[2], 'X1', cex=1, pos=1, col='red')
		text(vx[2]-dx, vy[2], 'X2', cex=1, pos=1, col='blue')
	}
}
mvscale <- function(x1, x2=NULL, yind=1){
	if (length(x2)==0 | is.data.frame(x2)){
		# standardize x1 (and x2 if present)
		xm <- colMeans(x1)
		#xc <- cor(x1[,yind], x1, method="spearman")
		xs <- apply(x1, 2, sd) #* (1.01/(abs(xc)+.01))
		x1 <- sweep(x1, 2, xm, "-")
		x1 <- sweep(x1, 2, xs, "/")
		if (is.data.frame(x2)){
			x2 <- sweep(x2, 2, xm, "-")
			x2 <- sweep(x2, 2, xs, "/")
		}
		return(list(m1=x1, m2=x2, mean=xm, scale=xs))
	} else {
		# x2 is mvscale output, get back original matrix
		x1 <- sweep(x1, 2, x2$scale, "*")
		x1 <- sweep(x1, 2, x2$mean, "+")
		return(x1)
	}	
}
rmse <- function(truth, pred=NULL){
	if (length(pred)==0){
		a <- mean((truth - mean(truth))^2)
	} else {
		if (is.matrix(pred)){
			a <- colMeans((sweep(pred, 1, truth, "-"))^2)
		} else {
			a <- mean((truth - pred)^2)
		}
	}
	return(sqrt(a))
}
mvcor <- function(X, y=1, digits=3){
	d <- X[,c(y,setdiff(1:ncol(X),y))]
	round(cor(d,method='spearman'),digits)
}
createcsv <- function(data, rtr, rte, cx, cy, fileroot){
	# rtr = training rows
	# rte = testing rows
	# cx = testing compilation number (typically 1 to 25)
	# cy = cross-validation test set (typically 1 to 10)
	trfile <- paste(fileroot, cx, "f", cy, "a.csv", sep="")
	tefile <- paste(fileroot, cx, "f", cy, "b.csv", sep="")
	truth <- data[rte,1]
	X <- mvscale(data[rtr,], data[rte,])
	X$m2[,1] <- truth
    write.table(rbind(X$mean, X$scale, X$m1), file=trfile, sep=",",
		row.names=F, col.names=F)
    write.table(X$m2, file=tefile, sep=",", row.names=F, col.names=F)
    # cat("For ",seedno,": dimension of train is:",dim(train),", and ")
    # cat("test is:",dim(test),"\n")
}