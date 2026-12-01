setwd('/Users/clanker/Documents/Archive13/research/final/paper1sims_v3')
source('kmixfun_v34.R')

dir.create('tc_v3')

for (Xdim in c(8,16)) {
    cat('\n Xdim = ',Xdim,'  \n')
    for (caseno in 1:10) {
        thisdir <- paste('tc_v3/tc',Xdim,'_',caseno,sep='')
        dir.create(thisdir)
        for (seedno in 1:25) {
            out <- datagen_v3.fun(Xdim, caseno, seedno)
            out$te[,1] <- out$orac
            write.table(out$tr, file=paste(thisdir,
                                    '/train',seedno,'.csv',sep=''),
                      row.names=F, col.names=F, sep=',')
            write.table(out$te, file=paste(thisdir,
                                    '/test',seedno,'.csv',sep=''),
                      row.names=F, col.names=F, sep=',')
            ## write.table(out$mem$tr, file=paste(thisdir,
            ##                             '/memtr',seedno,'.csv',sep=''),
            ##           row.names=F, col.names=F, sep=',')
            ## write.table(out$mem$te, file=paste(thisdir,
            ##                             '/memte',seedno,'.csv',sep=''),
            ##           row.names=F, col.names=F, sep=',')
        }
        cat('caseno=',caseno,'\n')
    }
}
