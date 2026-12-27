library(DSMA)
host <- Sys.info()[["sysname"]]
dir.create("out",showWarnings=FALSE)
stopifnot(length(getNamespaceExports("DSMA"))>=149)
base <- datasets::InsectSprays
x <- dsma_beyond_cf(base,"count",type="count",B=39,seed=830)
stopifnot(sum(x$tables$holdouts$test)==72,is.data.frame(summary(x)$evidence))
dsma_distribution_report(x,tempfile(),formats=c("html","json"))
cat("CHECK30 clean use",host,x$register$decision,"\n")
res <- list()
for(n in c(144,576,2304)) for(B in c(39,199)) {
  set.seed(870+n)
  d <- data.frame(id=rep(1:(n/12),each=12),item=rep(1:12,n/12))
  d$y <- exp(.2*rnorm(n/12)[d$id]+.1*rnorm(12)[d$item]+.3*rnorm(n))
  run <- function() dsma_beyond_cf(d,"y",participant="id",stimulus="item",families=c("norm","lnorm","gamma"),B=B,seed=310)
  invisible(run())
  for(k in 1:3) {
    gc(reset=TRUE)
    sec <- system.time(a <- run())[["elapsed"]]
    mem <- gc()
    col <- match("max used",colnames(mem))+1L
    stopifnot(!is.na(col),colnames(mem)[col]=="(Mb)")
    peak <- sum(mem[,col])
    stopifnot(peak>0,peak<8192)
    res[[length(res)+1]] <- data.frame(host,n,B,k,sec,peak_MiB=peak,object_bytes=as.numeric(object.size(a)))
  }
  cat("RESULT30",host,n,B,median(tail(do.call(rbind,res)$sec,3)),peak,"\n")
}
write.csv(do.call(rbind,res),paste0("out/scale-",host,".csv"),row.names=FALSE)
print(sessionInfo())
