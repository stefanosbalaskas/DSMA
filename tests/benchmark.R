library(DSMA)
v <- dsma_agreement(c(a=0,b=2),c(b=2.1,a=0))
stopifnot(identical(v$pass,c(TRUE,FALSE)),dsma_agreement(c(a=1),c(a=2),1,0)$pass)
y <- c(1,2,3,4,5,6)
g <- c("a","b","a","c","b","a")
p <- data.frame(base=y+c(1,2,2,3,2,2),best=y+.5,tie=y-.5)
for(mode in c("row","group")) {
  fit <- dsma_benchmark(y,p,"base",g,mode)
  s <- fit$tables$scores
  stopifnot(all(s$rank==c(3,1,1)),all(s$stable==c(FALSE,TRUE,TRUE)))
  for(i in 1:3) {
    keep <- g!=unique(g)[i]
    b <- dsma_benchmark(y[keep],p[keep,],"base",g[keep],mode)
    stopifnot(max(abs(b$tables$scores$gain-fit$tables$influence$gain_without[fit$tables$influence$unit==i]))<1e-10)
  }
}
a <- dsma_benchmark(y,p,"base")
stopifnot(a$tables$design$units==6)
grDevices::pdf(tempfile(),width=9,height=6)
for(k in dsma_plots(a)) plot(a,type=k)
grDevices::dev.off()
tmp <- tempfile()
dsma_export(dsma_publication(a),tmp,c("xlsx","html","json"))
unlink(tmp,recursive=TRUE)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(dsma_agreement(c(a=1),c(b=1)))
reject(dsma_agreement(c(a=1),c(a=1),-1))
reject(dsma_benchmark(y,p,"missing"))
reject(dsma_benchmark(y,p,"base",rep(1,6)))
reject(dsma_benchmark(y,p,"base",weighting="group"))
p$tie[1] <- NA
reject(dsma_benchmark(y,p,"base"))
