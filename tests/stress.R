library(DSMA)
set.seed(240)
state <- .Random.seed
for(law in c("normal","skewed","heavy_tail","heterogeneous")) {
  x <- dsma_stress(6,5,B=35,seed=15,law=law,keep=TRUE)
  stopifnot(identical(state,.Random.seed),all(x$summary$coverage+x$summary$type1==1),
    identical(x$summary,dsma_stress(6,5,B=35,seed=15,law=law)$summary))
}
m <- matrix(c(-1,1,1,-1),2)
a <- dsma_cross_interval(m)
stopifnot(a$variance[2]<0,!a$valid[2],is.na(a$low[2]),!a$valid[3])
m <- matrix(rnorm(63),7,9)
a <- dsma_cross_interval(m)
stopifnot(abs(a$variance[1]-var(c(m))/63)<1e-12,
  abs(a$variance[3]-var(rowMeans(m))/7-var(colMeans(m))/9)<1e-12)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(dsma_stress(1,2))
reject(dsma_stress(sd=c(0,0,0)))
reject(dsma_cross_interval(matrix(1:3,nrow=1)))

few <- lapply(1:40,function(seed) dsma_stress(2,2,c(0,0,1),B=2,seed=seed)$summary)
stopifnot(any(vapply(few,function(z) z$valid[2]==0 && is.na(z$type1[2]),logical(1))))
