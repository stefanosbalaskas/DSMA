library(DSMA)
stopifnot(dsma_shape(c(-1,-1,1,1))$kurtosis==1,
          dsma_shape(c(0,0,0,0,1))$zero_iqr)
set.seed(30)
for(i in 1:80) {
 p <- sample(rep(1:5,each=5))
 a <- sample(1:8,25,TRUE)
 b <- (a+sample(1:7,25,TRUE)-1)%%8+1
 y <- rnorm(25)
 for(two in c(TRUE,FALSE)) {
   K <- outer(p,p,"==") | outer(a,a,"==")
   if(two) K <- K | outer(a,b,"==") | outer(b,a,"==") | outer(b,b,"==")
   out <- dsma_gain(y,p,a,if(two) b else NULL)
   u <- (y-mean(y))/25
   stopifnot(abs(out$union_variance-sum(K*outer(u,u)))<1e-12)
 }
}
stopifnot(dsma_gain(c(1,2,6),c(1,1,2),1:3,target="person")$estimate==3.75)
ref <- read.csv("parity.csv")
for (d in split(ref,ref$case)) {
  fit <- with(d,dsma_gain(y,p,a,b,"person"))
  swapped <- with(d,dsma_gain(y,p,b,a,"person"))
  stopifnot(abs(fit$estimate-d$estimate[1])<1e-12,
            abs(fit$iid_variance-d$iid[1])<1e-12,
            abs(fit$union_variance-d$union[1])<1e-12,
            abs(fit$union_variance-swapped$union_variance)<1e-12)
  if(d$union[1]<0) stopifnot(fit$status=="invalid_negative")
}
fails <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(fails(dsma_shape(rep(1,4))), fails(dsma_shape(c(1:4,NA))),
          fails(dsma_gain(1:3,1:3,1:3,1:3)),
          fails(dsma_gain(1:3,c(1,NA,3),1:3)))
s <- dsma_shape(datasets::faithful$eruptions)
stopifnot(isTRUE(all.equal(s,dsma_shape(60*datasets::faithful$eruptions))))
