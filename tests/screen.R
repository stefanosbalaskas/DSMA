library(DSMA)
set.seed(94)
x <- datasets::faithful$eruptions
before <- .Random.seed
a <- dsma_screen(x,B=50)
stopifnot(identical(before,.Random.seed), identical(a,dsma_screen(x,B=50)),
  a$valid==50, abs(sum(a$candidates$first_share)-1)<1e-12)
b <- dsma_screen(x*60,B=50)
stopifnot(isTRUE(all.equal(a$candidates,b$candidates)))
q <- quantile(x,1:19/20)
s <- sqrt(mean((x-mean(x))^2))
stopifnot(abs(a$candidates$distance[1]-mean(abs(q-qnorm(1:19/20,mean(x),s)))/s)<1e-12)
z <- dsma_screen(-8:8,B=10)
stopifnot(sum(z$candidates$eligible)==1,z$candidates$first_share[1]==1,
          all(is.na(z$candidates$distance[-1])))
d <- datasets::CO2
g <- dsma_screen(d$uptake,d$Plant,B=30)
stopifnot(g$units==12,g$resampling=="cluster")
f <- suppressWarnings(dsma_screen(rep(1:2,each=5),rep(1:2,each=5),B=50))
stopifnot(f$valid>0,f$valid<50)
stopifnot(inherits(try(dsma_screen(1:8,B=0),silent=TRUE),"try-error"))
