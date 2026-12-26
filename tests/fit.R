library(DSMA)
x <- c(1,2,4,5,7,9,10,19)
a <- dsma_robust(x)
for(t in 0:1) for(r in 1:4) {
  ref <- mean(combn(x,r+2*t,function(z)
    sum((-1)^(0:(r-1))*choose(r-1,0:(r-1))*z[r+t-0:(r-1)])/r))
  stopifnot(abs(a[[1+t]][r]-ref)<1e-10)
}
z <- x-median(x)
stopifnot(abs(a$medcouple-median(outer(z[z<0],z[z>0],function(l,h) (h+l)/(h-l))))<1e-10)
set.seed(31)
y <- rgamma(90,3,2)
state <- .Random.seed
m <- dsma_fit(y,B=19)
stopifnot(identical(state,.Random.seed),all(m$table$valid==19),
          all(is.finite(m$table$cv_logloss)),identical(m,dsma_fit(y,B=19)))
for(f in c("norm","lnorm","exp","gamma","weibull")) {
  ref <- MASS::fitdistr(y,switch(f,norm="normal",lnorm="lognormal",exp="exponential",f))
  row <- m$table[m$table$family==f,]
  stopifnot(abs(row$logLik-as.numeric(logLik(ref)))<1e-4,
            abs(row$AIC-AIC(ref))<2e-4,abs(row$BIC-BIC(ref))<2e-4)
}
stopifnot(abs(m$table$KS[1]-unname(ks.test(y,"pnorm",mean(y),
  sqrt(mean((y-mean(y))^2)))$statistic))<1e-12)
for(j in unique(m$fold)) {
  test <- m$fold==j
  ref <- MASS::fitdistr(y[!test],"normal")$estimate
  stopifnot(max(abs(m$details$norm$loss[test]+dnorm(y[test],ref[1],ref[2],log=TRUE)))<1e-10)
}
d <- rnbinom(150,size=1,mu=6)
b <- dsma_fit(d,"count",B=9)
stopifnot(all(is.finite(b$table$AIC)),abs(b$table$logLik[1]-
  as.numeric(logLik(glm(d~1,family=poisson()))))<1e-8,
  abs(b$table$logLik[3]-as.numeric(logLik(MASS::glm.nb(d~1))))<1e-5,
  abs(b$table$logLik[2]-sum(dgeom(d,1/(1+mean(d)),log=TRUE)))<1e-9)
grid <- 0:max(d)
stopifnot(abs(b$table$KS[1]-max(abs(ecdf(d)(grid)-ppois(grid,mean(d)))))<1e-12)
bad <- dsma_fit(rep(0:1,5),"count",B=9)
stopifnot(is.na(bad$table$p[3]),is.na(bad$table$flag[3]),
  inherits(try(dsma_fit(y,"count"),silent=TRUE),"try-error"))
