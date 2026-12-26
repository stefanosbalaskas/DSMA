library(DSMA)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
a <- c(20,30,10,35,5)
b <- c(25,15,12,30,18)
r <- dsma_risk_bounds(a,b)
stopifnot(abs(r$lower[3]+.10)<1e-12,abs(r$upper[3]-.35)<1e-12,
          all(r$restricted_lower>=r$lower-1e-12),
          all(r$restricted_upper<=r$upper+1e-12))
ref <- function(z) z[1]/sum(z[1:2])*sum(z[1:3])/sum(z[1:4])
neutral <- dsma_risk_bounds(a,b,c(0,0),c(0,0))
stopifnot(abs(neutral$restricted_lower[3]-(ref(b)-ref(a)))<1e-12,
          is.na(dsma_risk_bounds(a,c(0,0,1,1,0))$restricted_upper[3]))
reject(dsma_risk_bounds(a,b,c(1,-1)))
reject(dsma_risk_bounds(a,-b))
reject(dsma_cumulative(0:2,3,3))
paths <- expand.grid(rep(list(1:3),5))
miss <- apply(paths,1,function(y) {
  path <- dsma_cumulative(y,5,3,alpha=.2)
  truth <- c(sum(y<=1),sum(y<=2))
  stopifnot(all(diff(tail(path$observed,2))>=0))
  anyNA(path$lower)||any(path$lower>truth[path$cut]|path$upper<truth[path$cut])
})
rates <- tapply(miss,apply(paths,1,function(y) paste(tabulate(y,3),collapse="-")),mean)
stopifnot(max(rates)<=.2+1e-12)
cat("DECISION ordinal paths",length(miss),"worst exclusion",max(rates),"\n")
prob <- seq(.01,1,.01)
e <- as.numeric(seq_along(prob)%%7==0)
sel <- dsma_selective(prob,e,c(0,.15,.4,.7,.9),risk=.3)
err <- vapply(1:5,function(j) {
  z <- sel$rows[j,]
  z$upper-binom.test(z$errors,z$accepted,alternative="less",conf.level=.99)$conf.int[2]
},numeric(1))
cat("DECISION binomial error",max(abs(err)),"\n")
stopifnot(max(abs(err))<1e-12,sel$threshold==0,
 dsma_selective(prob,e,0)$minimum_zero_error==29,
 dsma_selective(prob,e,seq(0,1,.2))$minimum_zero_error==46,
 is.na(dsma_selective(.4,1,c(.3,1))$threshold),
 dsma_selective(rep(.9,29),rep(0,29),.8)$threshold==.8)
reject(dsma_selective(prob,e,c(.1,.1)))
p <- c(1,1,2,2)
i <- c(1,2,3,4)
j <- c(1,3,4,1)
w <- 1:4
l <- w/4
m <- dsma_loads(l,p,i,j,w)
loads <- sapply(i,function(a) sum(w[i==a|j==a]))/10
stopifnot(abs(m$proxy-(sum(loads^2)+.3^2+.7^2+sum((w/10)^2)))<1e-12,
 abs(m$estimate-weighted.mean(l,w))<1e-12,
 dsma_loads(l,i,i)$proxy==.75)
reject(dsma_loads(l,i,i,weights=-w))
