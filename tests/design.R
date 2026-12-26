library(DSMA)
set.seed(11)
p <- rep(1:20,each=10)
s <- rep(1:10,20)
y <- rnorm(200)
for(mode in c("person","item","crossed")) {
 a <- dsma_design(p,s,mode,score=function(i,j) (y[j]-mean(y[i]))^2)
 stopifnot(all(is.finite(a$loss)),identical(sort(unlist(lapply(a$splits,"[[","test"))),1:200))
 for(z in a$splits) {
  if(mode!="person") stopifnot(!length(intersect(s[z$train],s[z$test])))
  if(mode!="item") stopifnot(!length(intersect(p[z$train],p[z$test])))
 }
}
b <- s%%10+1
d <- dsma_crossboot(y,p,s,b,B=20)
set.seed(1)
w <- rexp(20)[p]
v <- rexp(10)
idx <- match(as.character(s),sort(unique(as.character(s))))
j <- match(as.character(b),sort(unique(as.character(s))))
stopifnot(abs(d$draws[1]-weighted.mean(y,w*v[idx]*v[j]))<1e-12,
 isTRUE(all.equal(d$draws,dsma_crossboot(y,p,b,s,B=20)$draws)))
u <- pnorm(y)
q <- dsma_pit(u,p,B=50)
stopifnot(abs(q$statistic-max(abs(ecdf(u)(q$grid)-q$grid)))<1e-12,is.finite(q$p))
set.seed(1)
run <- runif(200)
mat <- sapply(q$grid,function(t) tapply(as.numeric(u<=t)-mean(u<=t),p,sum)/200)
sim <- replicate(50,max(abs(colSums(mat*rnorm(20)))))
stopifnot(q$p==(1+sum(sim>=q$statistic))/51)
x <- rep(c(0,0,0,0,0,1,1,2,4,7),20)
dat <- data.frame(x=x)
for(m in c("zip","hurdle")) {
 fit <- dsma_zero(x~1,dat,m)
 ref <- optimize(function(l) -sum(dpois(x[x>0],l,log=TRUE)-log1p(-exp(-l))),
                 c(.01,10),tol=1e-10)
 pp <- mean(x>0)
 ll <- sum(dbinom(as.integer(x>0),1,pp,log=TRUE))-ref$objective
 stopifnot(abs(as.numeric(logLik(fit))-ll)<1e-5)
}
time <- rexp(100)
e <- as.integer(time<1)
time <- pmin(time,1)
a <- dsma_censored(time,e,"exponential")
stopifnot(abs(exp(coef(a))-sum(time)/sum(e))<1e-6)
wfit <- dsma_censored(time,e)
ref <- optim(c(0,0),function(z) -sum(ifelse(e==1,
 dweibull(time,exp(z[1]),exp(z[2]),log=TRUE),
 pweibull(time,exp(z[1]),exp(z[2]),lower.tail=FALSE,log.p=TRUE))),
 method="BFGS",control=list(reltol=1e-12))
stopifnot(abs(as.numeric(logLik(wfit))+ref$value)<1e-6)
a <- matrix(0,2,2)
stopifnot(!dsma_contrast(a,cbind(1:2,-1:-2))$stable)
