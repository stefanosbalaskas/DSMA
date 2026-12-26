library(DSMA)
y <- c(2,4,NA,NA,5,7,9,NA)
g <- rep(1:2,each=4)
a <- dsma_missing(y,c(0,10),g,delta=-10:10,threshold=6)
stopifnot(abs(a$mar-5)<1e-12,abs(a$ipw-5)<1e-12,
 abs(a$tipping_delta-8/3)<1e-10,
 all(a$bounds==c(27,57)/8),all(diff(a$sensitivity$estimate)>=0))
w <- 1/predict(glm(!is.na(y)~factor(g),family=binomial()),type="response")
stopifnot(abs(weighted.mean(y,w,na.rm=TRUE)-a$ipw)<1e-7)
vals <- list(c(1,2,4),c(1,2,5),c(1,2,6))
p <- dsma_pool(vals)
ref <- mitools::MIcombine(lapply(vals,mean),lapply(vals,function(x) matrix(var(x)/3)))
stopifnot(abs(ref$coefficients-p$estimate)<1e-10,abs(ref$variance-p$total)<1e-10,
 abs(ref$df-p$df)<1e-8)
l <- c(NA,1,2,3,4,5,6,7)
r <- c(1,1,3,4,4,6,NA,NA)
fit <- dsma_interval(l,r,"exponential")
ll <- function(rate) log1p(-exp(-rate))+sum(dexp(c(1,4),rate,log=TRUE))+
 sum(log(exp(-rate*c(2,3,5))-exp(-rate*c(3,4,6))))-rate*13
ref <- optimize(ll,c(.001,5),maximum=TRUE,tol=1e-10)
stopifnot(abs(as.numeric(logLik(fit))-ref$objective)<1e-6)
t <- c(1,1,2,2,3,4,4,5)
j <- c(1,0,2,1,0,1,2,0)
d <- dsma_cif(t,j)
aj <- survival::survfit(survival::Surv(t,factor(j))~1)
stopifnot(max(abs(as.matrix(d[,3:5])-aj$pstate))<1e-12,
 max(abs(rowSums(d[,3:5])-1))<1e-12,
 inherits(try(dsma_missing(y,c(0,1)),silent=TRUE),"try-error"),
 inherits(try(dsma_interval(r,l),silent=TRUE),"try-error"))
