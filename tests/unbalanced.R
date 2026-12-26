library(DSMA)
set.seed(53)
d <- expand.grid(p=1:9,i=1:7)
d$y <- rnorm(9,sd=4)[d$p]+rnorm(7,sd=3)[d$i]+rnorm(nrow(d))
y <- matrix(d$y,9)
fit <- with(d,dsma_unbalanced(y,p,i))
ci <- with(d,dsma_boundary(y,p,i))
ms <- dsma_vc(y,B=19)$mean_squares
df <- c(8,6,48)
lo <- ms*df/qchisq(1-.05/6,df)
hi <- ms*df/qchisq(.05/6,df)
ref <- c(pmax(0,(lo[1:2]-hi[3])/c(7,9)),lo[3],
         pmax(0,(hi[1:2]-lo[3])/c(7,9)),hi[3])
err <- max(abs(ref-c(ci$rows$low,ci$rows$high)))
cat("BENCH pivot difference",err,"\n")
stopifnot(err<1e-7,abs(fit$estimate-mean(y))<1e-7,fit$status=="ok",ci$status=="ok")
z <- matrix(c(-1,1,1,-1),2)
stopifnot(dsma_boundary(c(z),c(row(z)),c(col(z)))$status=="review",
  dsma_unbalanced(c(z),c(row(z)),c(col(z)))$status=="review")
d <- d[-c(2,7,9,10,14,24,52),]
m <- lme4::lmer(y~1+(1|p)+(1|i),data=d,
  control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-10)))
v <- as.data.frame(lme4::VarCorr(m))
f <- with(d,dsma_unbalanced(y,p,i))
delta <- c(f$rows$variance-v$vcov[match(c("p","i","Residual"),v$grp)],
  f$estimate-lme4::fixef(m),f$se-sqrt(as.numeric(vcov(m))))
cat("BENCH incomplete REML difference",max(abs(delta)),"\n")
stopifnot(max(abs(delta))<.001)
r <- with(d,dsma_boundary(y,p,i))$rows
s <- with(d,dsma_boundary(3*y+5,i,p))$rows[c(2,1,3),]
stopifnot(max(abs(9*r$low-s$low),abs(9*r$high-s$high))<1e-7)
bad <- function(y,p,i) stopifnot(inherits(try(dsma_unbalanced(y,p,i),silent=TRUE),"try-error"))
bad(1:4,1:4,c(1,1,2,2))
bad(1:4,c(1,1,2,2),c(1,1,2,2))
bad(rep(1,4),c(1,1,2,2),c(1,2,1,2))
bad(1:4,c(1,1,2,2),c(1,2,1,2))

extreme <- with(d,dsma_boundary(y,p,i,level=1-.Machine$double.eps))
stopifnot(extreme$rows$low[3]>0,all(is.finite(extreme$rows$high)))
