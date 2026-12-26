library(DSMA)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(407)
y <- matrix(rnorm(120),12,10)+rnorm(12,sd=2)+rep(rnorm(10,sd=2),each=12)
d <- expand.grid(p=factor(1:12),i=factor(1:10))
d$y <- c(y)
m <- lme4::lmer(y~1+(1|p)+(1|i),data=d,
  control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-10)))
ref <- as.data.frame(lme4::VarCorr(m))
v <- dsma_vc(y,B=100)
a <- dsma_small(y)
err <- c(v$rows$estimate-ref$vcov[match(c("p","i","Residual"),ref$grp)],
  a$variance-as.numeric(vcov(m)[1,1]))
cat("INFER variance agreement",max(abs(err)),"\n")
stopifnot(max(abs(err))<.001,all(v$rows$profile_low<=v$rows$estimate),
  all(v$rows$profile_high>=v$rows$estimate),a$status=="ok")
z <- matrix(c(-1,1,1,-1),2)
stopifnot(dsma_small(z)$status=="nonpositive",dsma_vc(z,B=9)$status=="review")
reject(dsma_small(z*0))
reject(dsma_small(1:4))
reject(dsma_vc(z,B=1))
reject(dsma_identify(list(gram=diag(0,2))))
reject(dsma_identify(list(gram=matrix(c(1,2,2,1),2))))
stopifnot(dsma_identify(list(gram=matrix(1,2,2)))$status=="weak",
  dsma_identify(list(gram=diag(2)))$status=="ok")
x <- cbind(a=rnorm(60),b=rnorm(60))
g <- rep(1:20,each=3)
sim <- dsma_simultaneous(x,g,B=200,seed=8)
se <- apply(rowsum(x,g)/3,2,sd)/sqrt(20)
stopifnot(max(abs(sim$rows$se-se))<1e-12,
  dsma_simultaneous(unname(x),B=10)$clusters==60)
reject(dsma_simultaneous(x*0,B=10))
reject(dsma_simultaneous(x,g*0))
reject(dsma_simultaneous(x,B=1))
roots <- dsma_tipping(1:7,c(-1,1,0,0,1,-1,0))
stopifnot(all(roots$start==c(1.5,3,5.5,7)),roots$end[2]==4,
  nrow(dsma_tipping(1:3,1:3))==0)
reject(dsma_tipping(3:1,1:3))
time <- c(1,2,2,3,4,5,6)
cause <- c(1,2,0,1,0,2,1)
h <- dsma_history(time,cause)
ref <- survival::survfit(survival::Surv(time,factor(cause))~1)
err <- max(abs(ref$pstate-as.matrix(h$rows[,3:5])))
cat("INFER AJ difference",err,"\n")
stopifnot(err<1e-12,dsma_history(time,cause,entry=c(0,0,0,1,2,1,2),tau=2.5)$rows$risk[1]==3)
reject(dsma_history(time,cause,tau=7))
reject(dsma_history(c(1,3),c(1,1),c(0,2)))
chains <- array(rnorm(4000),c(500,4,2))
chains[,1,2] <- chains[,1,2]+4
diag1 <- dsma_chains(chains)
dimnames(chains) <- list(NULL,NULL,c("a","b"))
stopifnot(diag1$status[2]=="review",dsma_chains(chains)$parameter[1]=="a")
reject(dsma_chains(x))

set.seed(8)
w <- matrix(rnorm(20*200),20)
delta <- crossprod(w,scale(rowsum(x,g)))/sqrt(19)
crit <- quantile(apply(abs(delta),1,max),.95,type=1)
cat("INFER max statistic difference",abs(crit-sim$critical),"\n")
stopifnot(abs(crit-sim$critical)<1e-12)

# Independently profile a dense covariance on an orthonormal contrast basis.
yy <- y[1:6,1:5]
P <- kronecker(matrix(1,5,5),diag(6))
I <- kronecker(diag(5),matrix(1,6,6))
Q <- qr.Q(qr(matrix(1,30,1)),complete=TRUE)[,-1]
w <- crossprod(Q,c(yy))
objective <- function(b) {
  V <- crossprod(Q,(b[1]*P+b[2]*I+b[3]*diag(30))%*%Q)
  as.numeric(determinant(V,logarithm=TRUE)$modulus)+sum(w*solve(V,w))
}
vv <- dsma_vc(yy,B=49)$rows
b <- vv$estimate
err <- numeric()
for(j in 1:3) for(end in c(vv$profile_low[j],vv$profile_high[j])) {
  if(end==0) next
  b0 <- b
  b0[j] <- end
  loss <- function(u) {
    b0[-j] <- u
    objective(b0)
  }
  sol <- optim(b[-j],loss,method="L-BFGS-B",lower=c(0,0,1e-8)[-j],
    control=list(ndeps=c(1e-6,1e-6)))
  err <- c(err,sol$value-objective(b)-qchisq(.95,1))
}
cat("INFER profile deviance difference",max(abs(err)),"\n")
stopifnot(length(err)>=3,max(abs(err))<1e-5)

review <- dsma_audit(data.frame(x=1:4),steps=list(
  weak=function(d,r) dsma_identify(list(gram=matrix(1,2,2))),
  chains=function(d,r) diag1,small=function(d,r) dsma_small(z)))
stopifnot(all(review$register$status=="review"))

dashboard <- dsma_audit(data.frame(x=1:60),steps=list(means=function(d,r) sim))
folder <- tempfile()
dsma_report(dashboard,folder,"html")
stopifnot(any(grepl("Simultaneous decisions",readLines(file.path(folder,"audit.html")))))
unlink(folder,recursive=TRUE)

G <- diag(2)
dimnames(G) <- list(c("a","b"),c("a","b"))
stopifnot(dsma_identify(list(gram=G))$rows$component[2]=="b",
  dsma_small(matrix(c(1,2,2,5),2))$status=="review")
