library(DSMA)
set.seed(150)
d <- expand.grid(p=1:8,i=1:6)
d <- d[-c(1,3,7,10,13,16,19,21,30,37),]
compare <- do.call(rbind,lapply(1:24,function(j) {
  x <- d
  x$y <- rnorm(8,sd=if(j<=8) 0 else 1.5)[x$p]+rnorm(6,sd=1.2)[x$i]+rnorm(nrow(x))
  f <- with(x,dsma_unbalanced(y,p,i))
  m <- lme4::lmer(y~1+(1|p)+(1|i),data=x,
    control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-10)))
  v <- as.data.frame(lme4::VarCorr(m))
  data.frame(draw=j,variance=max(abs(f$rows$variance-v$vcov[match(c("p","i","Residual"),v$grp)])),
    mean_error=abs(f$estimate-lme4::fixef(m)[1]),se_error=abs(f$se-sqrt(as.numeric(vcov(m)))),
    boundary=f$boundary,convergence=f$convergence,row.names=NULL)
}))
write.csv(compare,"unbalanced.csv",row.names=FALSE)
cat("BENCH external",max(compare$variance),max(compare$mean_error),max(compare$se_error),"\n")
stopifnot(max(compare$variance,compare$mean_error,compare$se_error)<.001,all(compare$convergence==0))
result <- do.call(rbind,lapply(c(0,.05,1),function(v) {
  truth <- c(v,1,1)
  z <- replicate(2000,{
    y <- rnorm(8,sd=sqrt(v))[d$p]+rnorm(6)[d$i]+rnorm(nrow(d))
    b <- dsma_boundary(y,d$p,d$i)$rows
    c(all(b$low<=truth & b$high>=truth),b$low[1]>0)
  })
  rate <- mean(z[1,])
  data.frame(person_variance=v,trials=ncol(z),joint=rate,
    mcse=sqrt(rate*(1-rate)/ncol(z)),exclude_zero=mean(z[2,]))
}))
write.csv(result,"boundary.csv",row.names=FALSE)
print(result)
stopifnot(all(result$joint>=.93),result$exclude_zero[1]<=.02)
