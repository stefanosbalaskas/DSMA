library(DSMA)
library(lme4)
task <- as.integer(commandArgs(TRUE)[1])
set.seed(26020+task)
dir.create("boot26")
setwd("boot26")
ctrl <- lmerControl(check.conv.singular="ignore")
results <- list()
for(k in 1:30) {
  d <- expand.grid(p=factor(1:12),i=factor(1:6))
  if(task%%2==0) d <- d[(as.integer(d$p)+as.integer(d$i))%%3!=0,]
  d$x <- sample(rep(c(-.5,.5),nrow(d)/2))
  d$y <- .5*rnorm(12)[d$p]+.5*rnorm(6)[d$i]+rnorm(nrow(d))+
    (task>2)*.4*rnorm(12)[d$p]*d$x
  f <- if(task>2) lmer(y~x+(1+x|p)+(1|i),d,control=ctrl) else
                   lmer(y~x+(1|p)+(1|i),d,control=ctrl)
  a <- dsma_boot_test(f,"x",B=99,seed=260000+task*100+k)
  z <- a$draws$pivot
  powerp <- (1+sum(abs(z)>=abs((a$observed$estimate+.5)/a$observed$se),na.rm=TRUE))/(a$precision$valid+1)
  results[[k]] <- data.frame(task,k,singular=isSingular(f),nonconverged=dsma_failure_audit(f)$nonconverged,
    estimate=a$observed$estimate,se=a$observed$se,p=a$precision$p,powerp,
    covered=a$interval[1]<=0 && a$interval[2]>=0,
    valid=a$precision$valid,failed=a$failures$invalid,boundary=a$failures$singular)
  write.csv(a$draws,paste0("draw-",k,".csv"),row.names=FALSE)
}
r <- do.call(rbind,results)
write.csv(r,"trials.csv",row.names=FALSE)
cat("BOOT26",task,"null rejection",mean(r$p<.05),"power",mean(r$powerp<.05),
    "coverage",mean(r$covered),"failed",sum(r$failed),"boundary",sum(r$boundary),
    "original singular",sum(r$singular),"nonconverged",sum(r$nonconverged),"\n")
if(task==1) {
  fit <- lmer(Reaction~Days+(Days|Subject),sleepstudy)
  a <- dsma_inference_compare(fit,"Days",B=1999,rhs=8,seed=2610)
  print(dsma_inference_report(a))
  write.csv(a$rows,"sleepstudy.csv",row.names=FALSE)
  write.csv(a$bootstrap$draws,"sleepstudy-draws.csv",row.names=FALSE)
}
if(task==2) {
  full <- lmer(Reaction~Days+(1|Subject),sleepstudy,REML=FALSE)
  reduced <- lmer(Reaction~1+(1|Subject),sleepstudy,REML=FALSE)
  pb <- pbkrtest::PBmodcomp(full,reduced,nsim=499,seed=2620)
  print(pb)
  write.csv(pb$test,"nested-ML.csv")
}
if(task==3) {
  a <- dsma_inference_compare(lmer(diameter~1+(1|plate)+(1|sample),Penicillin),
      "(Intercept)",B=1999,rhs=22,seed=2630)
  print(dsma_inference_report(a))
  write.csv(a$rows,"penicillin.csv",row.names=FALSE)
  write.csv(a$bootstrap$draws,"penicillin-draws.csv",row.names=FALSE)
}
print(sessionInfo())
