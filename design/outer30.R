library(DSMA)
library(lme4)
shard <- as.integer(commandArgs(TRUE)[1])
stopifnot(shard %in% 1:20)
ctrl <- lmerControl(check.conv.singular="ignore")
one <- function(k) {
  id <- (shard-1)*200+k
  set.seed(3000000+id)
  slope <- id%%2==0
  d <- expand.grid(p=factor(1:12),i=factor(1:6))
  d <- d[(as.integer(d$p)+as.integer(d$i))%%3!=0,]
  d$x <- sample(rep(c(-.5,.5),24))
  d$y <- .5*rnorm(12)[d$p]+.5*rnorm(6)[d$i]+rnorm(48)+slope*.4*rnorm(12)[d$p]*d$x
  row <- data.frame(id,slope,fit=FALSE,report=FALSE,singular=NA,nonconverged=NA,
     estimate=NA_real_,se=NA_real_,p=NA_real_,powerp=NA_real_,covered=NA,
     valid=NA_integer_,failed=NA_integer_,boundary=NA_integer_,reason="")
  tryCatch({
    f <- lmer(y~x+(1+x|p)+(1|i),d,control=ctrl)
    row$fit <- TRUE
    row$singular <- isSingular(f)
    row$nonconverged <- dsma_failure_audit(f)$nonconverged
    a <- dsma_boot_test(f,"x",B=99,seed=3100000+id)
    z <- a$draws$pivot
    row$estimate <- a$observed$estimate
    row$se <- a$observed$se
    row$p <- a$precision$p
    row$valid <- a$precision$valid
    row$failed <- a$failures$invalid
    row$boundary <- a$failures$singular
    row$powerp <- (1+sum(abs(z)>=abs((row$estimate+.5)/row$se),na.rm=TRUE))/(row$valid+1)
    row$covered <- a$interval[1]<=0 && a$interval[2]>=0
    row$report <- is.finite(row$p)&&is.finite(row$powerp)&&!is.na(row$covered)
    list(row=row,z=z)
  },error=function(e) {
    row$reason <- conditionMessage(e)
    list(row=row,z=rep(NA_real_,99))
  })
}
res <- parallel::mclapply(1:200,function(k) suppressWarnings(suppressMessages(one(k))),
               mc.cores=3,mc.set.seed=FALSE)
d <- do.call(rbind,lapply(res,"[[","row"))
stopifnot(nrow(d)==200,sum(d$report)>175)
dir.create("out")
write.csv(d,sprintf("out/outer-%02d.csv",shard),row.names=FALSE)
write.csv(cbind(id=d$id,do.call(rbind,lapply(res,"[[","z"))),sprintf("out/pivots-%02d.csv",shard),row.names=FALSE)
cat("STUDY30",shard,sum(d$report),sum(d$singular),sum(d$failed),"\n")
print(sessionInfo())
