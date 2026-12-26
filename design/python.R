library(DSMA)
set.seed(160)
d <- expand.grid(p=1:10,i=1:8)[-c(3,6,9,13,22,44,65),]
d$y <- rnorm(10)[d$p]+rnorm(8)[d$i]+rnorm(nrow(d))
write.csv(d,"fixture.csv",row.names=FALSE)
s <- dsma_sparse(d,"y","p","i")
stopifnot(s$converged)
test <- with(d,dsma_boundary_test(y,p,i))
n <- dsma_normality(d,"y",bootstrap=49)$tables$normality
m <- dsma_selection(c(1,2,4,NA),c(-.5,0,.5))
p <- dsma_power(12,9,.8,B=50000,seed=160)$rows
r <- c(Fstat=test$Fstat,pvalue=test$p,mean=unname(s$coefficients$cond[1]),
  person=as.numeric(s$variance$cond$p),item=as.numeric(s$variance$cond$i),
  residual=stats::sigma(s$model)^2,AD=n$statistic[1],CvM=n$statistic[2],
  KS=n$statistic[3],JB=n$statistic[4],SW=n$statistic[5],tilt=m$rows$estimate[3],
  power=p$power,null_rate=p$null_rate)
write.csv(data.frame(metric=names(r),R=r),"native.csv",row.names=FALSE)

set.seed(166)
large <- expand.grid(p=factor(seq_len(500)),i=factor(seq_len(100)))
large$y <- rnorm(500)[large$p]+rnorm(100)[large$i]+rnorm(nrow(large))
big <- dsma_sparse(large,"y","p","i")
stopifnot(big$converged)
cat("SPARSE",nrow(large),big$status,stats::sigma(big$model),"\n")
