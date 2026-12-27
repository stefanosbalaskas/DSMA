library(DSMA)
task <- as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% 1:12)
dir.create("study29",showWarnings=FALSE)
setwd("study29")
fs <- c("norm","lnorm","gamma")
truth <- c(fs,"mixture")[(task-1)%%4+1]
design <- c("iid","cluster","crossed")[(task-1)%/%4+1]
# A reproducible nearest-locus rule in raw squared skewness and Pearson kurtosis.
u <- seq(0,2,length.out=1001)
loci <- list(norm=matrix(c(0,3),1),lnorm=cbind((u+3)^2*u,(u+1)^4+2*(u+1)^3+3*(u+1)^2-3),
             gamma=cbind((u+3)^2*u,3+1.5*(u+3)^2*u))
cf <- function(x) {
  z <- (x-mean(x))/sqrt(mean((x-mean(x))^2))
  a <- c(mean(z^3)^2,mean(z^4))
  which.min(vapply(loci,function(m) min((m[,1]-a[1])^2+(m[,2]-a[2])^2),numeric(1)))
}
code <- function(h) sum(2^(h-1))
screen <- function(e) {
  d <- dsma_distribution_decision(e)
  if(d$state=="insufficient") return(-1)
  code(which(d$table$retained))
}
choose <- function(e,pass=FALSE,gap=.05) {
  e$limits[3] <- gap
  if(pass) e$table$pass <- 1
  screen(e)
}
trial <- function(k) {
  seed <- 2900000+1000*task+k
  set.seed(seed)
  m <- if(k<=200) 12 else 24
  q <- m/2
  n <- m*q
  i <- rep(seq_len(m),each=q)
  j <- rep(seq_len(q),m)
  I <- if(design!="iid") i
  J <- if(design=="crossed") j
  z <- switch(design,iid=rnorm(n),cluster=sqrt(.5)*(rnorm(m)[i]+rnorm(n)),
    crossed=sqrt(.3)*rnorm(m)[i]+sqrt(.2)*rnorm(q)[j]+sqrt(.5)*rnorm(n))
  transform29 <- function(v) switch(truth,norm=10+v,lnorm=exp(.55*v),
    gamma=qgamma(pnorm(v),shape=4),mixture=ifelse(v<0,1,5)+.6*((2*pnorm(v))%%1))
  x <- transform29(z)
  future <- transform29(rnorm(2048))
  stopifnot(all(x>0))
  run <- function(a,b,B) dsma_distribution_evidence(x,families=fs,
    participant=a,stimulus=b,B=B,folds=3,seed=seed)
  e <- run(I,J,39)
  row <- if(design=="iid") e else run(NULL,NULL,39)
  t <- e$table
  fits <- lapply(fs,function(f) DSMA:::fit_one(x,f))
  score <- vapply(fits,function(f) -mean(f$logp(future)),numeric(1))
  high <- if(k%%10==0) screen(run(I,J,199)) else NA_real_
  methods <- c(CF=code(unname(cf(x))),AIC=code(which.max(t$logLik)),
     CV=code(which.min(t$logloss)),DSMA=screen(e),Rows=screen(row),
     NoStability=choose(e,TRUE),Exact=choose(e,gap=0),Wide=choose(e,gap=.10))
  stopifnot(all(t$tested==n),all(is.finite(score)),all(t$family==fs))
  base <- data.frame(task,seed,design,truth,n,high,as.list(methods))
  save <- function(v,key) write.csv(data.frame(seed,value=v),paste0(seed,key,".csv"),row.names=FALSE)
  if(k%%50==0) {
    save(x,"train")
    save(future,"test")
  }
  cbind(base,as.data.frame(as.list(setNames(score,paste0("loss",1:3)))),
    as.data.frame(as.list(setNames(as.vector(as.matrix(t[c("KS","tail","valid","pass","logloss","logLik")])),
      paste0(rep(c("ks","tail","valid","pass","cv","ll"),each=3),1:3)))))
}
# Separate experiment on a common two-arm mean contrast.
contrast <- function(k) {
  seed <- 3900000+task*1000+k
  set.seed(seed)
  m <- if(k<=200) 12 else 24
  q <- m/2
  n <- m*q
  i <- rep(seq_len(m),each=q)
  j <- rep(seq_len(q),m)
  arm <- as.numeric(i>m/2)
  delta <- if(k%%2==0) .5 else 0
  y <- delta*arm+switch(design,iid=rnorm(n),cluster=sqrt(.5)*(rnorm(m)[i]+rnorm(n)),
    crossed=sqrt(.3)*rnorm(m)[i]+sqrt(.2)*rnorm(q)[j]*(2*arm-1)+sqrt(.5)*rnorm(n))
  int <- function(I,J) {
    idx <- DSMA:::indices28(y,I,J,199,seed)
    draws <- vapply(idx,function(s) mean(y[s][arm[s]==1])-mean(y[s][arm[s]==0]),numeric(1))
    ok <- is.finite(draws)
    stopifnot(sum(ok)>=160)
    unname(quantile(draws[ok],c(.025,.975)))
  }
  a <- int(NULL,NULL)
  b <- if(design=="iid") a else int(i,if(design=="crossed") j)
  w <- t.test(y[arm==1],y[arm==0])$conf.int
  data.frame(design,seed,n,delta,method=c("Rows","Design","Welch"),lo=c(a[1],b[1],w[1]),hi=c(a[2],b[2],w[2]))
}
write.csv(do.call(rbind,lapply(1:400,trial)),paste0("trial",task,".csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(1:400,contrast)),paste0("contrast",task,".csv"),row.names=FALSE)
cat("STUDY29",task,design,truth,"400 + 400\n")
print(sessionInfo())
