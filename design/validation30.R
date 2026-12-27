library(DSMA)
task <- as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% 1:6)
dir.create("out")
fs <- c("norm","lnorm","gamma")
name <- c("normal","lognormal","gamma","contaminated","weibull","local_mix")[task]
transform30 <- function(z) switch(task,10+z,exp(.35*z),qgamma(pnorm(z),shape=9),
  exp(.35*z+.9*rbinom(length(z),1,.03)),qweibull(pnorm(z),shape=2),
  exp(.35*z+.35*rbinom(length(z),1,.5)))
trial <- function(k) {
  seed <- 3400000+10000*task+k
  set.seed(seed)
  mode <- 1+(k-1)%%3
  m <- if(k<=450) 12 else 24
  q <- m/2
  i <- rep(seq_len(m),each=q)
  j <- rep(seq_len(q),m)
  n <- length(i)
  a <- if(mode>1) i
  b <- if(mode==3) j
  z <- switch(mode,rnorm(n),sqrt(.5)*(rnorm(m)[i]+rnorm(n)),
    sqrt(.3)*rnorm(m)[i]+sqrt(.2)*rnorm(q)[j]+sqrt(.5)*rnorm(n))
  x <- transform30(z)
  y <- transform30(rnorm(2048))
  stopifnot(all(x>0))
  ev <- dsma_distribution_evidence(x,families=fs,participant=a,stimulus=b,B=99,folds=3,seed=seed)
  t <- ev$table
  decision <- function(g) {
    ev$limits[3] <- g
    d <- dsma_distribution_decision(ev)
    if(d$state=="insufficient") return(-1)
    sum(2^(which(d$table$retained)-1))
  }
  score <- vapply(fs,function(f) -mean(DSMA:::fit_one(x,f)$logp(y)),numeric(1))
  stopifnot(all(t$tested==n),all(is.finite(score)))
  if((k-1)%%74==0) {
    write.csv(data.frame(x),paste0("out/x",seed,".csv"),row.names=FALSE)
    write.csv(data.frame(y),paste0("out/y",seed,".csv"),row.names=FALSE)
  }
  data.frame(seed,task,name,mode,n,default=decision(.05),strict=decision(.02),wide=decision(.10),
    aic=2^(which.max(t$logLik)-1),as.list(setNames(score,paste0("loss",1:3))),
    as.list(setNames(as.vector(as.matrix(t[c("KS","tail","valid","pass","logloss","logLik")])),
       paste0(rep(c("ks","tail","valid","pass","cv","ll"),each=3),1:3))))
}
s <- do.call(rbind,parallel::mclapply(1:900,trial,mc.cores=3,mc.set.seed=FALSE))
stopifnot(nrow(s)==900)
write.csv(s,paste0("out/screen",task,".csv"),row.names=FALSE)
assign30 <- function(k) {
  set.seed(3500000+10000*task+k)
  y <- outer(rnorm(12),rnorm(8),"+")+matrix(rnorm(96),12)
  u <- matrix(runif(96),12)
  do.call(rbind,lapply(c(0,1),function(informative) {
    mask <- u<plogis(-.5+informative*.75*y)
    f <- dsma_matching(mask)
    g <- dsma_matching(mask,"greedy")
    data.frame(task,k,informative,full=mean(y),observed=mean(y[mask]),
      maximum=mean(y[as.matrix(f)]),greedy=mean(y[as.matrix(g)]),
      m=nrow(f),h=nrow(g),seen=sum(mask))
  }))
}
write.csv(do.call(rbind,lapply(1:500,assign30)),paste0("out/assignment",task,".csv"),row.names=FALSE)
cat("STUDY30",name,nrow(s),"\n")
print(sessionInfo())
