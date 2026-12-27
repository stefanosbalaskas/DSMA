crossed_stats <- function(x) {
  nr <- nrow(x)
  nc <- ncol(x)
  mu <- mean(x)
  r <- rowMeans(x)-mu
  s <- colMeans(x)-mu
  e <- sweep(x-mu-r,2,s,"-")
  add <- sum(r^2)/(nr*(nr-1))+sum(s^2)/(nc*(nc-1))
  v <- c(sum((x-mu)^2)/(nr*nc*(nr*nc-1)),
         add-sum(e^2)/((nr-1)*(nc-1)*nr*nc),add)
  c(mu,v)
}

cross_critical <- function(nr,nc,level) {
  z <- stats::qnorm((1+level)/2)
  c(z,z,stats::qt((1+level)/2,min(nr,nc)-1))
}

dsma_cross_interval <- function(x,level=.95) {
  risk_alpha(level)
  stopifnot(is.matrix(x),is.numeric(x),all(dim(x)>=2),all(is.finite(x)))
  a <- crossed_stats(x)
  critical <- cross_critical(nrow(x),ncol(x),level)
  v <- a[-1]
  valid <- is.finite(v)&v>0
  half <- critical*sqrt(ifelse(valid,v,NA_real_))
  data.frame(method=c("iid","crossed","additive_t"),estimate=a[1],
    variance=v,valid,low=a[1]-half,high=a[1]+half)
}

dsma_stress <- function(persons=20L,items=12L,sd=c(1,1,1),effect=.5,
                        law=c("normal","heavy_tail","skewed","heterogeneous"),
                        B=1000L,level=.95,seed=1L,keep=FALSE) {
  law <- match.arg(law)
  risk_alpha(level)
  restore <- design_seed(seed,B)
  on.exit(restore())
  check_numeric(sd,3)
  check_numeric(effect,1)
  for(n in list(persons,items)) {
    check_numeric(n,1)
    stopifnot(length(n)==1,n>=2,n==floor(n))
  }
  stopifnot(length(sd)==3,all(sd>=0),sum(sd)>0,length(effect)==1,
    B>=2,is.logical(keep),length(keep)==1,!is.na(keep))
  draw <- switch(law,normal=stats::rnorm,
    heavy_tail=function(n) stats::rt(n,df=5)*sqrt(3/5),
    skewed=function(n) stats::rexp(n)-1,heterogeneous=stats::rnorm)
  scale <- rep(1,persons)
  if(law=="heterogeneous") {
    scale <- seq(.25,1.75,length.out=persons)
    scale <- scale/sqrt(mean(scale^2))
  }
  sim <- replicate(B,{
    u <- sd[1]*draw(persons)
    w <- sd[2]*draw(items)
    x <- matrix(sd[3]*draw(persons*items),persons,items)*scale+u
    crossed_stats(sweep(x,2,w,"+"))
  })
  critical <- cross_critical(persons,items,level)
  methods <- c("iid","crossed","additive_t")
  mu <- sim[1,]
  rows <- lapply(1:3,function(j) {
    v <- sim[j+1,]
    valid <- is.finite(v)&v>0
    k <- sum(valid)
    half <- critical[j]*sqrt(v[valid])
    rate <- function(x) if(length(x)) mean(x) else NA_real_
    alpha <- rate(abs(mu[valid])>half)
    power <- rate(abs(mu[valid]+effect)>half)
    data.frame(persons,items,law,method=methods[j],B,seed,level,effect,
      person_sd=sd[1],item_sd=sd[2],residual_sd=sd[3],
      valid=k,invalid=B-k,type1=alpha,coverage=1-alpha,power,
      type1_mcse=sqrt(alpha*(1-alpha)/k),power_mcse=sqrt(power*(1-power)/k),
      width=rate(2*half),bias=mean(mu),empirical_sd=stats::sd(mu))
  })
  out <- list(summary=do.call(rbind,rows))
  if(keep) out$draws <- data.frame(estimate=mu,iid=sim[2,],crossed=sim[3,],additive_t=sim[4,])
  out
}
