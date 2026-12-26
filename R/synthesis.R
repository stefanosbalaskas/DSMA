dsma_meta <- function(estimate,se,labels=seq_along(estimate),method=c("REML","fixed"),level=.95) {
  method <- match.arg(method)
  risk_alpha(level)
  check_numeric(estimate,3)
  check_numeric(se,3)
  k <- length(estimate)
  stopifnot(length(se)==k,all(se>0),length(labels)==k,!anyDuplicated(labels),!anyNA(labels))
  v <- se^2
  loss <- function(tau) {
    w <- 1/(v+tau)
    sum(log(v+tau))+log(sum(w))+sum(w*(estimate-stats::weighted.mean(estimate,w))^2)
  }
  tau <- 0
  if(method=="REML") {
    top <- max(v)+sum((estimate-mean(estimate))^2)
    fit <- stats::optimize(function(u) loss(u*top),c(0,1),tol=1e-12)
    if(fit$objective<loss(0)) tau <- fit$minimum*top
  }
  w <- 1/(v+tau)
  mu <- stats::weighted.mean(estimate,w)
  Q <- sum((estimate-stats::weighted.mean(estimate,1/v))^2/v)
  z <- stats::qnorm((1+level)/2)
  s <- 1/sqrt(sum(w))
  rows <- data.frame(label=c(as.character(labels),"Pooled"),estimate=c(estimate,mu),
    se=c(se,s),weight=c(w/sum(w),NA_real_))
  rows$low <- rows$estimate-z*rows$se
  rows$high <- rows$estimate+z*rows$se
  tab <- list(intervals=rows,summary=data.frame(method,k,estimate=mu,se=s,tau2=tau,
    Q,p=stats::pchisq(Q,k-1,lower.tail=FALSE),I2=100*max(0,1-(k-1)/Q)))
  diagnostic_flow("dsma_meta",list(estimate=estimate,se=se,labels=labels,method=method,level=level),
    rows[seq_len(k),],tab,c("forest","funnel"),
    "Independent comparable effects assumed. Normal limits condition on fitted heterogeneity. Funnel asymmetry has several possible causes.")
}

dsma_bayesian <- function(estimate,se,prior_mean=0,prior_sd=1,margin=0,level=.95) {
  risk_alpha(level)
  for(x in list(estimate,se,prior_mean,prior_sd,margin)) check_numeric(x,1)
  stopifnot(length(estimate)==1,length(se)==1,length(prior_mean)==1,length(margin)==1,
    all(prior_sd>0),se>0,margin>=0,!anyDuplicated(prior_sd))
  v <- 1/(1/se^2+1/prior_sd^2)
  m <- v*(estimate/se^2+prior_mean/prior_sd^2)
  s <- sqrt(v)
  z <- stats::qnorm((1+level)/2)
  d <- data.frame(label=paste("Prior SD",prior_sd),prior_sd,estimate=m,sd=s,
    low=m-z*s,high=m+z*s,above=stats::pnorm(margin,m,s,lower.tail=FALSE),
    inside=stats::pnorm(margin,m,s)-stats::pnorm(-margin,m,s),
    predictive_low=m-z*sqrt(v+se^2),predictive_high=m+z*sqrt(v+se^2),
    log_BF10=stats::dnorm(estimate,prior_mean,sqrt(prior_sd^2+se^2),log=TRUE)-
             stats::dnorm(estimate,0,se,log=TRUE))
  diagnostic_flow("dsma_bayesian",list(estimate=estimate,se=se,prior_mean=prior_mean,
    prior_sd=prior_sd,margin=margin,level=level),data.frame(estimate,se),list(intervals=d),
    c("forest","posterior_probability"),
    "Normal likelihood with known standard error. Prediction assumes the same precision. Log Bayes factors compare each prior to a point null at zero.")
}

dsma_equivalence <- function(data,outcome,group,margin,design="independent",id=NULL,
                             alternative=c("equivalent","higher","lower"),alpha=.05) {
  alternative <- match.arg(alternative)
  risk_alpha(alpha)
  stopifnot(alpha<.5,length(margin)==1,is.finite(margin),margin>0)
  a <- dsma_compare(data,outcome,group,design,id,1-2*alpha,margin)
  r <- a$tables$intervals
  stopifnot(nrow(r)==1)
  left <- stats::pt((r$estimate+margin)/r$se,r$df,lower.tail=FALSE)
  right <- stats::pt((r$estimate-margin)/r$se,r$df)
  p <- switch(alternative,equivalent=max(left,right),higher=left,lower=right)
  a$tables$test <- data.frame(alternative,margin,alpha,left,right,p,supported=p<alpha)
  a$register <- data.frame(step=names(a$tables),status="computed")
  a$constructor <- "dsma_equivalence"
  a$inputs <- list(data=data,outcome=outcome,group=group,margin=margin,design=design,
    id=id,alternative=alternative,alpha=alpha)
  a$plots <- "forest"
  a$warnings <- a$limitations <- "Second group minus first. Higher and lower denote the favorable direction for noninferiority. Use the test table for the requested decision."
  a
}

dsma_multiverse_analysis <- function(data,outcome,term,optional,required=character(),
                                      margin=0,level=.95) {
  k <- length(optional)
  stopifnot(k>=1,k<=10,is.character(optional),!anyDuplicated(c(term,required,optional)))
  mask <- sapply(seq_len(k),function(j) as.logical(bitwAnd(0:(2^k-1),2^(j-1))))
  colnames(mask) <- optional
  models <- lapply(seq_len(nrow(mask)),function(i) c(term,required,optional[mask[i,]]))
  names(models) <- paste0("M",seq_along(models))
  a <- dsma_sensitivity(data,outcome,term,models,margin,level)
  a$tables$specifications <- data.frame(model=names(models),mask)
  a$register <- data.frame(step=names(a$tables),status="computed")
  a$constructor <- "dsma_multiverse_analysis"
  a$inputs <- list(data=data,outcome=outcome,term=term,optional=optional,required=required,
    margin=margin,level=level)
  a$plots <- c("specification_curve","decisions","forest")
  a
}
