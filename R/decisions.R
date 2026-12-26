dsma_risk_bounds <- function(control,treated,d=c(-2,2),k=c(-2,2)) {
  for(v in list(d,k)) {
    check_numeric(v,2)
    if(length(v)!=2||v[1]>v[2]) stop("Supply ordered shift limits")
  }
  arm <- function(z) {
    check_numeric(z,5)
    if(length(z)!=5||any(z<0|z!=floor(z))||!is.finite(sum(z))||sum(z)==0)
      stop("Expected five nonnegative counts with a positive total")
    p <- unname(z/sum(z))
    full <- c(p[1],sum(p[c(1,3,5)]))
    if(p[1]+p[2]==0) return(c(full,NA_real_,NA_real_))
    q <- p[1]/(p[1]+p[2])
    r <- p[1]+p[3]*stats::plogis(stats::qlogis(q)+d)
    f <- r+p[5]*stats::plogis(stats::qlogis(pmin(1,r/sum(p[1:4])))+k)
    c(full,f)
  }
  a <- arm(control)
  b <- arm(treated)
  out <- rbind(a,b,b-a[c(2,1,4,3)])
  colnames(out) <- c("lower","upper","restricted_lower","restricted_upper")
  data.frame(target=c("control","treated","difference"),out,row.names=NULL)
}

dsma_cumulative <- function(observed,N,categories,alpha=.05,strata=1L) {
  check_numeric(observed,1)
  check_numeric(categories,1)
  check_numeric(strata,1)
  if(length(categories)!=1||categories<2||categories!=floor(categories)||
     any(observed<1|observed>categories|observed!=floor(observed))||
     length(strata)!=1||strata<1||strata!=floor(strata)) stop("Check ordinal design")
  paths <- lapply(seq_len(categories-1),function(j)
    dsma_sequence(as.numeric(observed<=j),N,alpha,targets=strata*(categories-1)))
  do.call(rbind,lapply(seq_along(observed),function(t) {
    hits <- vapply(paths,function(x) x$successes[t],numeric(1))
    lo <- hits+cummax(vapply(paths,function(x) x$lower[t],numeric(1))-hits)
    hi <- hits+rev(cummin(rev(vapply(paths,function(x) x$upper[t],numeric(1))-hits)))
    if(anyNA(lo)||anyNA(hi)||any(lo>hi)) lo[] <- hi[] <- NA_real_
    data.frame(t=t,cut=seq_along(hits),observed=hits,lower=lo,upper=hi)
  }))
}

dsma_selective <- function(confidence,error,thresholds,risk=.1,delta=.05) {
  risk_alpha(risk)
  risk_alpha(delta)
  check_numeric(confidence,1)
  check_numeric(error,length(confidence))
  check_numeric(thresholds,1)
  if(length(error)!=length(confidence)||any(!error %in% 0:1)||
     any(c(confidence,thresholds)<0|c(confidence,thresholds)>1)||
     anyDuplicated(thresholds)) stop("Check scores, error indicators and distinct thresholds")
  tail <- delta/length(thresholds)
  rows <- do.call(rbind,lapply(sort(thresholds),function(t) {
    take <- confidence>=t
    n <- sum(take)
    e <- sum(error[take])
    upper <- if(e==n) 1 else stats::qbeta(tail,e+1,n-e,lower.tail=FALSE)
    data.frame(threshold=t,accepted=n,acceptance=mean(take),errors=e,
      empirical=if(n) e/n else NA_real_,upper=upper,certified=n>0&&upper<=risk)
  }))
  eligible <- which(rows$certified)
  list(rows=rows,threshold=if(length(eligible)) rows$threshold[eligible[1]] else NA_real_,
    risk=risk,delta=delta,minimum_zero_error=ceiling(log(tail)/log1p(-risk)))
}

dsma_loads <- function(loss,person,item,item2=NULL,weights=NULL,alpha=.05) {
  risk_alpha(alpha)
  check_numeric(loss,1)
  n <- length(loss)
  p <- design_id(person,n)
  design_id(item,n)
  if(!is.null(item2)) design_id(item2,n)
  if(is.null(weights)) weights <- rep(1,n)
  check_numeric(weights,n)
  if(length(weights)!=n||any(weights<0)||sum(weights)<=0||
     !is.finite(sum(weights))||any(loss<0|loss>1)) stop("Check losses and weights")
  w <- weights/sum(weights)
  a <- as.character(item)
  b <- if(is.null(item2)) a else as.character(item2)
  extra <- b!=a
  loads <- list(person=as.numeric(rowsum(w,p)),
    item=as.numeric(rowsum(c(w,w[extra]),c(a,b[extra]))),row=w)
  rows <- do.call(rbind,lapply(names(loads),function(k) {
    v <- loads[[k]]
    data.frame(source=k,units=length(v),maximum=max(v),squares=sum(v^2))
  }))
  proxy <- sum(rows$squares)
  radius <- sqrt(proxy*(log(2)-log(alpha))/2)
  mu <- sum(w*loss)
  list(estimate=mu,lower=max(0,mu-radius),upper=min(1,mu+radius),proxy=proxy,rows=rows)
}
