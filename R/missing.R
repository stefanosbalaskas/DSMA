dsma_missing <- function(y, bounds, stratum=NULL, probability=NULL,
                         delta=0, threshold=NULL) {
  if(!is.numeric(y)||!is.null(dim(y))||!any(is.finite(y))||
     any(is.infinite(y))||any(is.nan(y))) stop("Use finite observations and NA")
  check_numeric(bounds,2)
  check_numeric(delta,1)
  if(length(bounds)!=2 || bounds[1]>=bounds[2] ||
     any(y<bounds[1]|y>bounds[2],na.rm=TRUE)) stop("Invalid outcome bounds")
  n <- length(y)
  ok <- !is.na(y)
  if(is.null(stratum)) stratum <- rep(1,n)
  id <- design_id(stratum,n)
  count <- tabulate(id)
  obs <- tabulate(id[ok],nbins=length(count))
  if(any(obs==0)) stop("No observed outcomes in a stratum")
  mu <- as.numeric(rowsum(y[ok],id[ok]))/obs
  if(is.null(probability)) probability <- (obs/count)[id]
  check_numeric(probability,n)
  if(length(probability)!=n || any(probability<=0|probability>1) ||
     any(probability[!ok]==1)) stop("Invalid observation probabilities")
  w <- 1/probability[ok]
  if(!is.finite(sum(w))) stop("Unstable inverse weights")
  w <- w/sum(w)
  base <- sum(y[ok])/n
  frac <- (count-obs)/n
  curve <- function(d) base+sum(frac*pmin(bounds[2],pmax(bounds[1],mu+d)))
  limits <- base+sum(frac)*bounds
  tip <- NA_real_
  if(!is.null(threshold)) {
    check_numeric(threshold,1)
    if(length(threshold)!=1) stop("One threshold required")
    if(sum(frac)>0 && threshold>limits[1] && threshold<limits[2]) {
      knots <- sort(unique(c(bounds[1]-mu[frac>0],bounds[2]-mu[frac>0])))
      values <- vapply(knots,curve,numeric(1))
      j <- which(values>=threshold)[1]
      tip <- knots[j-1]+(knots[j]-knots[j-1])*
        (threshold-values[j-1])/(values[j]-values[j-1])
    }
  }
  grid <- sort(unique(c(delta,0)))
  structure(list(observed=mean(y[ok]),mar=curve(0),ipw=sum(w*y[ok]),
    effective_n=1/sum(w^2),max_weight=max(w),bounds=limits,
    patterns=data.frame(stratum=unique(stratum),n=count,observed=obs,mean=mu),
    sensitivity=data.frame(delta=grid,estimate=vapply(grid,curve,numeric(1))),
    threshold=threshold,tipping_delta=tip),class="dsma_missing")
}

plot.dsma_missing <- function(x,...) {
  d <- x$sensitivity
  graphics::plot(d$delta,d$estimate,type="b",col="#00776C",pch=16,
    ylim=range(c(x$bounds,x$threshold,d$estimate)),
    xlab="Shift in missing-outcome mean",ylab="Population mean",...)
  graphics::abline(h=x$bounds,lty=3)
  if(!is.null(x$threshold)) graphics::abline(h=x$threshold,col="#A54320",lty=2)
  if(is.finite(x$tipping_delta)) graphics::abline(v=x$tipping_delta,lty=2)
}

dsma_pool <- function(completed, analyse=function(x)
  c(mean(x),stats::var(x)/length(x)),level=0.95) {
  if(!is.list(completed)||is.data.frame(completed)||length(completed)<2)
    stop("Supply at least two completed datasets in a list")
  if(!is.numeric(level)||length(level)!=1||!is.finite(level)||level<=0||level>=1)
    stop("Invalid confidence level")
  z <- vapply(completed,function(d) {
    a <- analyse(d)
    check_numeric(a,2)
    if(length(a)!=2||a[2]<0) stop("Return estimate and nonnegative variance")
    unname(a)
  },numeric(2))
  m <- ncol(z)
  q <- mean(z[1,])
  u <- mean(z[2,])
  b <- stats::var(z[1,])
  extra <- (1+1/m)*b
  df <- if(extra==0) Inf else (m-1)*(1+u/extra)^2
  se <- sqrt(u+extra)
  list(estimate=q,within=u,between=b,total=u+extra,se=se,df=df,
       interval=q+c(-1,1)*stats::qt((1+level)/2,df)*se,individual=z)
}

dsma_interval <- function(left,right,dist=c("weibull","exponential","lognormal")) {
  dist <- match.arg(dist)
  for(z in list(left,right)) if(!is.numeric(z)||!is.null(dim(z))||
    any(is.infinite(z)|is.nan(z))||any(z<=0,na.rm=TRUE)) stop("Use positive limits or NA")
  if(length(left)<3||length(left)!=length(right)||any(is.na(left)&is.na(right))||
     any(left>right,na.rm=TRUE)||sum(!is.na(right))<2 ||
     sum(!is.na(left))<1) stop("Invalid or uninformative intervals")
  fit <- withCallingHandlers(survival::survreg(
    survival::Surv(left,right,type="interval2")~1,dist=dist),
    warning=function(w) stop(conditionMessage(w)))
  checked_interval(fit)
}

checked_interval <- function(fit) {
  if(!is.null(fit$fail)||!all(is.finite(c(stats::coef(fit),fit$scale,fit$var)))||
    fit$scale<=0||any(diag(fit$var)<=0)) stop("Unstable interval fit")
  fit
}

dsma_cif <- function(time,cause) {
  check_numeric(time,1)
  check_numeric(cause,length(time))
  if(length(time)!=length(cause)||any(time<0)||any(cause<0|cause!=floor(cause))||
     !any(cause>0)) stop("Require nonnegative times and event codes")
  t <- sort(unique(time))
  k <- sort(unique(cause[cause>0]))
  h <- match(time,t)
  risk <- rev(cumsum(rev(tabulate(h,nbins=length(t)))))
  events <- matrix(vapply(k,function(j) tabulate(h[cause==j],nbins=length(t)),
                           integer(length(t))),nrow=length(t))
  surv <- cumprod(1-rowSums(events)/risk)
  inc <- events*(c(1,surv[-length(surv)])/risk)
  for(j in seq_along(k)) inc[,j] <- cumsum(inc[,j])
  colnames(inc) <- paste0("cause_",k)
  data.frame(time=t,risk=risk,survival=surv,inc)
}
