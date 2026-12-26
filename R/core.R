check_numeric <- function(x, n) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x)<n || any(!is.finite(x)))
    stop("Supply a finite numeric vector of sufficient length.")
}
dsma_shape <- function(x) {
  check_numeric(x, 4)
  z <- x - mean(x)
  if (max(abs(z)) == 0 || any(!is.finite(z))) stop("Undefined standardized moments.")
  z <- z/max(abs(z))
  z <- z/sqrt(mean(z^2))
  q <- stats::quantile(x, c(.25,.5,.75), names=FALSE, type=7)
  b <- if(q[3]>q[1]) ((q[3]-q[2])-(q[2]-q[1]))/(q[3]-q[1]) else NA_real_
  structure(list(n=length(x), skew=mean(z^3), kurtosis=mean(z^4),
                 bowley=b, zero_iqr=q[3]==q[1]), class="dsma_shape")
}
plot.dsma_shape <- function(x, ...) {
  s <- x$skew^2
  graphics::plot(s,x$kurtosis,xlim=c(0,max(1,s*1.1)),
    ylim=c(1,max(4,x$kurtosis*1.1)),xlab="Squared skewness",
    ylab="Pearson kurtosis",pch=19,...)
  graphics::abline(1,1,lty=3)
  graphics::abline(3,1.5,lty=2)
  graphics::points(0,3,pch=4)
}
dsma_gain <- function(gain, person, item, item2=NULL, target=c("row","person")) {
  target <- match.arg(target)
  check_numeric(gain,2)
  n <- length(gain)
  ids <- list(person,item)
  if (!is.null(item2)) ids[[3]] <- item2
  for (x in ids) if (!is.atomic(x) || !is.null(dim(x)) || length(x)!=n ||
      anyNA(x) || any(!nzchar(trimws(as.character(x))))) stop("Invalid IDs.")
  p <- match(person,unique(person))
  pool <- unique(c(as.character(item),as.character(item2)))
  a <- match(as.character(item),pool)
  if(length(unique(p))<2 || length(pool)<2) stop("Insufficient identities.")
  w <- if(target=="row") rep(1/n,n) else 1/(length(unique(p))*tabulate(p)[p])
  m <- sum(w*gain)
  u <- w*(gain-m)
  ss <- function(k,x=u) sum(rowsum(x,k,reorder=FALSE)^2)
  if(is.null(item2)) {
    v <- ss(p)+ss(a)-ss(paste(p,a))
  } else {
    b <- match(as.character(item2),pool)
    if(any(a==b)) stop("Two distinct items required.")
    pair <- paste(pmin(a,b),pmax(a,b))
    v <- ss(p)+ss(c(a,b),c(u,u))-ss(paste(c(p,p),c(a,b)),c(u,u))-
      ss(pair)+ss(paste(p,pair))
  }
  if(!is.finite(v)) stop("Nonfinite variance.")
  list(target=target,n=n,persons=length(unique(p)),items=length(pool),
       estimate=m,iid_variance=sum(u^2),union_variance=v,
       status=if(v<0) "invalid_negative" else if(v==0) "boundary" else "approximate")
}
