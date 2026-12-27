mask_plan <- function(mask) {
  stopifnot(is.matrix(mask),is.logical(mask),!anyNA(mask))
  ij <- which(mask,arr.ind=TRUE)
  i <- match(ij[,1],unique(ij[,1]))
  j <- match(ij[,2],unique(ij[,2]))
  n <- length(i)
  a <- tabulate(i)
  b <- tabulate(j)
  stopifnot(length(a)>=2,length(b)>=2,n<=1000)
  A <- outer(i,seq_along(a),"==")*1
  B <- outer(j,seq_along(b),"==")*1
  fit <- qr(cbind(A,B))
  stopifnot(n>fit$rank)
  take <- logical(n)
  for(k in order(a[i]+b[j],ij[,1],ij[,2])) {
    take[k] <- !(i[k]%in%i[take] || j[k]%in%j[take])
  }
  stopifnot(sum(take)>=2)
  list(i=i,j=j,n=n,a=a,b=b,A=A,B=B,fit=fit,take=take)
}

mask_batch <- function(p,y,level) {
  n <- p$n
  y0 <- sweep(y,2,colMeans(y))
  ss <- colSums(y0^2)
  e <- colSums(qr.resid(p$fit,y0)^2)/(n-p$fit$rank)
  u <- (ss-colSums(crossprod(p$B,y0)^2/p$b))/(n-length(p$b))-e
  w <- (ss-colSums(crossprod(p$A,y0)^2/p$a))/(n-length(p$a))-e
  va <- u*sum((p$a/n)^2)
  vb <- w*sum((p$b/n)^2)
  m <- sum(p$take)
  sub <- y[p$take,,drop=FALSE]
  raw <- va+vb+e/n
  v <- rbind(moment=raw,projected=pmax(va,0)+pmax(vb,0)+e/n,
             matched=colSums(sweep(sub,2,colMeans(sub))^2)/(m*(m-1)))
  valid <- is.finite(v)&v>0
  z <- stats::qnorm((1+level)/2)
  mult <- c(z,z,stats::qt((1+level)/2,m-1))
  list(mu=rbind(colMeans(y),colMeans(y),colMeans(sub)),v=v,valid=valid,
       half=mult*sqrt(ifelse(valid,v,NA_real_)),components=rbind(person=u,item=w,error=e))
}

dsma_mask_interval <- function(x,level=.95) {
  risk_alpha(level)
  stopifnot(is.matrix(x),is.numeric(x),!any(is.nan(x)),!any(is.infinite(x)))
  mask <- !is.na(x)
  p <- mask_plan(mask)
  f <- mask_batch(p,matrix(x[mask]),level)
  z <- f$mu[,1]
  d <- f$half[,1]
  tab <- data.frame(method=rownames(f$v),used=c(p$n,p$n,sum(p$take)),
    estimate=z,variance=f$v[,1],valid=f$valid[,1],low=z-d,high=z+d,row.names=NULL)
  list(intervals=tab,components=f$components[,1],
       matched=which(mask,arr.ind=TRUE)[p$take,,drop=FALSE])
}

dsma_mask_stress <- function(mask,sd=c(1,1,1),effect=.5,
                             law=c("normal","heavy_tail","skewed"),
                             B=1000L,level=.95,seed=1L,keep=FALSE) {
  risk_alpha(level)
  law <- match.arg(law)
  p <- mask_plan(mask)
  check_numeric(sd,3)
  check_numeric(effect,1)
  stopifnot(length(sd)==3,all(sd>=0),sum(sd)>0,length(effect)==1,
    is.logical(keep),length(keep)==1,!is.na(keep))
  restore <- design_seed(seed,B)
  on.exit(restore())
  stopifnot(B>=2,B*p$n<=2e7)
  draw <- switch(law,normal=stats::rnorm,
    heavy_tail=function(n) stats::rt(n,5)*sqrt(3/5),
    skewed=function(n) stats::rexp(n)-1)
  y <- sd[1]*matrix(draw(length(p$a)*B),ncol=B)[p$i,,drop=FALSE]+
       sd[2]*matrix(draw(length(p$b)*B),ncol=B)[p$j,,drop=FALSE]+
       sd[3]*matrix(draw(p$n*B),ncol=B)
  f <- mask_batch(p,y,level)
  k <- rowSums(f$valid)
  rate <- function(x) rowSums(x,na.rm=TRUE)/ifelse(k>0,k,NA_real_)
  cover <- rate(abs(f$mu)<=f$half)
  power <- rate(abs(f$mu+effect)>f$half)
  tab <- data.frame(method=rownames(f$v),used=c(p$n,p$n,sum(p$take)),
    law,B,seed,level,effect,person_sd=sd[1],item_sd=sd[2],error_sd=sd[3],
    valid=k,invalid=B-k,coverage=cover,type1=1-cover,power,
    coverage_mcse=sqrt(cover*(1-cover)/k),power_mcse=sqrt(power*(1-power)/k),
    width=rate(2*f$half),row.names=NULL)
  out <- list(summary=tab)
  if(keep) out$draws <- data.frame(mean=f$mu[1,],subset=f$mu[3,],t(f$v))
  out
}
