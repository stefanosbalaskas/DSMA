crossed_ms <- function(y) {
  if(!is.matrix(y)||!is.numeric(y)||any(!is.finite(y))||min(dim(y))<2)
    stop("Supply a finite complete person by item matrix")
  p <- nrow(y)
  i <- ncol(y)
  r <- rowMeans(y)
  s <- colMeans(y)
  e <- sweep(y-r,2,s-mean(y))
  ms <- c(person=i*stats::var(r),item=p*stats::var(s),
          residual=sum(e^2)/((p-1)*(i-1)))
  if(any(!is.finite(ms))||ms[3]<=0) stop("Residual variation required")
  list(ms=ms,df=c(p-1,i-1,(p-1)*(i-1)),scale=c(i,p,1))
}

dsma_small <- function(y,level=.95) {
  risk_alpha(level)
  d <- crossed_ms(y)
  a <- d$ms/length(y)
  variance <- unname(a[1]+a[2]-a[3])
  estimate <- mean(y)
  if(variance<=0) return(data.frame(estimate,variance,df=NA_real_,
    low=NA_real_,high=NA_real_,status="nonpositive"))
  df <- variance^2/sum(a^2/d$df)
  radius <- stats::qt((1+level)/2,df)*sqrt(variance)
  data.frame(estimate,variance,df,low=estimate-radius,high=estimate+radius,
    status=if(df<2||!is.finite(radius)) "review" else "ok")
}

# Pool any mean squares that are smaller than the fitted residual variance.
crossed_fit <- function(ms,df) {
  ord <- order(ms[1:2])
  e <- ms[3]
  weight <- df[3]
  for(j in ord) if(ms[j]<e) {
    e <- (e*weight+ms[j]*df[j])/(weight+df[j])
    weight <- weight+df[j]
  }
  unname(c(pmax(ms[1:2],e),e))
}

dsma_vc <- function(y,B=999L,level=.95,seed=1L) {
  risk_alpha(level)
  restore <- design_seed(seed,B)
  on.exit(restore())
  if(B<2) stop("At least two bootstrap draws required")
  a <- crossed_ms(y)
  ms <- a$ms
  df <- a$df
  mu <- crossed_fit(ms,df)
  component <- function(v) (v-c(v[3],v[3],0))/a$scale
  estimate <- component(mu)
  draws <- replicate(B,component(crossed_fit(mu*stats::rchisq(3,df)/df,df)))
  boot <- t(apply(draws,1,stats::quantile,probs=c((1-level)/2,(1+level)/2),
    names=FALSE))
  # Twice the restricted log likelihood loss, relative to the optimum.
  loss <- function(v) sum(df*(log(v/mu)+ms*(1/v-1/mu)))
  cutoff <- stats::qchisq(level,1)
  profile <- function(j,x) {
    score <- function(e) {
      v <- c(pmax(ms[1:2],e),e)
      if(j<3) v[j] <- e+x*a$scale[j]
      loss(v)
    }
    if(j==3) return(if(x==0) Inf else score(x))
    stats::optimize(function(u) score(exp(u)),
      c(log(ms[3]*df[3]/sum(df))-1,log(max(ms))+1),tol=1e-10)$objective
  }
  rows <- do.call(rbind,lapply(1:3,function(j) {
    f <- function(x) profile(j,x)-cutoff
    unit <- max(mu)/a$scale[j]
    tol <- unit*1e-9
    lo <- if(j<3&&f(0)<=0) 0 else
      stats::uniroot(f,c(0,estimate[j]),tol=tol)$root
    hi <- stats::uniroot(f,c(estimate[j],estimate[j]+unit),
      extendInt="upX",tol=tol)$root
    data.frame(component=names(ms)[j],estimate=estimate[j],profile_low=lo,
      profile_high=hi,bootstrap_low=boot[j,1],bootstrap_high=boot[j,2],
      boundary_rate=mean(draws[j,]==0),includes_zero=lo==0)
  }))
  list(rows=rows,level=level,seed=seed,B=B,mean_squares=ms,
    status=if(any(rows$includes_zero)) "review" else "ok")
}

dsma_identify <- function(x,tolerance=1e-6) {
  risk_alpha(tolerance)
  G <- x$gram
  if(!is.matrix(G)||!is.numeric(G)||any(!is.finite(G))||
     !isSymmetric(G)||any(diag(G)<=0)) stop("Expected a positive-diagonal Gram matrix")
  z <- eigen(stats::cov2cor(G),symmetric=TRUE)
  r <- z$values/max(z$values)
  if(min(r)< -1e-8) stop("Indefinite Gram matrix")
  v <- z$vectors[,length(r)]
  list(rows=data.frame(component=if(is.null(colnames(G))) seq_along(r) else colnames(G),
    weakest_loading=v*sign(v[which.max(abs(v))])),
    relative_spectrum=r,effective_rank=sum(r>tolerance),
    status=if(any(r<=tolerance)) "weak" else "ok")
}
