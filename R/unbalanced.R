cross_design <- function(y,person,item) {
  check_numeric(y,4)
  n <- length(y)
  incidence <- function(id) {
    g <- design_id(id,n)
    if(max(g)<2||max(g)>=n) stop("Two or more levels and replication required")
    outer(g,seq_len(max(g)),"==")*1
  }
  A <- incidence(person)
  B <- incidence(item)
  Z <- qr(cbind(A,B))
  if(Z$rank!=ncol(A)+ncol(B)-1||Z$rank>=n)
    stop("Require connected crossing and residual degrees of freedom")
  center <- y-mean(y)
  scale <- sqrt(mean(center^2))
  if(!is.finite(scale)||scale<=0) stop("Positive finite scale required")
  u <- center/scale
  rss <- sum(qr.resid(Z,u)^2)
  if(rss<=1e-12*n) stop("Residual variation too small")
  list(A=A,B=B,u=u,scale=scale,rss=rss,df=n-Z$rank)
}

dsma_unbalanced <- function(y,person,item) {
  d <- cross_design(y,person,item)
  n <- length(y)
  K <- tcrossprod(d$A)
  L <- tcrossprod(d$B)
  one <- rep(1,n)
  profile <- function(theta,details=FALSE,gradient=FALSE) {
    r <- expm1(theta)
    C <- chol(diag(n)+r[1]*K+r[2]*L)
    z <- forwardsolve(t(C),cbind(one,d$u))
    info <- sum(z[,1]^2)
    beta <- sum(z[,1]*z[,2])/info
    s <- sum((z[,2]-beta*z[,1])^2)/(n-1)
    if(gradient) {
      # Restricted score in whitened coordinates. Remove the intercept direction.
      w <- (z[,2]-beta*z[,1])/sqrt(s)
      return(exp(theta)*vapply(list(d$A,d$B),function(G) {
        U <- forwardsolve(t(C),G)
        sum(U^2)-sum(crossprod(U,z[,1])^2)/info-sum(crossprod(U,w)^2)
      },numeric(1)))
    }
    if(!details) return(2*sum(log(diag(C)))+log(info)+(n-1)*log(s))
    v <- c(r,1)*s*d$scale^2
    list(rows=data.frame(component=c("person","item","residual"),variance=v),
      estimate=mean(y)+beta*d$scale,se=d$scale*sqrt(s/info),
      boundary=any(r<1e-7),residual_df=d$df)
  }
  fits <- lapply(c(0,1.5),function(a) stats::optim(rep(a,2),profile,
    gr=function(theta) profile(theta,gradient=TRUE),method="L-BFGS-B",
    lower=c(0,0),upper=c(25,25),control=list(factr=100,pgtol=1e-8)))
  values <- vapply(fits,function(f) f$value,numeric(1))
  ok <- vapply(fits,function(f) f$convergence==0,logical(1))
  best <- which.min(values)
  tied <- which(ok & values<=min(values)+1e-10)
  if(length(tied)) best <- tied[which.min(values[tied])]
  opt <- fits[[best]]
  out <- profile(opt$par,TRUE)
  out$start_codes <- vapply(fits,function(f) f$convergence,numeric(1))
  out$convergence <- opt$convergence
  out$status <- if(out$boundary||opt$convergence!=0||any(opt$par>=24.99)) "review" else "ok"
  out
}

dsma_boundary <- function(y,person,item,level=.95) {
  risk_alpha(level)
  d <- cross_design(y,person,item)
  tail <- (1-level)/6
  limits <- function(df) c(stats::qchisq(tail,df,lower.tail=FALSE),stats::qchisq(tail,df))
  residual <- d$rss/limits(d$df)
  bounds <- function(A,B) {
    # Remove the nuisance factor, then diagonalize the remaining kernel.
    s <- svd(qr.resid(qr(B),A),nv=0)
    k <- seq_len(ncol(A)-1)
    lambda <- s$d[k]^2
    score <- drop(crossprod(s$u[,k,drop=FALSE],d$u))^2
    q <- limits(length(k))
    root <- function(e,target) {
      f <- function(x) sum(score/(e+x*lambda))-target
      if(f(0)<=0) return(0)
      stats::uniroot(f,c(0,2*sum(score/lambda)/target),tol=1e-11)$root
    }
    c(root(residual[2],q[1]),root(residual[1],q[2]))
  }
  R <- rbind(person=bounds(d$A,d$B),item=bounds(d$B,d$A),residual=residual)*d$scale^2
  list(rows=data.frame(component=rownames(R),low=R[,1],high=R[,2],
    includes_zero=R[,1]==0,row.names=NULL),level=level,residual_df=d$df,
    status=if(any(R[,1]==0)) "review" else "ok")
}
