dsma_robust <- function(x, trim=1L) {
  check_numeric(x,4)
  n <- length(x)
  if(!is.numeric(trim) || length(trim)!=1L || !is.finite(trim) ||
     trim<0 || trim!=floor(trim) || 4+2*trim>n) stop("Need n >= 4 + 2 * trim.")
  y <- sort(x)
  moment <- function(t) {
    ans <- vapply(1:4,function(r) {
      m <- r+2*t
      sum(vapply(0:(r-1),function(j) {
        h <- r+t-j
        i <- h:(n-m+h)
        w <- exp(lchoose(i-1,h-1)+lchoose(n-i,m-h)-lchoose(n,m))
        (-1)^j*choose(r-1,j)*sum(w*y[i])
      },numeric(1)))/r
    },numeric(1))
    if(y[1]==y[n]) ans <- c(y[1],0,0,0)
    names(ans) <- paste0("L",1:4)
    c(ans,stats::setNames(if(ans[2]>0) unname(ans[3:4]/ans[2]) else
      c(NA_real_,NA_real_),c("tau3","tau4")))
  }
  list(ordinary=moment(0),trimmed=moment(trim),trim=trim,
       medcouple=if(y[1]==y[n]) NA_real_ else robustbase::mc(y))
}

fit_one <- function(x,f) {
  m <- mean(x)
  if(length(unique(x))<2) stop("Degenerate sample")
  if(f %in% c("gamma","lnorm","exp","weibull") && any(x<=0))
    stop("Requires positive observations")
  pars <- switch(f,
    norm=list(mean=m,sd=sqrt(mean((x-m)^2))),
    lnorm={z <- log(x); list(meanlog=mean(z),sdlog=sqrt(mean((z-mean(z))^2)))},
    exp=list(rate=1/m),
    gamma={
      gap <- log(m)-mean(log(x))
      a <- stats::uniroot(function(a) log(a)-digamma(a)-gap,
        c(1e-8,1e9),tol=1e-11)$root
      list(shape=a,rate=a/m)
    },
    weibull={
      z <- log(x)
      a <- stats::uniroot(function(a) {
        w <- exp(a*(z-max(z)))
        1/a+mean(z)-sum(w*z)/sum(w)
      },c(1e-7,1e7),tol=1e-10)$root
      list(shape=a,scale=exp(max(z)+log(mean(exp(a*(z-max(z)))))/a))
    },
    pois=list(lambda=m),
    geom=list(prob=1/(1+m)),
    nbinom={
      if(mean((x-m)^2)<=m) stop("No interior negative-binomial dispersion estimate")
      z <- stats::optimize(function(u) -sum(stats::dnbinom(x,size=exp(u),mu=m,log=TRUE)),
        c(-16,18),tol=1e-9)
      dispersion_fit(z$minimum,m)
    })
  if(any(!is.finite(unlist(pars)))) stop("Nonfinite parameters")
  call_dist <- function(prefix,...) do.call(getExportedValue("stats",paste0(prefix,f)),
    c(list(...),pars))
  logp <- function(y) call_dist("d",y,log=TRUE)
  ll <- sum(logp(x))
  if(!is.finite(ll)) stop("Nonfinite likelihood")
  y <- sort(unique(x))
  n <- length(x)
  count <- tabulate(match(x,y))
  right <- cumsum(count)/n
  left <- right-count/n
  F1 <- call_dist("p",y)
  F0 <- if(f %in% c("pois","geom","nbinom")) call_dist("p",y-1) else F1
  list(parameters=pars,ll=ll,ks=max(abs(right-F1),abs(left-F0)),logp=logp,
       sim=function() call_dist("r",n),q=function(p) call_dist("q",p))
}

dsma_fit <- function(x, type=c("continuous","count"), families=NULL,
                     B=199L, folds=5L, seed=1L, alpha=0.05) {
  check_numeric(x,8)
  type <- match.arg(type)
  n <- length(x)
  if(type=="count" && any(x<0 | x!=floor(x))) stop("Counts must be nonnegative integers.")
  allowed <- if(type=="count") c("pois","geom","nbinom") else
    c("norm","lnorm","exp","gamma","weibull")
  if(is.null(families)) families <- allowed
  if(!length(families) || !is.character(families) || anyDuplicated(families) ||
     !all(families %in% allowed)) stop("Invalid family set for this measurement type.")
  for(a in list(B,folds,seed)) if(!is.numeric(a)||length(a)!=1L||!is.finite(a)||
    a<0||a!=floor(a)||a>.Machine$integer.max) stop("Invalid integer control.")
  if(B<1 || folds<2 || folds>n || !is.numeric(alpha) || length(alpha)!=1L ||
     !is.finite(alpha) || alpha<=0 || alpha>=1) stop("Invalid fitting controls.")
  had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had) old <- get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
    rm(list=".Random.seed",envir=.GlobalEnv))
  set.seed(seed)
  fold <- sample(rep_len(seq_len(folds),n))
  details <- list()
  rows <- lapply(families,function(f) {
    r <- data.frame(family=f,logLik=NA_real_,AIC=NA_real_,AICc=NA_real_,
       BIC=NA_real_,KS=NA_real_,valid=0L,p=NA_real_,holm=NA_real_,
       cv_logloss=NA_real_,status="ok")
    fit <- tryCatch(fit_one(x,f),error=identity)
    if(inherits(fit,"error")) {
      r$status <- conditionMessage(fit)
      return(r)
    }
    k <- length(fit$parameters)
    r$logLik <- fit$ll
    r$AIC <- 2*k-2*fit$ll
    r$AICc <- r$AIC+2*k*(k+1)/(n-k-1)
    r$BIC <- log(n)*k-2*fit$ll
    r$KS <- fit$ks
    loss <- rep(NA_real_,n)
    for(j in seq_len(folds)) {
      test <- fold==j
      loss[test] <- tryCatch(-fit_one(x[!test],f)$logp(x[test]),error=function(e) NA_real_)
    }
    if(all(is.finite(loss))) r$cv_logloss <- mean(loss) else r$status <- "CV incomplete"
    set.seed(as.integer((as.double(seed)+match(f,allowed))%%2147483647))
    boot <- replicate(B,tryCatch(fit_one(fit$sim(),f)$ks,error=function(e) NA_real_))
    r$valid <- sum(is.finite(boot))
    if(r$valid==B) r$p <- (1+sum(boot>=fit$ks))/(B+1) else
      r$status <- paste(r$status,"bootstrap incomplete",sep=" / ")
    details[[f]] <<- list(parameters=fit$parameters,loss=loss,bootstrap=boot,
                           theoretical=fit$q(stats::ppoints(n)))
    r
  })
  tab <- do.call(rbind,rows)
  tab$holm <- stats::p.adjust(tab$p,"holm",n=length(families))
  tab$flag <- tab$holm<=alpha
  structure(list(table=tab,details=details,observed=sort(x),fold=fold,
                 type=type,B=B,seed=seed,alpha=alpha),class="dsma_fit")
}

plot.dsma_fit <- function(x, family=names(x$details)[1], ...) {
  if(length(family)!=1 || !family %in% names(x$details)) stop("Select a fitted family.")
  q <- x$details[[family]]$theoretical
  graphics::plot(q,x$observed,pch=16,cex=.75,col="#00776C99",
    xlab=paste(family,"theoretical quantiles"),ylab="Observed quantiles",...)
  graphics::abline(0,1,lty=2,col="#B74424",lwd=1.5)
}

dispersion_fit <- function(log_size,m) {
  if(log_size < -15.99 || log_size>17.99) stop("Dispersion boundary")
  list(size=exp(log_size),mu=m)
}
