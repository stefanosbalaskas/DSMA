design_id <- function(x,n) {
  if(!is.atomic(x)||!is.null(dim(x))||length(x)!=n||anyNA(x)||
     any(!nzchar(trimws(as.character(x))))) stop("Invalid identity vector")
  match(x,unique(x))
}
design_seed <- function(seed,B) {
  for(v in list(seed,B)) if(!is.numeric(v)||length(v)!=1||!is.finite(v)||
    v!=floor(v)||v<0||v>.Machine$integer.max) stop("Invalid control")
  if(B<1) stop("Positive replicate count required")
  old <- get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  set.seed(seed)
  function() {
    if(is.null(old)) rm(list=".Random.seed",envir=.GlobalEnv) else
      assign(".Random.seed",old,envir=.GlobalEnv)
  }
}

dsma_design <- function(person,item,mode=c("person","item","crossed"),
                        folds=3L,seed=1L,score=NULL) {
  restore <- design_seed(seed,folds)
  on.exit(restore())
  mode <- match.arg(mode)
  n <- length(person)
  p <- design_id(person,n)
  s <- design_id(item,n)
  group <- function(id) {
    if(folds<2 || folds>max(id)) stop("Insufficient independent identities")
    sample(rep_len(seq_len(folds),max(id)))[id]
  }
  a <- if(mode=="item") rep(0,n) else group(p)
  b <- if(mode=="person") rep(0,n) else group(s)
  blocks <- unique(data.frame(a,b))
  loss <- rep(NA_real_,n)
  splits <- vector("list",nrow(blocks))
  for(i in seq_len(nrow(blocks))) {
    pa <- a==blocks$a[i]
    ib <- b==blocks$b[i]
    test <- which(pa & ib)
    train <- which((!pa | a==0) & (!ib | b==0))
    if(!length(train)) stop("Empty training fold")
    splits[[i]] <- list(train=train,test=test,excluded=n-length(train)-length(test))
    if(!is.null(score)) {
      z <- score(train,test)
      check_numeric(z,length(test))
      if(length(z)!=length(test)) stop("Return one loss per test row")
      loss[test] <- z
    }
  }
  list(mode=mode,splits=splits,loss=loss,mean_loss=mean(loss))
}

dsma_crossboot <- function(gain,person,item,item2=NULL,target=c("row","person"),
                           B=999L,seed=1L) {
  target <- match.arg(target)
  fit <- dsma_gain(gain,person,item,item2,target)
  restore <- design_seed(seed,B)
  on.exit(restore())
  p <- design_id(person,length(gain))
  pool <- sort(unique(c(as.character(item),as.character(item2))))
  a <- match(as.character(item),pool)
  b <- match(as.character(item2),pool)
  base <- if(target=="row") 1 else 1/tabulate(p)[p]
  draws <- replicate(B,{
    u <- stats::rexp(max(p))
    v <- stats::rexp(length(pool))
    w <- base*u[p]*v[a]
    if(length(b)) w <- w*v[b]
    sum(w*gain)/sum(w)
  })
  list(estimate=fit$estimate,target=target,draws=draws,
       percentile=stats::quantile(draws,c(.025,.975)))
}

dsma_pit <- function(upper,cluster,lower=upper,stratum=NULL,B=999L,seed=1L) {
  check_numeric(upper,2)
  n <- length(upper)
  check_numeric(lower,n)
  if(length(lower)!=n||any(lower<0|upper>1|lower>upper)) stop("Invalid CDF limits")
  id <- design_id(cluster,n)
  k <- max(id)
  if(k<2) stop("Need independent clusters")
  restore <- design_seed(seed,B)
  on.exit(restore())
  u <- lower+(upper-lower)*stats::runif(n)
  g <- if(is.null(stratum)) rep(1,n) else design_id(stratum,n)
  grid <- seq(.1,.9,.1)
  delta <- outer(u,grid,"<=")*1-rep(grid,each=n)
  terms <- lapply(seq_len(max(g)),function(j) {
    ix <- g==j
    if(length(unique(id[ix]))<2) stop("Each stratum needs multiple clusters")
    e <- colMeans(delta[ix,,drop=FALSE])
    Z <- sweep(delta,2,e,"-")*ix
    list(error=e,scores=rowsum(Z,id)/sum(ix))
  })
  err <- do.call(rbind,lapply(terms,"[[","error"))
  S <- do.call(cbind,lapply(terms,"[[","scores"))
  stat <- max(abs(err))
  boot <- replicate(B,max(abs(crossprod(stats::rnorm(k),S))))
  list(pit=u,grid=grid,strata=if(is.null(stratum)) "all" else unique(stratum),
       error=err,statistic=stat,clusters=k,
       p=if(any(colSums(S^2)==0)) NA_real_ else (1+sum(boot>=stat))/(B+1))
}

dsma_zero <- function(formula,data,model=c("hurdle","zip")) {
  model <- match.arg(model)
  fit <- if(model=="zip") pscl::zeroinfl(formula,data=data,dist="poisson",
    na.action=stats::na.fail) else pscl::hurdle(formula,data=data,
    dist="poisson",na.action=stats::na.fail)
  checked_zero(fit)
}

checked_zero <- function(fit) {
  if(!isTRUE(fit$converged)||any(!is.finite(stats::coef(fit)))) stop("Fit failed")
  fit
}

dsma_censored <- function(time,event,dist=c("weibull","exponential","lognormal")) {
  check_numeric(time,3)
  if(any(time<=0)||length(event)!=length(time)||!all(event %in% 0:1)||
     sum(event)<2) stop("Require positive times and at least two observed events")
  dist <- match.arg(dist)
  fit <- survival::survreg(survival::Surv(time,as.integer(event))~1,dist=dist)
  checked_survival(fit)
}

checked_survival <- function(fit) {
  if(!is.null(fit$fail)||!all(is.finite(c(stats::coef(fit),fit$scale)))||
     fit$scale<=0) stop("Fit failed")
  fit
}

dsma_contrast <- function(control,treated,weights=NULL,threshold=0) {
  if(!is.matrix(control)||!is.matrix(treated)||!identical(dimnames(control),dimnames(treated))||
     !identical(dim(control),dim(treated))||!is.numeric(control)||!is.numeric(treated)||
     !length(control)||any(!is.finite(control))||any(!is.finite(treated))||
     length(threshold)!=1||!is.numeric(threshold)||!is.finite(threshold)) stop("Check paired inputs")
  if(is.null(weights)) weights <- rep(1,nrow(control))
  check_numeric(weights,nrow(control))
  if(length(weights)!=nrow(control)||any(weights<0)||sum(weights)<=0||
     !is.finite(sum(weights))) stop("Invalid weights")
  d <- colSums((treated-control)*(weights/sum(weights)))
  list(difference=d,range=range(d),above=d>threshold,
       stable=length(unique(d>threshold))==1)
}
