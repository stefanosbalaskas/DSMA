dsma_simultaneous <- function(x,cluster=NULL,B=4999L,level=.95,seed=1L) {
  risk_alpha(level)
  restore <- design_seed(seed,B)
  on.exit(restore())
  if(!is.matrix(x)||!is.numeric(x)||!ncol(x)||any(!is.finite(x))||B<2)
    stop("Supply a finite numeric outcome matrix and at least two draws")
  n <- nrow(x)
  if(is.null(cluster)) cluster <- seq_len(n)
  id <- design_id(cluster,n)
  m <- length(unique(id))
  if(m<2) stop("Independent clusters required")
  estimate <- colMeans(x)
  scores <- rowsum(sweep(x,2,estimate),id,reorder=FALSE)/n*sqrt(m/(m-1))
  se <- sqrt(colSums(scores^2))
  if(any(!is.finite(se)|se<=0)) stop("Every outcome needs positive cluster variation")
  standardized <- sweep(scores,2,se,"/")
  maxima <- replicate(B,max(abs(crossprod(stats::rnorm(m),standardized))))
  critical <- unname(stats::quantile(maxima,level,type=1))
  adj <- vapply(abs(estimate/se),function(z) (1+sum(maxima>=z))/(B+1),numeric(1))
  nm <- colnames(x)
  if(is.null(nm)) nm <- seq_len(ncol(x))
  list(rows=data.frame(outcome=nm,estimate,se,low=estimate-critical*se,
    high=estimate+critical*se,adjusted_p=adj,row.names=NULL),
    critical=critical,clusters=m,level=level,B=B,seed=seed)
}

dsma_tipping <- function(grid,estimate,threshold=0) {
  check_numeric(grid,2)
  check_numeric(estimate,2)
  check_numeric(threshold,1)
  if(length(grid)!=length(estimate)||length(threshold)!=1||any(diff(grid)<=0))
    stop("Use aligned values on a strictly increasing grid")
  d <- estimate-threshold
  a <- which(d==0)
  run <- split(a,cumsum(c(TRUE,diff(a)>1))[seq_along(a)])
  left <- vapply(run,min,integer(1))
  right <- vapply(run,max,integer(1))
  i <- which(sign(d[-length(d)])*sign(d[-1])<0)
  root <- grid[i]+diff(grid)[i]*(-d[i])/(d[i+1]-d[i])
  out <- data.frame(start=c(grid[left],root),end=c(grid[right],root))
  out[order(out$start),,drop=FALSE]
}

dsma_history <- function(time,cause,entry=rep(0,length(time)),tau=max(time)) {
  check_numeric(time,1)
  n <- length(time)
  check_numeric(cause,n)
  check_numeric(entry,n)
  check_numeric(tau,1)
  if(length(entry)!=n||length(cause)!=n||length(tau)!=1||any(entry<0|entry>=time)||
     min(entry)>0||any(cause<0|cause!=floor(cause))||tau<=0||tau>max(time)||
     !any(cause>0)) stop("Check entry, exit, cause and horizon")
  times <- sort(unique(c(time[time<=tau],tau)))
  causes <- sort(unique(cause[cause>0]))
  risk <- vapply(times,function(t) sum(entry<t&time>=t),numeric(1))
  # A risk set cannot restart after all previously observed units have left.
  for(t in times[times<tau]) if(!any(entry<=t&time>t))
    stop("Gap in risk-set support")
  events <- matrix(vapply(causes,function(j)
    tabulate(match(time[cause==j],times),nbins=length(times)),integer(length(times))),
    nrow=length(times))
  hazard <- events/risk
  surv <- cumprod(1-rowSums(hazard))
  previous <- c(1,surv)[seq_along(times)]
  cif <- hazard*previous
  for(j in seq_along(causes)) {
    cif[,j] <- cumsum(cif[,j])
    hazard[,j] <- cumsum(hazard[,j])
  }
  colnames(cif) <- paste0("cif_",causes)
  colnames(hazard) <- paste0("hazard_",causes)
  list(rows=data.frame(time=times,risk,survival=surv,cif,hazard),
    tau=tau,rmst=sum(previous*diff(c(0,times))))
}

dsma_chains <- function(draws,rhat_limit=1.01,ess_min=400) {
  check_numeric(rhat_limit,1)
  check_numeric(ess_min,1)
  if(!is.numeric(draws)||length(dim(draws))!=3||any(!is.finite(draws))||
     any(dim(draws)<c(8,2,1))||length(rhat_limit)!=1||rhat_limit<=1||
     length(ess_min)!=1||ess_min<=0) stop("Use iterations by chains by parameters")
  nm <- dimnames(draws)[[3]]
  if(is.null(nm)) nm <- seq_len(dim(draws)[3])
  do.call(rbind,lapply(seq_along(nm),function(j) {
    d <- draws[,,j]
    r <- posterior::rhat(d)
    bulk <- posterior::ess_bulk(d)
    tail <- posterior::ess_tail(d)
    se <- posterior::mcse_mean(d)
    ok <- all(is.finite(c(r,bulk,tail,se)))&&r<rhat_limit&&min(bulk,tail)>=ess_min
    data.frame(parameter=nm[j],mean=mean(d),rhat=r,bulk_ess=bulk,
      tail_ess=tail,mcse=se,status=if(ok) "ok" else "review")
  }))
}
