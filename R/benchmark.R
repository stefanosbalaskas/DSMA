dsma_agreement <- function(estimate,reference,atol=1e-8,rtol=1e-6) {
  check_numeric(estimate,1)
  check_numeric(reference,1)
  keys <- names(estimate)
  stopifnot(!is.null(keys),!anyNA(keys),all(nzchar(keys)),!anyDuplicated(keys),
    !anyDuplicated(names(reference)),setequal(keys,names(reference)),
    length(estimate)==length(reference))
  for(v in list(atol,rtol)) {
    check_numeric(v,1)
    stopifnot(length(v)==1,v>=0)
  }
  target <- unname(reference[keys])
  error <- abs(unname(estimate)-target)
  limit <- atol+rtol*abs(target)
  stopifnot(all(is.finite(limit)))
  data.frame(metric=keys,estimate=unname(estimate),reference=target,
    absolute_error=error,tolerance=limit,pass=error<=limit)
}

dsma_benchmark <- function(observed,predictions,baseline,group=NULL,weighting=c("row","group")) {
  weighting <- match.arg(weighting)
  check_numeric(observed,3)
  n <- length(observed)
  stopifnot(is.data.frame(predictions),nrow(predictions)==n,ncol(predictions)>=2,
    !anyNA(names(predictions)),all(nzchar(names(predictions))),!anyDuplicated(names(predictions)),
    length(baseline)==1,is.character(baseline),baseline%in%names(predictions),
    !is.null(group)||weighting=="row")
  for(p in predictions) check_numeric(p,n)
  id <- if(is.null(group)) seq_len(n) else design_id(group,n)
  sizes <- tabulate(id)
  stopifnot(length(sizes)>1)
  w <- if(weighting=="group") 1/(length(sizes)*sizes[id]) else rep(1/n,n)
  labels <- names(predictions)
  error <- observed-as.matrix(predictions)
  stopifnot(all(is.finite(error^2)))
  mse <- colSums(w*error^2)
  scores <- data.frame(model=labels,RMSE=sqrt(mse),MAE=colSums(w*abs(error)),
    bias=colSums(w*error),row.names=NULL)
  scores$rank <- rank(scores$RMSE,ties.method="min")
  scores$gain <- scores$RMSE[match(baseline,labels)]-scores$RMSE
  mass <- drop(rowsum(w,id,reorder=FALSE))
  losses <- rowsum(w*error^2,id,reorder=FALSE)
  deleted <- sqrt(pmax((matrix(mse,nrow=length(sizes),ncol=length(labels),byrow=TRUE)-losses)/
    (1-mass),0))
  gain <- deleted[,baseline]-deleted
  influence <- data.frame(unit=rep(seq_along(sizes),length(labels)),
    model=rep(labels,each=length(sizes)),rows=rep(sizes,length(labels)),
    gain_without=as.vector(gain))
  scores$lowest <- apply(gain,2,min)
  scores$highest <- apply(gain,2,max)
  scores$stable <- scores$lowest>0
  tab <- list(scores=scores,influence=influence,
    design=data.frame(baseline,weighting,observations=n,units=length(sizes)))
  diagnostic_flow("dsma_benchmark",list(observed=observed,predictions=predictions,
    baseline=baseline,group=group,weighting=weighting),predictions,tab,
    c("benchmark_gain","model_rmse","model_mae","benchmark_deletion"),
    c("Use aligned held-out predictions. Positive gain means lower RMSE than the baseline.",
      "Deletion keeps predictions fixed. The range is descriptive and is not a confidence interval."))
}
