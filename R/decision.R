dsma_candidates <- function(x,cluster=NULL,B=199L,seed=1L) {
  fit <- dsma_screen(x,cluster,B,seed)
  list(candidates=fit$candidates,shape=as.data.frame(as.list(fit$shape)),
    resampling=data.frame(unit=fit$resampling,units=fit$units,valid=fit$valid,B=B))
}

dsma_dependence <- function(data,participant=NULL,stimulus=NULL) {
  keys <- c(participant,stimulus)
  n <- nrow(data)
  stopifnot(is.data.frame(data),n>1,length(participant)<=1,length(stimulus)<=1,
    !anyDuplicated(keys),!(".intersection"%in%keys),all(keys%in%names(data)))
  ids <- lapply(data[keys],design_id,n=n)
  if(!length(keys)) ids <- list(rows=seq_len(n))
  if(length(keys)==2) ids[[".intersection"]] <- paste(ids[[1]],ids[[2]],sep="/")
  do.call(rbind,lapply(names(ids),function(key) {
    counts <- as.numeric(table(ids[[key]]))
    data.frame(axis=key,units=length(counts),maximum=max(counts),
      largest_share=max(counts)/n,effective_units=n^2/sum(counts^2))
  }))
}

dsma_bounds <- function(data,outcome,term,models,limits) {
  check_numeric(limits,2)
  y <- data[[outcome]]
  miss <- is.na(y)
  stopifnot(is.numeric(y),length(limits)==2,limits[1]<limits[2],
    all(y[!miss]>=limits[1]&y[!miss]<=limits[2]),length(term)==1)
  data[[outcome]][miss] <- 0
  forms <- model_specs(data,outcome,models)
  do.call(rbind,lapply(names(forms),function(nm) {
    X <- stats::model.matrix(forms[[nm]],data)
    stopifnot(term%in%colnames(X),qr(X)$rank==ncol(X))
    q <- qr(X)
    j <- match(term,colnames(X)[q$pivot])
    w <- drop(qr.Q(q) %*% forwardsolve(t(qr.R(q)),diag(ncol(X))[,j]))
    base <- sum(w[!miss]*y[!miss])
    a <- w[miss]*limits[1]
    b <- w[miss]*limits[2]
    data.frame(model=nm,missing=sum(miss),minimum=base+sum(pmin(a,b)),
      maximum=base+sum(pmax(a,b)))
  }))
}

dsma_diagnostics <- function(data,outcome,models) {
  forms <- model_specs(data,outcome,models)
  tabs <- lapply(forms,function(f) dsma_assumptions(stats::lm(f,data))$tables)
  stack <- function(key) do.call(rbind,lapply(names(tabs),function(nm)
    data.frame(model=nm,tabs[[nm]][[key]],row.names=NULL)))
  list(checks=stack("tests"),cases=stack("cases"),vif=stack("collinearity"))
}

dsma_decision <- function(data,outcome,term,models,margin=0,participant=NULL,
                          stimulus=NULL,limits=NULL,level=.95,folds=3L,B=199L,seed=1L) {
  keys <- c(participant,stimulus)
  vars <- unique(unlist(models,use.names=FALSE))
  stopifnot(is.data.frame(data),length(outcome)==1,length(term)==1,is.numeric(data[[term]]),
    is.numeric(data[[outcome]]),length(models)>0,all(nzchar(names(models))),
    all(vapply(models,function(v) term%in%v,logical(1))),
    !any(keys%in%c(outcome,vars)),!anyNA(data[c(vars,keys)]),
    all(vapply(data[vars],is.numeric,logical(1))))
  keep <- !is.na(data[[outcome]])
  d <- data[keep,,drop=FALSE]
  dep <- dsma_dependence(d,participant,stimulus)
  forms <- model_specs(d,outcome,models)
  cv <- dsma_model_compare(d,outcome,models,folds,participant,stimulus,level,seed)$tables
  diag <- dsma_diagnostics(d,outcome,models)
  diag$cases$row <- which(keep)[diag$cases$row]
  cv$predictions$row <- which(keep)[cv$predictions$row]
  screen <- dsma_candidates(d[[outcome]],if(length(keys)) d[[keys[1]]] else NULL,B,seed)
  if(length(keys)==2) screen$candidates$first_share <- NA_real_
  intervals <- do.call(rbind,lapply(names(forms),function(nm) {
    fit <- stats::lm(forms[[nm]],d)
    est <- unname(stats::coef(fit)[term])
    if(length(keys)) {
      V <- sandwich::vcovCL(fit,cluster=d[keys],type="HC1",cadjust=TRUE)
      df <- min(dep$units)-1
    } else {
      V <- sandwich::vcovHC(fit,type="HC3")
      df <- fit$df.residual
    }
    variance <- V[term,term]
    stopifnot(is.finite(variance),variance>0,df>0)
    se <- sqrt(variance)
    rad <- stats::qt((1+level)/2,df)*se
    data.frame(label=nm,estimate=est,se,df,low=est-rad,high=est+rad)
  }))
  out <- dsma_conclusions(intervals,margin)$tables
  status <- out$decision$conclusion
  if(!is.null(limits)) {
    bounds <- dsma_bounds(data,outcome,term,models,limits)
    out$bounds <- bounds
    if(any(!keep)&&!all(switch(status,above=bounds$minimum>margin,
       below=bounds$maximum< -margin,inside=bounds$minimum>= -margin & bounds$maximum<=margin,
       FALSE))) status <- "review missing outcomes"
  } else if(any(!keep)) status <- "unbounded missing outcomes"
  out$sensitivity_status <- data.frame(before_cluster_review=status)
  if(length(keys)&&min(dep$units)<30) status <- "review few clusters"
  out$assessment <- data.frame(outcome,term,level,observed=nrow(d),missing=sum(!keep),
    covariance=c("HC3","cluster HC1","two-way HC1")[length(keys)+1L],status)
  tab <- c(out,list(dependence=dep),screen,diag,cv)
  diagnostic_flow("dsma_decision",list(data=data,outcome=outcome,term=term,models=models,
    margin=margin,participant=participant,stimulus=stimulus,limits=limits,level=level,
    folds=folds,B=B,seed=seed),data,tab,
    c("forest","model_rmse","calibration","influence_map","candidate_distance","membership_load"),
    c("Compare like estimands. Pointwise intervals and diagnostic flags require scientific review.",
      "Only effect intervals use robust covariance. Diagnostic tests and prediction limits assume independent errors.",
      "Marginal distances do not select conditional models. Crossed bootstrap shares are suppressed.",
      "Check every cluster count and missingness bound. Bounds describe coefficients without sampling uncertainty."),seed)
}
