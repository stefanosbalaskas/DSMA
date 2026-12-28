kind27 <- function(model) {
  kinds <- c("lavaan","coxph","glmmTMB","merMod","lme","gam","glm","lm")
  k <- kinds[vapply(kinds,function(s) inherits(model,s),logical(1))]
  stopifnot(length(k)>0,!inherits(model,"mlm"))
  k[1]
}

beta27 <- function(model) {
  switch(kind27(model),merMod=lme4::fixef(model),
    glmmTMB=lme4::fixef(model)$cond,lme=nlme::fixef(model),
    lavaan=lavaan::parameterEstimates(model)$est,stats::coef(model))
}

dsma_model_health <- function(model) {
  k <- kind27(model)
  b <- beta27(model)
  ok <- NA
  singular <- NA
  pd <- NA
  dropped <- sum(is.na(b))
  if(k=="merMod") {
    a <- dsma_failure_audit(model)
    ok <- !a$nonconverged
    singular <- a$singular
    dropped <- a$dropped
  }
  if(k=="glmmTMB") {
    ok <- model$fit$convergence==0
    pd <- isTRUE(model$sdr$pdHess)
  }
  if(k%in%c("glm","gam")) ok <- isTRUE(model$converged)
  if(k=="lavaan") {
    ok <- lavaan::lavInspect(model,"converged")
    pd <- lavaan::lavInspect(model,"post.check")
  }
  n <- if(k=="lavaan") sum(lavaan::lavInspect(model,"nobs")) else stats::nobs(model)
  bad <- sum(!is.finite(b))
  data.frame(engine=class(model)[1],n,coefficients=length(b),nonfinite=bad,
    dropped,converged=ok,singular,admissible=pd,
    review=bad>0||dropped>0||isFALSE(ok)||isTRUE(singular)||isFALSE(pd))
}

dsma_residual_audit <- function(model) {
  k <- kind27(model)
  if(k=="lavaan") {
    stopifnot(lavaan::lavInspect(model,"ngroups")==1)
    S <- lavaan::lavInspect(model,"sampstat")$cov
    F <- lavaan::lavInspect(model,"implied")$cov
    take <- lower.tri(S,diag=TRUE)
    id <- paste(rownames(S)[row(S)[take]],colnames(S)[col(S)[take]],sep=" / ")
    fit <- F[take]
    r <- S[take]-fit
    type <- "covariance"
  } else if(k=="coxph") {
    fit <- model$linear.predictors
    r <- model$residuals
    id <- names(r)
    type <- "martingale"
  } else {
    type <- if(k=="lm") "response" else "pearson"
    fit <- stats::fitted(model)
    r <- stats::residuals(model,type=type)
    id <- names(r)
  }
  stopifnot(length(r)>0,length(r)==length(fit),is.null(dim(r)),is.null(dim(fit)))
  id <- if(is.null(id)) as.character(seq_along(r)) else id
  keep <- is.finite(r)&is.finite(fit)
  stopifnot(any(keep))
  d <- data.frame(id=id[keep],fitted=as.numeric(fit[keep]),residual=as.numeric(r[keep]))
  v <- d$residual
  missing <- if(k%in%c("lm","glm","gam","coxph","lme")) length(model$na.action) else 0L
  padded <- if(k%in%c("lm","glm","gam","lme")&&inherits(model$na.action,"exclude"))
    min(missing,sum(!keep)) else 0L
  list(type=type,rows=d,omitted=sum(!keep)+missing-padded,mean=mean(v),rmse=sqrt(mean(v^2)),
    mae=mean(abs(v)),max_abs=max(abs(v)))
}

dsma_influence_audit <- function(model,term,cluster=NULL,refit=NULL) {
  k <- kind27(model)
  b <- beta27(model)
  stopifnot(length(term)==1,is.character(term),term%in%names(b),is.finite(b[[term]]))
  if(is.null(refit)) {
    stopifnot(k%in%c("lm","glm"),!is.null(model$model),!inherits(model,"aov"))
    X <- stats::model.matrix(model)
    n <- nrow(X)
    y <- if(k=="glm") model$y else stats::model.response(model$model)
    w <- if(k=="glm") model$prior.weights else model$weights
    if(is.null(w)) w <- rep(1,n)
    off <- model$offset
    if(is.null(off)) off <- rep(0,n)
    stopifnot(length(y)==n,all(is.finite(b)),length(w)==n,length(off)==n)
    estimate <- function(idx) {
      x <- X[idx,,drop=FALSE]
      f <- if(k=="glm") stats::glm.fit(x,y[idx],weights=w[idx],offset=off[idx],
                  family=model$family,control=model$control) else
        stats::lm.wfit(x,y[idx],w[idx],offset=off[idx])
      stopifnot(f$rank==ncol(X),!isFALSE(f$converged))
      f$coefficients[[term]]
    }
  } else {
    stopifnot(is.function(refit))
    n <- if(k=="coxph") length(model$linear.predictors) else dsma_model_health(model)$n
    estimate <- function(idx) {
      f <- refit(idx)
      stopifnot(kind27(f)==k,!dsma_model_health(f)$review)
      beta27(f)[[term]]
    }
    stopifnot(isTRUE(all.equal(unname(beta27(refit(seq_len(n)))[[term]]),
                               unname(b[[term]]),tolerance=1e-6)))
  }
  if(is.null(cluster)) cluster <- seq_len(n)
  stopifnot(length(cluster)==n,!anyNA(cluster),length(unique(cluster))>=2)
  group <- as.character(cluster)
  tab <- lapply(unique(group),function(g) {
    idx <- which(group!=g)
    tryCatch({
      value <- estimate(idx)
      stopifnot(length(value)==1,is.finite(value))
      data.frame(unit=g,removed=n-length(idx),estimate=value,error="")
    },error=function(e) data.frame(unit=g,removed=n-length(idx),estimate=NA_real_,error=conditionMessage(e)))
  })
  d <- do.call(rbind,tab)
  d$change <- d$estimate-b[[term]]
  d$reversed <- d$estimate*b[[term]]<0
  list(term=term,original=b[[term]],rows=d,failed=sum(!is.finite(d$estimate)))
}

dsma_conclusion_map <- function(rows,target,margin=0,plot=FALSE) {
  stopifnot(is.data.frame(rows),nrow(rows)>0,
    all(c("method","estimate","low","high")%in%names(rows)),
    length(target)==1,is.character(target),!is.na(target),nzchar(target),
    length(margin)==1,is.numeric(margin),is.finite(margin),margin>=0,
    !anyNA(rows$method),!anyDuplicated(rows$method))
  a <- rows[,c("method","estimate","low","high")]
  stopifnot(all(vapply(a[-1],is.numeric,logical(1))))
  good <- is.finite(a$estimate)&is.finite(a$low)&is.finite(a$high)
  stopifnot(all(a$low[good]<=a$high[good]))
  a$decision <- ifelse(!good,"unavailable",ifelse(a$low>margin,"above",
    ifelse(a$high< -margin,"below",ifelse(a$low>= -margin & a$high<=margin,
      "inside","uncertain"))))
  if(plot) {
    stopifnot(any(good))
    i <- seq_len(nrow(a))
    graphics::plot(a$estimate,i,xlim=range(a$estimate[good],a$low[good],a$high[good],-margin,margin),
      yaxt="n",ylab="",xlab=target,pch=19,col="#00665F",type="n")
    graphics::abline(v=c(-margin,margin),lty=2,col="#A14B1B")
    graphics::segments(a$low[good],i[good],a$high[good],i[good],lwd=2,col="#00665F")
    graphics::points(a$estimate[good],i[good],pch=19)
    graphics::axis(2,i,paste(a$method,a$decision),las=1,cex.axis=.75)
  }
  list(target=target,margin=margin,rows=a,complete=all(good),
    agreement=all(good)&&length(unique(a$decision))==1)
}

dsma_recommend <- function(x) {
  stopifnot(inherits(x,"dsma_check"))
  h <- x$health
  r <- x$residual
  a <- x$influence
  notes <- c(if(h$review) "Inspect optimizer, estimability and variance boundaries before inference.",
    if(is.na(h$converged)) "No convergence flag was evaluated. Check original fit warnings.",
    if(r$omitted>0) "Reconcile omitted or nonfinite rows with the analysis population.",
    switch(r$type,pearson="Inspect Pearson residual structure and check simulated responses.",
      covariance="Inspect large covariance discrepancies and factor identification.",
      martingale="Check proportional hazards and functional form separately.",
      response="Inspect curvature, leverage and variance trends."),
    if(!is.null(a)&&a$failed>0) "Review failed deletions before interpreting stability.",
    if(any(a$rows$reversed,na.rm=TRUE)) "Report sign changes and inspect the associated units.",
    if(!is.null(x$conclusion)&&!x$conclusion$agreement)
      "Review incompatible decisions or unavailable intervals against the target.")
  data.frame(action=notes)
}

dsma_check <- function(model,term=NULL,cluster=NULL,refit=NULL,conclusion=NULL) {
  stopifnot(!is.null(term)||(is.null(cluster)&&is.null(refit)))
  h <- dsma_model_health(model)
  r <- dsma_residual_audit(model)
  a <- if(!is.null(term)) dsma_influence_audit(model,term,cluster,refit)
  x <- structure(list(health=h,residual=r,influence=a,conclusion=conclusion),class="dsma_check")
  x$actions <- dsma_recommend(x)
  x
}

summary.dsma_check <- function(object,...) {
  list(health=object$health,residual=object$residual[-2],
    failed_deletions=object$influence$failed,actions=object$actions)
}

dsma_visual_audit <- function(x) {
  if(!inherits(x,"dsma_check")) x <- dsma_check(x)
  old <- graphics::par(mfrow=c(2,2),mar=c(4,4,3,1))
  on.exit(graphics::par(old))
  d <- x$residual$rows
  v <- d$residual
  graphics::plot(d$fitted,v,pch=16,col="#00665F",main=x$residual$type,
    xlab="Fitted or linear predictor",ylab="Residual")
  graphics::abline(h=0,lty=2)
  graphics::plot(d$fitted,sqrt(abs(v)),pch=16,col="#375C96",main="Magnitude",
    xlab="Fitted or linear predictor",ylab="Square root of absolute residual")
  graphics::hist(v,col="#A7DCD1",border="white",main="Residual distribution",xlab="Residual")
  a <- x$influence
  if(!is.null(a)&&any(is.finite(a$rows$change))) {
    graphics::plot(a$rows$change,type="h",col="#A14B1B",lwd=2,
      xlab="Deletion index",ylab="Coefficient change",main=a$term)
    graphics::abline(h=0,lty=2)
  } else {
    graphics::plot(stats::ecdf(v),main="Empirical distribution",xlab="Residual",ylab="Fraction")
  }
  invisible(x)
}

plot.dsma_check <- function(x,...) dsma_visual_audit(x)
