mean28 <- function(X,y,f) {
  if(f=="nbinom") {
    a <- MASS::glm.nb(y~X-1)
    stopifnot(is.null(a$th.warn))
  } else {
    family <- switch(f,norm=stats::gaussian(),lnorm=stats::gaussian(),
      gamma=stats::Gamma("log"),inverse=stats::inverse.gaussian("log"),
      pois=stats::poisson())
    a <- stats::glm.fit(X,if(f=="lnorm") log(y) else y,family=family)
  }
  stopifnot(isTRUE(a$converged),a$rank==ncol(X),all(is.finite(a$coefficients)))
  scale <- if(f=="lnorm") mean(exp(log(y)-a$fitted.values)) else 1
  function(M) {
    eta <- as.numeric(M%*%a$coefficients)
    if(f=="norm") eta else scale*exp(eta)
  }
}

effect28 <- function(data,outcome,effect,adjust,from,to,type,idx,splits,level,margin) {
  vars <- c(effect,adjust)
  stopifnot(length(effect)==1,is.character(vars),!anyDuplicated(vars),
    all(vars%in%names(data)),all(make.names(vars)==vars),!anyNA(data[vars]))
  d <- data[vars]
  v <- d[[effect]]
  settings <- if(is.factor(v)) levels(droplevels(v)) else sort(unique(v))
  if(is.null(from)&&is.null(to)) {
    stopifnot(length(settings)==2)
    from <- settings[1]
    to <- settings[2]
  }
  stopifnot(length(from)==1,length(to)==1,from!=to)
  if(is.numeric(v)) {
    stopifnot(is.numeric(from),is.numeric(to),is.finite(from),is.finite(to))
  } else {
    stopifnot(all(c(from,to)%in%settings))
  }
  d0 <- d1 <- d
  d0[[effect]][] <- from
  d1[[effect]][] <- to
  mat <- stats::model.matrix(~.,rbind(d,d0,d1))
  y <- data[[outcome]]
  n <- length(y)
  r <- seq_len(n)
  X <- mat[r,,drop=FALSE]
  X0 <- mat[r+n,,drop=FALSE]
  X1 <- mat[r+2*n,,drop=FALSE]
  fs <- if(type=="count") c("pois","nbinom") else
    c("norm",if(all(y>0)) c("lnorm","gamma","inverse"))
  out <- lapply(fs,function(f) {
    delta <- function(i) {
      if(length(i)<=ncol(X)) return(NA_real_)
      tryCatch({
        pred <- mean28(X[i,,drop=FALSE],y[i],f)
        mean(pred(X1)-pred(X0))
      },error=function(e) NA_real_)
    }
    est <- delta(r)
    draws <- vapply(idx,delta,numeric(1))
    valid <- is.finite(draws)
    ci <- if(sum(valid)>=max(19,.8*length(idx))&&is.finite(est))
      q28(draws[valid],c(1-level,1+level)/2) else c(NA_real_,NA_real_)
    p <- rep(NA_real_,n)
    for(s in splits) {
      tr <- s$train
      p[s$test] <- tryCatch(mean28(X[tr,,drop=FALSE],y[tr],f)(X[s$test,,drop=FALSE]),
        error=function(e) NA_real_)
    }
    tab <- data.frame(method=f,estimate=est,low=ci[1],high=ci[2],valid=sum(valid),
      attempted=length(idx),predicted=sum(is.finite(p)),rmse=sqrt(mean((p-y)^2)))
    list(tab=tab,p=p,draws=draws)
  })
  names(out) <- fs
  tab <- do.call(rbind,lapply(out,function(z) z$tab))
  target <- paste(outcome,"mean difference for",effect,to,"minus",from)
  map <- dsma_conclusion_map(tab,target,margin)
  tab$decision <- map$rows$decision
  list(table=tab,map=map,models=out)
}

dsma_beyond_cf <- function(data,outcome,effect=NULL,participant=NULL,stimulus=NULL,
    estimand="mean_difference",adjust=NULL,from=NULL,to=NULL,type=c("continuous","count"),
    families=NULL,B=199L,folds=3L,seed=1L,level=.95,margin=0,limits=c(.15,.5,.05)) {
  type <- match.arg(type)
  cols <- c(outcome,effect,adjust,participant,stimulus)
  stopifnot(is.data.frame(data),!anyDuplicated(names(data)),is.character(cols),
    length(outcome)==1,length(participant)<=1,length(stimulus)<=1,
    !anyDuplicated(cols),all(cols%in%names(data)),identical(estimand,"mean_difference"),
    !is.null(effect)||(is.null(adjust)&&is.null(from)&&is.null(to)))
  x <- data[[outcome]]
  i <- if(!is.null(participant)) data[[participant]]
  j <- if(!is.null(stimulus)) data[[stimulus]]
  args <- mget(names(formals(dsma_beyond_cf)),envir=environment())
  plan <- dsma_distribution_candidates(x,type,families)
  idx <- indices28(x,i,j,B,seed)
  splits <- split28(x,axis28(x,i),axis28(x,j),folds,seed)
  cloud <- cloud28(x,idx,level)
  ev <- evidence28(x,plan,idx,splits,limits28(limits))
  decision <- dsma_distribution_decision(ev)
  tab <- list(shape=cloud$summary,L_moments=dsma_lmoments(x),tails=dsma_tail_audit(x),
    support=plan,evidence=decision$table,conditional=dsma_conditional_shape(x,i,j),
    holdouts=do.call(rbind,lapply(splits,function(s)
      data.frame(train=length(s$train),test=length(s$test),
        excluded=length(x)-length(s$train)-length(s$test)))))
  effects <- NULL
  if(!is.null(effect)) {
    effects <- effect28(data,outcome,effect,adjust,from,to,type,idx,splits,level,margin)
    tab$effects <- effects$table
    for(f in names(effects$models)) {
      pred <- effects$models[[f]]$p
      if(all(is.finite(pred))) {
        d <- dsma_conditional_shape(x,fitted=pred)[-1,]
        d$source <- paste(f,d$source)
        tab$conditional <- rbind(tab$conditional,d)
      }
    }
  }
  register <- data.frame(outcome,type,n=length(x),participant_groups=length(unique(i)),
    stimulus_groups=length(unique(j)),B,folds,level,margin,KS_limit=limits[1],
    tail_limit=limits[2],loss_limit=limits[3],decision=decision$state,
    target=if(is.null(effect)) "Shape only" else effects$map$target)
  structure(list(title="Beyond Cullen-Frey",register=register,tables=tab,
    assumptions=c("Complete analysis rows and a prespecified measurement scale.",
      "Exchangeable sampling units on each supplied axis. Observed rows receive equal weight."),
    limitations=c("Candidate thresholds are exploratory. Win shares are not model probabilities.",
      "Pointwise resampling limits are approximate. Inspect failed draws and independent unit counts.",
      "Marginal screening does not determine the conditional regression family.",
      "Effect contrasts hold the observed adjustment distribution fixed. No causal interpretation is implied."),
    version=as.character(utils::packageVersion("DSMA")),R=R.version.string,n=length(x),seed=seed,
    constructor="dsma_beyond_cf",inputs=args,values=x,cloud=cloud,
    results=list(evidence=ev,effects=effects)),class=c("dsma_cf","dsma_flow","dsma_audit"))
}

summary.dsma_cf <- function(object,...) {
  list(design=object$register,evidence=object$tables$evidence,effects=object$tables$effects,
    limitations=object$limitations)
}

plot.dsma_cf <- function(x,...) {
  dsma_shape_map(x$values,x$cloud)
  old <- graphics::par(mfrow=c(2,2),mar=c(4,4,3,1))
  on.exit(graphics::par(old))
  a <- x$tables$evidence
  graphics::hist(x$values,main="Observed values",xlab=x$register$outcome,col="#9BD1C9")
  graphics::barplot(a$win,names.arg=a$family,main="Share of common KS wins",
    col="#00665F",ylim=c(0,1))
  graphics::plot(stats::ecdf(x$values),main="Empirical distribution",xlab=x$register$outcome)
  eff <- x$tables$effects
  if(!is.null(eff)&&any(is.finite(eff$low))) {
    graphics::par(mar=c(4,10,3,1))
    dsma_conclusion_map(eff,x$results$effects$map$target,x$register$margin,TRUE)
  } else graphics::boxplot(x$values,horizontal=TRUE,main="Observed spread")
  invisible(x)
}

dsma_distribution_report <- function(x,directory=NULL,formats=c("html","pdf","json")) {
  stopifnot(inherits(x,"dsma_cf"))
  if(is.null(directory)) return(c(list(design=x$register),x$tables,list(limitations=x$limitations)))
  dsma_report(x,directory,formats)
}
