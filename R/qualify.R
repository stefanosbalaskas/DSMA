dsma_measure <- function(y, type="auto") {
  check_numeric(y,8)
  if(length(unique(y))<2) stop("No outcome variation")
  binary <- all(y %in% 0:1)
  count <- all(y>=0 & y==floor(y))
  if(identical(type,"auto")) type <- if(binary) "binary" else if(count)
    "count" else if(all(y>=0 & y<=1)) "fraction" else if(all(y>0))
    "positive" else if(all(y>=0)) "nonnegative" else "continuous"
  if(length(type)!=1 || !type %in% c("binary","count","fraction","positive",
     "nonnegative","continuous") || (type=="binary"&&!binary) ||
     (type=="count"&&!count) || (type=="fraction"&&any(y<0|y>1)) ||
     (type=="positive"&&any(y<=0)) || (type=="nonnegative"&&any(y<0)))
    stop("Measurement conflicts with support")
  candidates <- switch(type,binary="binomial",count=c("poisson","negative_binomial"),
    fraction="fractional_logit",positive=c("gamma","inverse_gaussian"),
    nonnegative="two_part",continuous="gaussian")
  data.frame(type=type,candidate=candidates,zeros=sum(y==0),
    target="response mean",stringsAsFactors=FALSE)
}

dsma_compatible <- function(estimand,scale,population,conditioning) {
  args <- list(estimand,scale,population,conditioning)
  if(!length(estimand)||any(lengths(args)!=length(estimand))||
     !all(vapply(args,function(x) is.character(x)&&!anyNA(x)&&
       all(nzchar(trimws(x))),logical(1)))) stop("Supply aligned target labels")
  all(vapply(args,function(x) length(unique(x))==1,logical(1)))
}

qual_fit <- function(d,f,g,k) {
  environment(f) <- list2env(list(d=d),parent=environment(f))
  if(length(g)) {
    if(k=="gaussian") return(lme4::lmer(f,data=d,REML=FALSE))
    if(k=="negative_binomial") return(lme4::glmer.nb(f,data=d))
    return(lme4::glmer(f,data=d,family=qual_family(k)))
  }
  if(k=="negative_binomial") return(MASS::glm.nb(f,data=d))
  stats::glm(f,data=d,family=qual_family(k))
}
qual_family <- function(k) switch(k,gaussian=stats::gaussian(),
  gamma=stats::Gamma(link="log"),inverse_gaussian=stats::inverse.gaussian(link="log"),
  poisson=stats::poisson(),binomial=stats::binomial(),
  fractional_logit=stats::quasibinomial())

qual_draw <- function(m,k,B) {
  mu <- as.numeric(stats::fitted(m))
  n <- length(mu)*B
  if(k %in% c("gaussian","gamma","inverse_gaussian"))
    phi <- stats::sigma(m)^2
  if(k=="negative_binomial") theta <- if(inherits(m,"merMod"))
    lme4::getME(m,"glmer.nb.theta") else m$theta
  v <- switch(k,
    gaussian=stats::rnorm(n,mu,sqrt(phi)),
    poisson=stats::rpois(n,mu),
    binomial=stats::rbinom(n,1,mu),
    negative_binomial=stats::rnbinom(n,size=theta,mu=mu),
    gamma=stats::rgamma(n,shape=1/phi,scale=mu*phi),
    inverse_gaussian={
      a <- mu*phi*stats::rchisq(n,1)/2
      small <- mu/(1+a+sqrt(a*(a+2)))
      ifelse(stats::runif(n)<mu/(mu+small),small,mu^2/small)
    })
  matrix(v,nrow=length(mu))
}

qual_checks <- function(m) {
  if(inherits(m,"merMod")) {
    opt <- m@optinfo
    H <- opt$derivs$Hessian
    return(list(converged=isTRUE(opt$conv$opt==0)&&!length(opt$conv$lme4$messages),
      singular=lme4::isSingular(m),
      identified=is.null(attr(lme4::getME(m,"X"),"col.dropped")) &&
        !is.null(H) && min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)>0))
  }
  list(converged=m$converged,singular=FALSE,
    identified=m$rank==length(stats::coef(m))&&!isTRUE(m$boundary))
}

dsma_ranks <- function(observed,simulations,method=c("randomized","empirical")) {
  method <- match.arg(method)
  check_numeric(observed,1)
  if(!is.matrix(simulations)||!is.numeric(simulations)||!ncol(simulations)||
     nrow(simulations)!=length(observed)||any(!is.finite(simulations))) stop("Align simulations with observations")
  below <- rowSums(simulations<observed)
  ties <- rowSums(simulations==observed)
  if(method=="empirical") return((below+ties/2)/ncol(simulations))
  (below+stats::runif(length(observed))*(1+ties))/(ncol(simulations)+1)
}

dsma_qualify <- function(data,outcome,predictors=character(),person=NULL,
                         item=NULL,type="auto",holdout=NULL,folds=3L,B=99L,seed=1L) {
  qualify_engine(data,outcome,predictors,person,item,type,holdout,folds,B,seed,list(),FALSE,FALSE)
}

qualify_engine <- function(data,outcome,predictors,person,item,type,holdout,folds,B,seed,
                           slopes,marginal,grouped_fraction) {
  restore <- design_seed(seed,B)
  on.exit(restore())
  g <- c(person,item)
  cols <- c(outcome,predictors,g)
  if(!is.data.frame(data)||length(outcome)!=1||length(person)>1||length(item)>1||
     !is.character(cols)||anyDuplicated(cols)||anyDuplicated(names(data))||
     !all(cols %in% names(data))||any(make.names(cols)!=cols)||anyNA(data[cols]))
    stop("Use complete, distinct, syntactic column names")
  y <- data[[outcome]]
  plan <- dsma_measure(y,type)
  if(any(plan$candidate=="two_part") ||
     (length(g)&&!grouped_fraction&&any(plan$candidate=="fractional_logit")))
    stop("Specify separate occurrence and magnitude models or a bounded mixed model")
  if(is.null(holdout)) holdout <- if(length(g)==2) "crossed" else if(!is.null(item))
    "item" else if(!is.null(person)) "person" else "row"
  if(length(holdout)!=1||!holdout %in% c(if(!length(g)) "row",
     if(!is.null(person)) "person",if(!is.null(item)) "item",if(length(g)==2) "crossed"))
    stop("Holdout incompatible with grouping")
  for(j in g) data[[j]] <- factor(data[[j]])
  id <- seq_along(y)
  cv <- dsma_design(if(is.null(person)) id else data[[person]],
    if(is.null(item)) id else data[[item]],if(holdout=="row") "person" else holdout,
    folds,seed)
  groups <- if(plan$candidate[1]=="fractional_logit") NULL else g
  terms <- c("1",predictors,random_terms(groups,slopes))
  f <- stats::as.formula(paste(outcome,"~",paste(terms,collapse="+")))
  fits <- residuals <- predictions <- list()
  rows <- list()
  for(k in plan$candidate) {
    notes <- character()
    row <- data.frame(candidate=k,holdout=holdout,converged=NA,singular=NA,
      identified=NA,rmse=NA_real_,pit_mean=NA_real_,pit_tail=NA_real_,
      status="review",notes="")
    tryCatch(withCallingHandlers({
      m <- qual_fit(data,f,groups,k)
      fits[[k]] <- m
      flags <- qual_checks(m)
      row[names(flags)] <- flags
      if(!flags$converged || flags$singular || !flags$identified)
        notes <- c(notes,"Inspect full model diagnostics")
      if(k!="fractional_logit") {
        s <- qual_draw(m,k,B)
        if(!identical(dim(s),c(length(y),as.integer(B)))||any(!is.finite(s)))
          stop("Invalid simulations")
        u <- dsma_ranks(y,s)
        residuals[[k]] <- u
        row$pit_mean <- mean(u)
        row$pit_tail <- mean(u<.025|u>.975)
      } else notes <- c(notes,"Quasi likelihood has no simulation law")
      p <- rep(NA_real_,length(y))
      for(i in seq_along(cv$splits)) {
        block <- cv$splits[[i]]
        train <- data[block$train,,drop=FALSE]
        test <- data[block$test,,drop=FALSE]
        fit <- qual_fit(train,f,groups,k)
        a <- qual_checks(fit)
        if(!a$converged||a$singular||!a$identified)
          notes <- c(notes,paste("Review split",i))
        p[block$test] <- if(marginal&&length(groups)) population_predict(fit,test) else if(length(groups))
          stats::predict(fit,newdata=test,type="response",allow.new.levels=TRUE) else
          stats::predict(fit,newdata=test,type="response")
      }
      predictions[[k]] <- checked_predictions(p)
      row$rmse <- sqrt(mean((p-y)^2))
      row$status <- if(length(notes)) "review" else "ok"
    },warning=function(w) {
      notes <<- c(notes,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) {
      row$status <<- "failed"
      notes <<- c(notes,conditionMessage(e))
    })
    row$notes <- paste(unique(notes),collapse=" / ")
    rows[[k]] <- row
  }
  tab <- do.call(rbind,rows)
  compatible <- dsma_compatible(plan$target,rep(outcome,nrow(plan)),
    rep(paste("same rows",holdout),nrow(plan)),rep(if(length(g))
      "zero new random effects" else "fixed",nrow(plan)))
  structure(list(table=tab,plan=plan,compatible=compatible,models=fits,
    residuals=residuals,predictions=predictions,splits=cv$splits,
    seed=seed,B=B),class="dsma_qualification")
}

plot.dsma_qualification <- function(x,...) {
  if(!length(x$residuals)) stop("No simulated residuals available")
  for(k in names(x$residuals)) {
    u <- x$residuals[[k]]
    graphics::plot(stats::ppoints(length(u)),sort(u),xlim=c(0,1),ylim=c(0,1),
      xlab="Uniform quantiles",ylab="Simulation ranks",main=k,...)
    graphics::abline(0,1,col="#A54320",lty=2)
  }
}

checked_predictions <- function(p) {
  if(any(!is.finite(p))) stop("Nonfinite predictions")
  p
}
