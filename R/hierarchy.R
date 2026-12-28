dsma_hierarchical <- function(data,outcome,predictors=character(),person=NULL,
                              item=NULL,slopes=list(),family="auto") {
  g <- c(person,item)
  cols <- c(outcome,predictors,g)
  if(!is.data.frame(data)||!is.character(outcome)||length(outcome)!=1||
     !is.character(predictors)||length(person)>1||length(item)>1||
     anyDuplicated(cols)||anyDuplicated(names(data))||any(make.names(cols)!=cols)||
     !all(cols %in% names(data))||anyNA(data[cols])||any(cols=="."))
    stop("Use complete data and distinct syntactic column names")
  y <- data[[outcome]]
  plan <- dsma_measure(y)
  if(!is.list(slopes)||length(slopes)&&(is.null(names(slopes))||
    anyDuplicated(names(slopes))||!all(names(slopes) %in% g)))
    stop("Name each slope list element by its grouping column")
  random <- character()
  for(j in g) {
    data[[j]] <- factor(data[[j]])
    if(nlevels(data[[j]])<2||nlevels(data[[j]])>=nrow(data))
      stop("Grouping requires repeated observations across groups")
    s <- slopes[[j]]
    if(length(s)&&(!is.character(s)||anyDuplicated(s)||!all(s %in% predictors)||
      !all(vapply(data[s],is.numeric,logical(1))))) stop("Use numeric fixed predictors as slopes")
    random <- c(random,paste0("(",paste(c("1",s),collapse=" + ")," | ",j,")"))
  }
  if(identical(family,"auto")) {
    if(plan$type[1] %in% c("binary","fraction")) stop("Specify a bounded model separately")
    family <- if(plan$type[1]=="count") {
      if(any(y==0)) "zip" else "poisson"
    } else if(all(y>=0)) {
      if(any(y==0)) "two_part" else "gamma"
    } else "gaussian"
  }
  laws <- c("gaussian","gamma","poisson","two_part","zip","zinb")
  if(length(family)!=1||!family %in% laws||
     (family=="gamma"&&any(y<=0))||
     (family %in% c("poisson","zip","zinb")&&any(y<0|y!=floor(y)))||
     (family=="two_part"&&any(y<0))) stop("Response outside family support")
  zero <- family %in% c("two_part","zip","zinb")
  if(zero&&!any(y==0)) stop("Zero component requires observed zeros")
  fam <- switch(family,gaussian=stats::gaussian(),gamma=stats::Gamma(link="log"),
    two_part=glmmTMB::ziGamma(link="log"),zinb=glmmTMB::nbinom2(),stats::poisson())
  rhs <- paste(c("1",predictors,random),collapse=" + ")
  form <- stats::as.formula(paste(outcome,"~",rhs))
  zi <- if(zero) stats::as.formula(paste("~",rhs)) else ~0
  result <- capture_fit(glmmTMB::glmmTMB(form,data=data,family=fam,ziformula=zi))
  fit <- result$fit
  notes <- result$notes
  vc <- lme4::VarCorr(fit)
  V <- list(cond=vc$cond,zi=vc$zi)
  boundary <- any(vapply(c(V$cond,V$zi),function(M)
    min(eigen(M,symmetric=TRUE,only.values=TRUE)$values)<1e-8,logical(1)))
  ok <- isTRUE(fit$fit$convergence==0)&&isTRUE(fit$sdr$pdHess)&&!boundary
  tab <- data.frame(family=family,converged=isTRUE(fit$fit$convergence==0),
    positive_hessian=isTRUE(fit$sdr$pdHess),boundary=boundary,
    status=if(ok&&!length(notes)) "ok" else "review",notes=paste(unique(notes),collapse=" / "))
  structure(list(model=fit,table=tab,data=data[cols],predictors=predictors,
    spec=list(outcome=outcome,person=person,item=item,slopes=slopes),
    variance=V,zero=zero,family=family),class="dsma_hierarchy")
}

hier_variance <- function(d,blocks) {
  v <- numeric(nrow(d))
  for(M in blocks) {
    Z <- matrix(1,nrow(d),ncol(M))
    if(ncol(M)>1) Z[,-1] <- as.matrix(d[colnames(M)[-1]])
    v <- v+rowSums((Z%*%M)*Z)
  }
  pmax(0,v)
}

hier_mean <- function(x,d,integrate) {
  eta <- stats::predict(x$model,newdata=d,type="link",re.form=NA)
  v <- if(integrate) hier_variance(d,x$variance$cond) else 0
  mu <- if(x$family=="gaussian") eta else exp(eta+v/2)
  if(x$zero) {
    # The DSMA constructor supplies an additive fixed design for both components.
    # Exclude fitted group modes before integrating over fresh random effects.
    coef_zi <- glmmTMB::fixef(x$model)$zi
    reference <- stats::model.matrix(x$model,component="zi")
    design <- stats::model.matrix(stats::reformulate(c("1",x$predictors)),rbind(x$data,d),
      contrasts.arg=attr(reference,"contrasts"))
    stopifnot(identical(colnames(design),names(coef_zi)))
    z <- drop(design[nrow(x$data)+seq_len(nrow(d)),,drop=FALSE] %*% coef_zi)
    prob <- stats::plogis(-z)
    if(integrate) {
      w <- hier_variance(d,x$variance$zi)
      for(i in which(w>0)) prob[i] <- stats::integrate(function(t)
        stats::plogis(-z[i]-sqrt(w[i])*t)*stats::dnorm(t),-Inf,Inf,
        rel.tol=1e-8)$value
    }
    mu <- mu*prob
  }
  if(any(!is.finite(mu))) stop("Cannot compute finite standardized predictions")
  mu
}

dsma_standardize <- function(x,variable,from,to,weights=NULL,integrate=TRUE) {
  if(!inherits(x,"dsma_hierarchy")||length(variable)!=1||
    !is.character(variable)||!variable %in% x$predictors||
    !is.logical(integrate)||length(integrate)!=1||is.na(integrate))
    stop("Choose one fixed predictor and a logical integration flag")
  n <- nrow(x$data)
  if(is.null(weights)) weights <- rep(1,n)
  check_numeric(weights,n)
  if(length(weights)!=n||any(weights<0)||sum(weights)<=0||!is.finite(sum(weights)))
    stop("Invalid standardization weights")
  getmean <- function(value) {
    d <- x$data
    ref <- d[[variable]]
    if(length(value)!=1||is.na(value)) stop("Use a scalar setting")
    if(is.factor(ref)||is.character(ref)) {
      if(!as.character(value) %in% as.character(ref)) stop("Unknown level")
      d[[variable]][] <- as.character(value)
    } else {
      if(!is.numeric(ref)||!is.numeric(value)||!is.finite(value)) stop("Use numeric settings")
      d[[variable]][] <- value
    }
    stats::weighted.mean(hier_mean(x,d,integrate),weights)
  }
  a <- getmean(from)
  b <- getmean(to)
  data.frame(variable=variable,from=as.character(from),to=as.character(to),
    baseline=a,alternative=b,difference=b-a,ratio=if(a>0&&b>=0) b/a else NA_real_,
    integrated=integrate,status=x$table$status)
}

capture_fit <- function(expr) {
  notes <- character()
  fit <- withCallingHandlers(expr,warning=function(w) {
    notes <<- c(notes,conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(fit=fit,notes=notes)
}
