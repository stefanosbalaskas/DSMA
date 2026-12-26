little_test <- function(X) {
  X <- scale(X)
  n <- nrow(X)
  k <- ncol(X)
  mu <- colMeans(X,na.rm=TRUE)
  V <- diag(k)
  patterns <- split(seq_len(n),apply(is.na(X),1,paste,collapse=""))
  for(it in 1:500) {
    filled <- X
    uncertainty <- matrix(0,k,k)
    for(idx in patterns) {
      mis <- is.na(X[idx[1],])
      obs <- !mis
      if(any(mis)) {
        gain <- V[mis,obs,drop=FALSE]%*%solve(V[obs,obs,drop=FALSE])
        filled[idx,mis] <- sweep(sweep(X[idx,obs,drop=FALSE],2,mu[obs])%*%t(gain),
          2,mu[mis],"+")
        uncertainty[mis,mis] <- uncertainty[mis,mis,drop=FALSE]+length(idx)*
          (V[mis,mis,drop=FALSE]-gain%*%V[obs,mis,drop=FALSE])
      }
    }
    m <- colMeans(filled)
    S <- (crossprod(sweep(filled,2,m))+uncertainty)/n
    change <- max(abs(c(m-mu,S-V)))
    mu <- m
    V <- S
    if(change<1e-8) break
  }
  stopifnot(change<1e-8,min(eigen(V,symmetric=TRUE,only.values=TRUE)$values)>1e-9)
  terms <- vapply(patterns,function(idx) {
    j <- !is.na(X[idx[1],])
    diff <- colMeans(X[idx,j,drop=FALSE])-mu[j]
    c(length(idx)*sum(diff*solve(V[j,j,drop=FALSE],diff)),sum(j))
  },numeric(2))
  statistic <- sum(terms[1,])
  df <- sum(terms[2,])-k
  stopifnot(df>0)
  data.frame(statistic,df,p=stats::pchisq(statistic,df,lower.tail=FALSE),iterations=it)
}

dsma_missingness <- function(data,variables=names(data),group=NULL,participant=NULL,
                             stimulus=NULL,predictors=NULL,bounds=NULL,
                             delta=-2:2,threshold=NULL,completed=NULL,mcar=FALSE) {
  ids <- unique(c(group,participant,stimulus))
  stopifnot(length(variables)>0,all(c(variables,ids,predictors)%in%names(data)),
    !anyDuplicated(variables),!anyNA(data[c(ids,predictors)]))
  mask <- is.na(data[variables])
  patterns <- apply(mask,1,function(x) paste(as.integer(x),collapse=""))
  tab <- list(missing=data.frame(variable=variables,count=colSums(mask),rate=colMeans(mask)),
    patterns=as.data.frame(table(patterns)),
    sequence=data.frame(row=seq_len(nrow(data)),pattern=patterns,
      intermittent=apply(mask,1,function(x) any(diff(as.integer(x))<0))))
  plots <- c("rates","patterns")
  if(length(ids)) {
    tab$by_group <- do.call(rbind,lapply(ids,function(v) {
      id <- design_id(data[[v]],nrow(data))
      rate <- rowsum(mask*1,id)/tabulate(id)
      data.frame(axis=v,level=as.character(unique(data[[v]])),n=tabulate(id),rate,
        row.names=NULL)
    }))
    plots <- c(plots,"groups")
  }
  if(mcar) {
    X <- as.matrix(data[variables])
    stopifnot(is.numeric(X),ncol(X)>=2,all(colSums(!mask)>2),
      sum(stats::complete.cases(X))>ncol(X))
    tab$little <- little_test(X[rowSums(!mask)>0,,drop=FALSE])
  }
  y <- data[[variables[1]]]
  pr <- NULL
  if(length(predictors)) {
    stopifnot(anyNA(y),!variables[1]%in%predictors,!any(predictors==".observed"))
    d <- data[predictors]
    d$.observed <- !is.na(y)
    m <- stats::glm(.observed~.,family=stats::binomial(),data=d)
    pr <- stats::fitted(m)
    stopifnot(m$converged,all(is.finite(stats::coef(m))),all(pr>0&pr<1))
    tab$response <- data.frame(term=names(stats::coef(m)),log_odds=stats::coef(m))
    tab$weights <- data.frame(row=seq_along(y),probability=pr,
      weight=ifelse(is.na(y),NA_real_,1/pr))
    plots <- c(plots,"weights")
  }
  if(!is.null(bounds)) {
    strata <- if(is.null(group)) NULL else data[[group]]
    z <- dsma_missing(y,bounds,strata,pr,delta,threshold)
    tab$means <- data.frame(observed=z$observed,mar=z$mar,ipw=z$ipw,
      effective_n=z$effective_n,lower=z$bounds[1],upper=z$bounds[2],tipping=z$tipping_delta)
    tab$shift <- z$sensitivity
    plots <- c(plots,"shift")
  }
  if(!is.null(completed)) {
    ok <- !is.na(y)
    stopifnot(all(vapply(completed,function(v) is.numeric(v)&&length(v)==length(y)&&
      all(is.finite(v))&&all(v[ok]==y[ok]),logical(1))))
    pool <- dsma_pool(completed)
    tab$pooled <- data.frame(estimate=pool$estimate,se=pool$se,low=pool$interval[1],
      high=pool$interval[2],observed=mean(y,na.rm=TRUE))
  }
  diagnostic_flow("dsma_missingness",list(data=data,variables=variables,group=group,
    participant=participant,stimulus=stimulus,predictors=predictors,bounds=bounds,
    delta=delta,threshold=threshold,completed=completed,mcar=mcar),data,tab,plots,
    "The first variable is the response. Column order defines intermittency. Observations alone cannot establish MAR.")
}
