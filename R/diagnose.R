diagnostic_flow <- function(fun,args,data,tables,plots,notes,seed=1L) {
  a <- flow_result(data,tables,plots=plots,notes=notes,seed=seed)
  a$constructor <- fun
  a$inputs <- args
  a$diagnostic <- TRUE
  a
}

dsma_regression <- function(data,outcome,predictors,family="gaussian",
                            ordered=FALSE,cluster=NULL) {
  cols <- c(outcome,predictors,cluster)
  stopifnot(is.data.frame(data),length(outcome)==1,length(predictors)>0,
    all(cols%in%names(data)),all(make.names(cols)==cols),!any(cols=="."),
    !anyDuplicated(c(outcome,predictors)),length(cluster)<=1,
    family%in%c("gaussian","binomial","poisson","gamma"))
  keep <- stats::complete.cases(data[cols])
  d <- data[keep,,drop=FALSE]
  f <- stats::reformulate(predictors,response=outcome)
  fit <- if(family=="gaussian") stats::lm(f,d) else
    stats::glm(f,data=d,family=switch(family,binomial=stats::binomial(),
      poisson=stats::poisson(),gamma=stats::Gamma(link="log")))
  id <- if(!is.null(cluster)) d[[cluster]] else NULL
  a <- dsma_assumptions(fit,ordered,id)
  a$tables$cases$row <- which(keep)
  a$tables$sample <- data.frame(total=nrow(data),analysed=sum(keep),excluded=sum(!keep))
  a$register <- data.frame(step=names(a$tables),status="computed")
  a$constructor <- "dsma_regression"
  a$inputs <- list(data=data,outcome=outcome,predictors=predictors,family=family,
    ordered=ordered,cluster=cluster)
  a$n <- a$metadata$n <- nrow(data)
  a
}

dsma_assumptions <- function(model,ordered=FALSE,cluster=NULL) {
  stopifnot(is.logical(ordered),length(ordered)==1,!is.na(ordered))
  mixed <- inherits(model,c("merMod","glmmTMB"))
  ordinary <- inherits(model,"lm")&&!inherits(model,"glm")
  stopifnot(mixed||inherits(model,"lm"))
  d <- stats::model.frame(model)
  y <- stats::model.response(d)
  n <- nrow(d)
  stopifnot(is.numeric(y),is.null(dim(y)),n>=8,!anyNA(d))
  mu <- as.numeric(stats::fitted(model))
  r <- as.numeric(stats::residuals(model,type="pearson"))
  stopifnot(length(mu)==n,length(r)==n,all(is.finite(c(mu,r))),stats::sd(r)>0)
  cases <- data.frame(row=seq_len(n),id=rownames(d),observed=y,fitted=mu,residual=r)
  tab <- list(cases=cases,fit=data.frame(n=n,rmse=sqrt(mean((y-mu)^2)),
    pearson_ratio=sum(r^2)/stats::df.residual(model),observed_zeros=sum(y==0)))
  plots <- c("residuals","residual_qq","scale_location","residual_hist","observed")
  notes <- "Inspect design dependence separately. Residual plots are descriptive."
  if(mixed) {
    stopifnot(!ordered,is.null(cluster))
    V <- lme4::VarCorr(model)
    if(inherits(model,"glmmTMB")) {
      V <- V$cond
      valid <- isTRUE(model$fit$convergence==0)&&isTRUE(model$sdr$pdHess)
    } else valid <- is.null(model@optinfo$conv$lme4$messages)
    tab$random <- data.frame(group=names(V),minimum_eigenvalue=vapply(V,function(v)
      min(eigen(v,symmetric=TRUE,only.values=TRUE)$values),numeric(1)),converged=valid)
    notes <- c(notes,"Check near-zero random eigenvalues. Mixed-model deletion diagnostics require refitting.")
  } else {
    X <- stats::model.matrix(model)
    k <- ncol(X)
    stopifnot(model$rank==k,n>k+2,k>=2,all(X[,1]==1),is.null(model$na.action),
      is.null(model$offset),!ordered||ordinary)
    if(ordinary) stopifnot(is.null(model$weights)) else
      stopifnot(isTRUE(model$converged),all(model$prior.weights==1))
    h <- stats::hatvalues(model)
    stopifnot(all(h<1-1e-10))
    cook <- stats::cooks.distance(model)
    dfb <- stats::dfbetas(model)
    stu <- stats::rstudent(model)
    tab$cases <- data.frame(cases,hat=h,cook=cook,studentized=stu,
      max_dfbeta=apply(abs(dfb),1,max),flag=h>2*k/n|cook>4/n|abs(stu)>3)
    tab$dfbetas <- data.frame(row=seq_len(n),dfb)
    plots <- c(plots,"leverage","cook","dfbetas","studentized")
    z <- scale(X[,-1,drop=FALSE])
    R <- crossprod(z)/(n-1)
    tab$collinearity <- data.frame(term=colnames(z),vif=diag(solve(R)))
    assignment <- attr(X,"assign")[-1]
    groups <- unique(assignment)
    logdet <- function(x) if(nrow(x)) as.numeric(determinant(x,logarithm=TRUE)$modulus) else 0
    tab$gvif <- do.call(rbind,lapply(groups,function(j) {
      selected <- assignment==j
      gv <- exp(logdet(R[selected,selected,drop=FALSE])+
        logdet(R[!selected,!selected,drop=FALSE])-logdet(R))
      data.frame(term=attr(stats::terms(model),"term.labels")[j],df=sum(selected),
        gvif=gv,adjusted=gv^(1/(2*sum(selected))))
    }))
    ev <- eigen(R,symmetric=TRUE,only.values=TRUE)$values
    tab$condition <- data.frame(index=sqrt(max(ev)/ev))
    robust <- if(is.null(cluster)) sandwich::vcovHC(model,type="HC3") else {
      g <- design_id(cluster,n)
      stopifnot(max(g)>1)
      sandwich::vcovCL(model,cluster=g,type="HC1")
    }
    tab$coefficients <- data.frame(term=colnames(X),estimate=stats::coef(model),
      model_se=sqrt(diag(stats::vcov(model))),robust_se=sqrt(diag(robust)))
    if(ordinary) {
      tests <- list(BP=lmtest::bptest(model),RESET=lmtest::resettest(model))
      aux <- function(A) {
        fit <- stats::lm.fit(A,r^2)
        value <- n*(1-sum(fit$residuals^2)/sum((r^2-mean(r^2))^2))
        c(statistic=value,p=stats::pchisq(value,fit$rank-1,lower.tail=FALSE))
      }
      if(ordered) tests <- c(tests,list(DW=lmtest::dwtest(model,alternative="two.sided"),
        BG=lmtest::bgtest(model),GQ=lmtest::gqtest(model)))
      test <- t(vapply(tests,function(t) unname(c(t$statistic,t$p.value)),numeric(2)))
      pairs <- which(upper.tri(R,diag=TRUE),arr.ind=TRUE)
      W <- cbind(X,z[,pairs[,1],drop=FALSE]*z[,pairs[,2],drop=FALSE])
      if(qr(W)$rank<n) test <- rbind(test,White=aux(W))
      tab$tests <- data.frame(test=rownames(test),statistic=test[,1],p=test[,2],
        holm=stats::p.adjust(test[,2],"holm"))
      tab$design <- data.frame(X[,-1,drop=FALSE])
      tab$partial <- data.frame(sweep(X[,-1,drop=FALSE],2,stats::coef(model)[-1],"*")+r)
      plots <- c(plots,"partial")
    } else {
      law <- stats::family(model)$family
      if(law%in%c("poisson","binomial"))
        tab$fit$expected_zeros <- sum(switch(law,poisson=exp(-mu),binomial=1-mu))
    }
    notes <- c(notes,"Flags trigger review only. Model-based diagnostic p-values assume independent errors under their nulls.")
  }
  diagnostic_flow("dsma_assumptions",list(model=model,ordered=ordered,cluster=cluster),
    d,tab,plots,notes)
}

dsma_relationships <- function(data,variables,method="spearman") {
  stopifnot(length(variables)>=2,method%in%c("pearson","spearman","kendall"))
  flow_values(data,variables)
  pairs <- utils::combn(variables,2,simplify=FALSE)
  rows <- do.call(rbind,lapply(pairs,function(v) {
    d <- stats::na.omit(data[v])
    stopifnot(nrow(d)>=4,all(vapply(d,stats::sd,numeric(1))>0))
    a <- stats::cor.test(d[[1]],d[[2]],method=method,exact=FALSE)
    data.frame(first=v[1],second=v[2],n=nrow(d),estimate=unname(a$estimate),p=a$p.value)
  }))
  rows$holm <- stats::p.adjust(rows$p,"holm")
  diagnostic_flow("dsma_relationships",list(data=data,variables=variables,method=method),
    data,list(associations=rows),c("correlations","pairs"),
    "Pairwise complete samples can differ. Tests assume independent rows.")
}
