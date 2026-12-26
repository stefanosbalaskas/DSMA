model_specs <- function(data,outcome,models) {
  stopifnot(is.data.frame(data),length(outcome)==1,is.list(models),length(models)>0,
    !is.null(names(models)),all(nzchar(names(models))),!anyDuplicated(names(models)))
  check_numeric(data[[outcome]],8)
  lapply(models,function(v) {
    stopifnot(is.character(v),!anyDuplicated(v),!outcome%in%v,all(v%in%names(data)),
      !anyNA(data[v]),all(make.names(c(outcome,v))==c(outcome,v)),!any(c(outcome,v)=="."))
    stats::reformulate(c("1",v),response=outcome)
  })
}

dsma_model_compare <- function(data,outcome,models,folds=5L,participant=NULL,
                               stimulus=NULL,level=.95,seed=1L) {
  risk_alpha(level)
  formulas <- model_specs(data,outcome,models)
  n <- nrow(data)
  stopifnot(length(participant)<=1,length(stimulus)<=1,
    all(c(participant,stimulus)%in%names(data)),!anyDuplicated(c(participant,stimulus)))
  mode <- if(is.null(stimulus)) "person" else if(is.null(participant)) "item" else "crossed"
  p <- if(is.null(participant)) seq_len(n) else data[[participant]]
  s <- if(is.null(stimulus)) seq_len(n) else data[[stimulus]]
  splits <- dsma_design(p,s,mode,folds,seed)$splits
  y <- data[[outcome]]
  scores <- predictions <- list()
  fit <- function(f,d) {
    m <- stats::lm(f,data=d,na.action=stats::na.fail)
    stopifnot(m$rank==length(stats::coef(m)),m$df.residual>0,stats::sigma(m)>0)
    m
  }
  for(nm in names(formulas)) {
    f <- formulas[[nm]]
    full <- fit(f,data)
    pred <- matrix(NA_real_,n,4)
    for(j in seq_along(splits)) {
      b <- splits[[j]]
      m <- fit(f,data[b$train,,drop=FALSE])
      pred[b$test,] <- cbind(j,stats::predict(m,data[b$test,,drop=FALSE],
        interval="prediction",level=level))
    }
    stopifnot(all(is.finite(pred)))
    err <- y-pred[,2]
    predictions[[nm]] <- data.frame(model=nm,row=seq_len(n),fold=pred[,1],
      observed=y,predicted=pred[,2],low=pred[,3],high=pred[,4],error=err)
    cal <- stats::lm.fit(cbind(1,pred[,2]),y)$coefficients
    scores[[nm]] <- data.frame(model=nm,AIC=stats::AIC(full),BIC=stats::BIC(full),
      RMSE=sqrt(mean(err^2)),MAE=mean(abs(err)),coverage=mean(y>=pred[,3]&y<=pred[,4]),
      intercept=cal[1],slope=cal[2],row.names=NULL)
  }
  tab <- list(scores=do.call(rbind,scores),predictions=do.call(rbind,predictions),
    folds=data.frame(fold=seq_along(splits),train=vapply(splits,function(b) length(b$train),integer(1)),
      test=vapply(splits,function(b) length(b$test),integer(1))))
  diagnostic_flow("dsma_model_compare",list(data=data,outcome=outcome,models=models,
    folds=folds,participant=participant,stimulus=stimulus,level=level,seed=seed),
    data,tab,c("model_rmse","model_mae","calibration","prediction_intervals"),
    "Gaussian OLS intervals assume independent errors. Grouped splits protect identity separation only. Use nested validation after tuning.",seed)
}

dsma_validation <- function(data,outcome,predictors,folds=5L,participant=NULL,
                            stimulus=NULL,level=.95,seed=1L) {
  a <- dsma_model_compare(data,outcome,list(candidate=predictors),folds,participant,stimulus,level,seed)
  a$constructor <- "dsma_validation"
  a$inputs$models <- NULL
  a$inputs$predictors <- predictors
  a$plots <- c("calibration","prediction_intervals","prediction_error")
  a
}

dsma_conclusions <- function(intervals,margin=0) {
  check_numeric(margin,1)
  stopifnot(length(margin)==1,margin>=0,is.data.frame(intervals),nrow(intervals)>0,
    all(c("label","estimate","low","high")%in%names(intervals)),!anyNA(intervals$label),
    !anyDuplicated(intervals$label))
  for(v in c("estimate","low","high")) check_numeric(intervals[[v]],nrow(intervals))
  stopifnot(all(intervals$low<=intervals$estimate & intervals$estimate<=intervals$high))
  d <- intervals
  d$decision <- with(d,ifelse(low>margin,"above",ifelse(high< -margin,"below",
    ifelse(low>= -margin & high<=margin,"inside","uncertain"))))
  key <- unique(d$decision)
  conclusion <- if(length(key)==1) key else "sensitive"
  diagnostic_flow("dsma_conclusions",list(intervals=intervals,margin=margin),d,
    list(intervals=d,decision=data.frame(conclusion,margin)),
    c("forest","decisions"),"Use comparable estimands, units and interval levels. Agreement is descriptive.")
}

dsma_sensitivity <- function(data,outcome,term,models,margin=0,level=.95) {
  risk_alpha(level)
  forms <- model_specs(data,outcome,models)
  stopifnot(length(term)==1)
  tab <- do.call(rbind,lapply(names(forms),function(nm) {
    m <- stats::lm(forms[[nm]],data)
    b <- stats::coef(m)
    stopifnot(term%in%names(b),m$rank==length(b),m$df.residual>0,
      all(stats::hatvalues(m)<1-1e-10))
    se <- sqrt(c(stats::vcov(m)[term,term],sandwich::vcovHC(m,type="HC3")[term,term]))
    radius <- stats::qt((1+level)/2,m$df.residual)*se
    data.frame(label=paste(nm,c("OLS","HC3")),estimate=unname(b[term]),se,
      low=unname(b[term])-radius,high=unname(b[term])+radius)
  }))
  a <- dsma_conclusions(tab,margin)
  a$constructor <- "dsma_sensitivity"
  a$inputs <- list(data=data,outcome=outcome,term=term,models=models,margin=margin,level=level)
  a$n <- a$metadata$n <- nrow(data)
  a
}

dsma_multilevel <- function(data,outcome,participant,stimulus,predictors=character(),
                            slopes=list(),dispersion=NULL,family="gaussian",df=5,level=.95) {
  risk_alpha(level)
  z <- dsma_sparse(data,outcome,participant,stimulus,predictors,slopes,dispersion,family,df)
  m <- z$model
  b <- z$coefficients$cond
  se <- sqrt(diag(stats::vcov(m)$cond))
  radius <- stats::qnorm((1+level)/2)*se
  random <- lme4::ranef(m)$cond
  re <- do.call(rbind,lapply(names(random),function(g) {
    vals <- random[[g]]
    do.call(rbind,lapply(names(vals),function(v)
      data.frame(group=g,id=rownames(vals),term=v,estimate=vals[[v]])))
  }))
  tab <- list(intervals=data.frame(label=names(b),estimate=b,se,low=b-radius,high=b+radius),
    random=re,diagnostics=data.frame(status=z$status,notes=paste(z$notes,collapse=" / ")))
  diagnostic_flow("dsma_multilevel",list(data=data,outcome=outcome,participant=participant,
    stimulus=stimulus,predictors=predictors,slopes=slopes,dispersion=dispersion,
    family=family,df=df,level=level),data,tab,c("coefficients","random_effects"),
    c("Conditional modes are shrunken estimates. Wald intervals are on the linear predictor scale.",z$notes))
}
