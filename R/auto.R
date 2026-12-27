hurdle_audit <- function(data,outcome,predictors,person,item,folds,B,seed,slopes,marginal) {
  restore <- design_seed(seed,B)
  on.exit(restore())
  y <- data[[outcome]]
  g <- c(person,item)
  for(j in g) data[[j]] <- factor(data[[j]])
  id <- seq_along(y)
  mode <- if(length(g)==2) "crossed" else if(is.null(person)&&length(g)) "item" else "person"
  blocks <- dsma_design(if(is.null(person)) id else data[[person]],
    if(is.null(item)) id else data[[item]],mode,folds,seed)$splits
  f <- stats::as.formula(paste(outcome,"~",paste(c("1",predictors,
    random_terms(g,slopes)),collapse="+")))
  fit <- function(d) {
    positive <- d[[outcome]]>0
    stopifnot(any(!positive),sum(positive)>length(predictors)+1)
    z <- d
    z[[outcome]] <- as.numeric(positive)
    list(qual_fit(z,f,g,"binomial"),qual_fit(d[positive,,drop=FALSE],f,g,"gamma"))
  }
  predict_parts <- function(m,d,integrate=FALSE) {
    if(integrate) return(matrix(vapply(m,population_predict,numeric(nrow(d)),d=d),ncol=2))
    vapply(m,function(a) as.numeric(stats::predict(a,newdata=d,type="response",
      allow.new.levels=TRUE)),numeric(nrow(d))) |> matrix(ncol=2)
  }
  flags <- function(m) {
    a <- lapply(m,qual_checks)
    c(converged=a[[1]]$converged&&a[[2]]$converged,
      singular=a[[1]]$singular||a[[2]]$singular,
      identified=a[[1]]$identified&&a[[2]]$identified)
  }
  full <- fit(data)
  checks <- flags(full)
  mu <- predict_parts(full,data)
  phi <- stats::sigma(full[[2]])^2
  draws <- matrix(stats::rbinom(length(y)*B,1,mu[,1])*
    stats::rgamma(length(y)*B,shape=1/phi,scale=mu[,2]*phi),nrow=length(y))
  u <- dsma_ranks(y,draws)
  p <- rep(NA_real_,length(y))
  for(block in blocks) {
    m <- fit(data[block$train,,drop=FALSE])
    checks <- rbind(checks,flags(m))
    parts <- predict_parts(m,data[block$test,,drop=FALSE],marginal)
    p[block$test] <- parts[,1]*parts[,2]
  }
  ok <- all(checks[,1])&&!any(checks[,2])&&all(checks[,3])
  row <- data.frame(candidate="two_part",holdout=if(length(g)) mode else "row",
    converged=checks[1,1],singular=checks[1,2],identified=checks[1,3],
    rmse=sqrt(mean((checked_predictions(p)-y)^2)),pit_mean=mean(u),
    pit_tail=mean(u<.025|u>.975),status=if(ok) "ok" else "review",
    notes=if(ok) "" else "Inspect hurdle components and folds")
  list(table=row,predictions=list(two_part=p),residuals=list(two_part=u),splits=blocks)
}

dsma_auto <- function(data,outcome,models,type="auto",participant=NULL,stimulus=NULL,
                      folds=3L,B=99L,seed=1L,targets=NULL,slopes=list(),
                      marginal=FALSE,grouped_fraction=FALSE) {
  g <- c(participant,stimulus)
  vars <- unique(unlist(models,use.names=FALSE))
  cols <- c(outcome,vars,g)
  stopifnot(is.data.frame(data),length(outcome)==1,is.list(models),length(models)>0,
    !is.null(names(models)),!anyDuplicated(names(models)),all(nzchar(names(models))),
    !anyNA(names(models)),all(vapply(models,function(x) is.character(x)&&!anyDuplicated(x),logical(1))),
    !anyDuplicated(cols),!anyDuplicated(names(data)),all(cols%in%names(data)),
    all(make.names(cols)==cols),!any(cols=="."),!anyNA(data[cols]))
  y <- data[[outcome]]
  plan <- dsma_measure(y,type)
  dep <- dsma_dependence(data,participant,stimulus)
  fraction <- plan$candidate[1]=="fractional_logit"
  stopifnot(is.logical(marginal),length(marginal)==1,!is.na(marginal),
    is.logical(grouped_fraction),length(grouped_fraction)==1,!is.na(grouped_fraction),
    !marginal||(length(g)>0&&!fraction),is.list(slopes),
    !length(slopes)||(!fraction&&!is.null(names(slopes))&&!anyDuplicated(names(slopes))&&
      all(names(slopes)%in%g)&&all(vapply(slopes,function(s)
        is.character(s)&&length(s)>0&&!anyDuplicated(s)&&all(s%in%Reduce(intersect,models))&&
          all(vapply(data[s],is.numeric,logical(1))),logical(1)))))
  target <- if(fraction) "fractional mean" else if(marginal) "integrated new effects" else
    if(length(g)) "zero new effects" else "fixed"
  if(is.null(targets)) targets <- data.frame(estimand=rep("response mean",length(models)),
    scale=outcome,population="analysis rows",conditioning=target)
  stopifnot(is.data.frame(targets),nrow(targets)==length(models))
  compatible <- dsma_compatible(targets$estimand,targets$scale,targets$population,targets$conditioning)
  rows <- pred <- ranks <- list()
  splits <- NULL
  for(nm in names(models)) {
    alerts <- character()
    q <- tryCatch(withCallingHandlers({
      if(plan$candidate[1]=="two_part")
        hurdle_audit(data,outcome,models[[nm]],participant,stimulus,folds,B,seed,slopes,marginal)
      else qualify_engine(data,outcome,models[[nm]],participant,stimulus,type,NULL,folds,B,seed,
        slopes,marginal,grouped_fraction)
    },warning=function(w) {
      alerts <<- c(alerts,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) conditionMessage(e))
    if(is.character(q)) {
      rows[[nm]] <- data.frame(spec=nm,candidate=plan$candidate,holdout=NA_character_,
        converged=NA,singular=NA,identified=NA,rmse=NA_real_,pit_mean=NA_real_,
        pit_tail=NA_real_,status="failed",notes=q)
      next
    }
    if(!is.null(splits)) stopifnot(identical(splits,q$splits))
    splits <- q$splits
    a <- q$table
    if(length(alerts)) {
      a$status[a$status=="ok"] <- "review"
      a$notes <- paste(a$notes,paste(unique(alerts),collapse=" / "))
    }
    rows[[nm]] <- data.frame(spec=nm,a,row.names=NULL)
    fold <- integer(length(y))
    for(j in seq_along(splits)) fold[splits[[j]]$test] <- j
    for(k in names(q$predictions)) {
      key <- paste(nm,k,sep=" / ")
      p <- q$predictions[[k]]
      pred[[key]] <- data.frame(model=key,row=seq_along(y),fold,observed=y,predicted=p,error=y-p)
      if(!is.null(q$residuals[[k]])) ranks[[key]] <- data.frame(model=key,row=seq_along(y),
        rank=q$residuals[[k]])
    }
  }
  audit <- do.call(rbind,rows)
  audit$model <- paste(audit$spec,audit$candidate,sep=" / ")
  audit$eligible <- compatible & audit$status=="ok" & is.finite(audit$rmse)
  audit$rank <- NA_real_
  take <- audit$eligible
  audit$rank[take] <- rank(audit$rmse[take],ties.method="min")
  tab <- list(qualification=audit,measurement=plan,dependence=dep,
    targets=data.frame(spec=names(models),targets,compatible))
  plots <- c("qualification","membership_load")
  if(length(pred)) {
    tab$predictions <- do.call(rbind,pred)
    tab$scores <- do.call(rbind,lapply(pred,function(v)
      data.frame(model=v$model[1],RMSE=sqrt(mean(v$error^2)),MAE=mean(abs(v$error)),bias=mean(v$error))))
    tab$folds <- do.call(rbind,lapply(seq_along(splits),function(i) {
      s <- splits[[i]]
      data.frame(fold=i,train=length(s$train),test=length(s$test),excluded=s$excluded)
    }))
    plots <- c(plots,"model_rmse","calibration","heldout_errors")
  }
  if(length(ranks)) {
    tab$ranks <- do.call(rbind,ranks)
    plots <- c(plots,"rank_check")
  }
  diagnostic_flow("dsma_auto",list(data=data,outcome=outcome,models=models,type=type,
    participant=participant,stimulus=stimulus,folds=folds,B=B,seed=seed,targets=targets,
    slopes=slopes,marginal=marginal,grouped_fraction=grouped_fraction),
    data,tab,plots,c("Verify measurement and target labels. Only compatible fits passing numerical screens receive ranks.",
      paste("Prediction target:",target,". Conditional simulation ranks are descriptive."),
      "Use independent validation after selection. Scores include review fits."),seed)
}

dsma_misspecification <- function(n=120L,reps=100L,curvature=c(0,1),seed=1L,
                                    scenario=c("normal","heterogeneous","heavy_tail","interaction")) {
  restore <- design_seed(seed,reps)
  on.exit(restore())
  scenario <- match.arg(scenario)
  check_numeric(curvature,1)
  stopifnot(length(n)==1,n>=10,n==floor(n),reps>=2,!anyDuplicated(curvature))
  do.call(rbind,lapply(curvature,function(a) {
    scores <- replicate(reps,{
      x <- stats::rnorm(2*n)
      interaction <- scenario=="interaction"
      z <- if(interaction) stats::rnorm(2*n) else x
      noise <- switch(scenario,heterogeneous=stats::rnorm(2*n,sd=.2+abs(x)),
        heavy_tail=stats::rt(2*n,df=3)/sqrt(3),stats::rnorm(2*n))
      y <- x+a*x*z+noise
      X <- cbind(1,x,if(interaction) z,x*z)
      vapply((ncol(X)-1):ncol(X),function(k) {
        b <- stats::lm.fit(X[1:n,1:k],y[1:n])$coefficients
        sqrt(mean((y[-(1:n)]-X[-(1:n),1:k]%*%b)^2))
      },numeric(1))
    })
    delta <- scores[1,]-scores[2,]
    ans <- data.frame(curvature=a,n,reps,linear=mean(scores[1,]),quadratic=mean(scores[2,]),
      difference=mean(delta),mcse=stats::sd(delta)/sqrt(reps),quadratic_wins=mean(delta>0))
    if(scenario=="interaction") names(ans)[c(5,8)] <- c("interaction","interaction_wins")
    ans$scenario <- scenario
    ans
  }))
}
