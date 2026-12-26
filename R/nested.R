dsma_nested <- function(data,outcome,person,item,learners,
                        mode=c("person","item","crossed"),outer=3L,
                        inner=3L,seed=1L) {
  mode <- match.arg(mode)
  restore <- design_seed(seed,outer)
  on.exit(restore())
  if(!is.data.frame(data)||anyDuplicated(names(data))||!is.character(outcome)||
     length(outcome)!=1||!outcome %in% names(data)||!is.list(learners)||
     !length(learners)||is.null(names(learners))||anyNA(names(learners))||
     any(!nzchar(names(learners)))||anyDuplicated(names(learners))||
     !all(vapply(learners,is.function,logical(1)))) stop("Check outcome and named learners")
  y <- data[[outcome]]
  check_numeric(y,nrow(data))
  design_id(person,nrow(data))
  design_id(item,nrow(data))
  plan <- dsma_design(person,item,mode,outer,seed)
  inputs <- data[setdiff(names(data),outcome)]
  run <- function(fun,tr,te) {
    pred <- fun(data[tr,,drop=FALSE],inputs[te,,drop=FALSE])
    check_numeric(pred,length(te))
    if(length(pred)!=length(te)) stop("Return one prediction per held-out row")
    pred
  }
  prediction <- rep(NA_real_,length(y))
  register <- splits <- list()
  for(j in seq_along(plan$splits)) {
    block <- plan$splits[[j]]
    train <- block$train
    test <- block$test
    sub <- dsma_design(person[train],item[train],mode,inner,
      (as.double(seed)+j)%%2147483647)
    folds <- lapply(sub$splits,function(b) list(train=train[b$train],test=train[b$test]))
    splits[[j]] <- list(train=train,test=test,inner=folds)
    scores <- vapply(learners,function(fun) {
      loss <- vapply(folds,function(b) {
        z <- run(fun,b$train,b$test)
        sum((y[b$test]-z)^2)
      },numeric(1))
      sqrt(sum(loss)/length(train))
    },numeric(1))
    if(any(!is.finite(scores))) stop("Nonfinite validation loss")
    winner <- which.min(scores)
    prediction[test] <- run(learners[[winner]],train,test)
    register[[j]] <- data.frame(block=j,learner=names(scores),
      inner_rmse=unname(scores),selected=seq_along(scores)==winner,
      train=length(train),test=length(test),excluded=block$excluded)
  }
  list(rows=do.call(rbind,register),prediction=prediction,
       rmse=sqrt(mean((prediction-y)^2)),splits=splits,mode=mode,seed=seed)
}
