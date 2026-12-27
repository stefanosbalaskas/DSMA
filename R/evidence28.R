dsma_distribution_candidates <- function(x,type=c("continuous","count"),families=NULL) {
  check_numeric(x,8)
  type <- match.arg(type)
  count <- type=="count"
  if(count) stopifnot(all(x>=0 & x==floor(x)))
  allowed <- if(count) c("pois","geom","nbinom") else c("norm","lnorm","gamma","weibull","exp")
  if(is.null(families)) families <- allowed
  stopifnot(is.character(families),length(families)>0,!anyDuplicated(families),all(families%in%allowed))
  ok <- count | families=="norm" | all(x>0)
  data.frame(family=families,eligible=ok,reason=ifelse(ok,"eligible","requires positive values"))
}

split28 <- function(x,i,j,folds,seed) {
  reset <- design_seed(seed,folds)
  on.exit(reset())
  stopifnot(folds>=2)
  n <- length(x)
  if(is.null(i)&&is.null(j)) i <- seq_len(n)
  divide <- function(g) {
    if(is.null(g)) return(rep(1L,n))
    stopifnot(max(g)>=folds)
    sample(rep_len(seq_len(folds),max(g)))[g]
  }
  a <- divide(i)
  b <- divide(j)
  cells <- interaction(a,b,drop=TRUE)
  lapply(split(seq_len(n),cells),function(test) {
    train <- (is.null(i)|a!=a[test[1]]) & (is.null(j)|b!=b[test[1]])
    list(train=which(train),test=test)
  })
}

score28 <- function(x,f) {
  a <- fit_one(x,f)
  p <- c(.05,.95)
  c(KS=a$ks,tail=max(abs(q28(x,p)-a$q(p)))/stats::sd(x),logLik=a$ll)
}

stability28 <- function(x,plan,idx,limits) {
  fs <- plan$family[plan$eligible]
  score <- matrix(NA_real_,length(idx),length(fs),dimnames=list(NULL,fs))
  pass <- score
  for(j in seq_along(fs)) for(b in seq_along(idx)) {
    y <- x[idx[[b]]]
    if(length(y)<8) next
    s <- tryCatch(score28(y,fs[j]),error=function(e) rep(NA_real_,3))
    score[b,j] <- s[1]
    pass[b,j] <- s[1]<=limits[1] & s[2]<=limits[2]
  }
  common <- rowSums(is.finite(score))==length(fs)
  votes <- numeric(length(fs))
  for(k in which(common)) {
    win <- score[k,]==min(score[k,])
    votes <- votes+win/sum(win)
  }
  valid <- colSums(is.finite(score))
  data.frame(family=fs,valid=valid,B=rep(length(idx),length(fs)),common=rep(sum(common),length(fs)),
    win=votes/ifelse(sum(common)>0,sum(common),NA_real_),
    pass=colSums(pass,na.rm=TRUE)/ifelse(valid>0,valid,NA_real_),row.names=NULL)
}

limits28 <- function(limits) {
  check_numeric(limits,3)
  stopifnot(length(limits)==3,all(limits>=0))
  unname(limits)
}

dsma_distribution_stability <- function(x,type="continuous",families=NULL,
    participant=NULL,stimulus=NULL,B=199L,seed=1L,limits=c(.15,.5,.05)) {
  plan <- dsma_distribution_candidates(x,type,families)
  stopifnot(any(plan$eligible))
  stability28(x,plan,indices28(x,participant,stimulus,B,seed),limits28(limits))
}

evidence28 <- function(x,plan,idx,splits,limits) {
  stopifnot(any(plan$eligible))
  tab <- stability28(x,plan,idx,limits)
  results <- lapply(tab$family,function(f) {
    fit <- tryCatch(score28(x,f),error=function(e) rep(NA_real_,3))
    loss <- rep(NA_real_,length(x))
    for(s in splits) {
      if(length(s$train)>=4)
        loss[s$test] <- tryCatch(-fit_one(x[s$train],f)$logp(x[s$test]),error=function(e) NA_real_)
    }
    data.frame(KS=fit[1],tail=fit[2],logLik=fit[3],tested=sum(is.finite(loss)),
      logloss=mean(loss),row.names=NULL)
  })
  list(table=cbind(tab,do.call(rbind,results)),limits=limits,plan=plan,splits=splits)
}

dsma_distribution_evidence <- function(x,type="continuous",families=NULL,
    participant=NULL,stimulus=NULL,B=199L,folds=3L,seed=1L,limits=c(.15,.5,.05)) {
  plan <- dsma_distribution_candidates(x,type,families)
  idx <- indices28(x,participant,stimulus,B,seed)
  splits <- split28(x,axis28(x,participant),axis28(x,stimulus),folds,seed)
  evidence28(x,plan,idx,splits,limits28(limits))
}

dsma_distribution_decision <- function(evidence) {
  a <- evidence$table
  lim <- limits28(evidence$limits)
  stopifnot(is.data.frame(a),nrow(a)>0)
  reliable <- a$B>=19 & a$valid>=.8*a$B & is.finite(a$pass) &
    is.finite(a$KS)&is.finite(a$tail)&is.finite(a$logloss)
  ok <- reliable & a$KS<=lim[1] & a$tail<=lim[2] & a$pass>=.5
  a$gap <- a$logloss-min(c(a$logloss[ok],Inf))
  a$gap[!is.finite(a$gap)] <- NA_real_
  a$retained <- ok & a$gap<=lim[3]
  a$status <- ifelse(!reliable,"unresolved",ifelse(a$retained,"retain",
    ifelse(!ok,"shape or stability","predictive gap")))
  kept <- a$family[a$retained]
  state <- if(!all(reliable)) "insufficient" else if(!length(kept)) "none" else
    if(length(kept)==1) "one" else "multiple"
  list(state=state,retained=kept,table=a)
}
