random_terms <- function(g,slopes) {
  vapply(g,function(key) paste0("(",paste(c("1",slopes[[key]]),collapse="+"),"|",key,")"),
    character(1),USE.NAMES=FALSE)
}

dsma_marginal <- function(eta,variance,link=c("logit","log","identity")) {
  link <- match.arg(link)
  check_numeric(eta,1)
  check_numeric(variance,1)
  stopifnot(length(variance)%in%c(1,length(eta)),all(variance>=0))
  if(link=="identity") return(eta)
  if(link=="log") return(exp(eta+variance/2))
  vapply(seq_along(eta),function(j) {
    s <- sqrt(variance[1+(j-1)%%length(variance)])
    stats::integrate(function(z) stats::plogis(eta[j]+s*z)*stats::dnorm(z),
      -Inf,Inf,rel.tol=1e-10,abs.tol=1e-13)$value
  },numeric(1))
}

population_predict <- function(fit,d) {
  eta <- as.numeric(stats::predict(fit,newdata=d,re.form=NA,type="link",allow.new.levels=TRUE))
  variance <- numeric(nrow(d))
  for(V in lme4::VarCorr(fit)) {
    Z <- cbind(1,as.matrix(d[colnames(V)[-1]]))
    variance <- variance+rowSums((Z%*%V)*Z)
  }
  dsma_marginal(eta,pmax(0,variance),stats::family(fit)$link)
}

dsma_fractional <- function(data,outcome,predictors,participant=NULL,stimulus=NULL,level=.95) {
  risk_alpha(level)
  keys <- c(participant,stimulus)
  dep <- dsma_dependence(data,participant,stimulus)
  stopifnot(length(keys)>0,!any(keys%in%c(outcome,predictors)),min(dep$units)>1,
    length(predictors)>0,all(data[[outcome]]>=0 & data[[outcome]]<=1))
  f <- model_specs(data,outcome,list(mean=predictors))[[1]]
  fit <- stats::glm(f,data=data,family=stats::quasibinomial())
  stopifnot(fit$converged,!fit$boundary,fit$rank==length(stats::coef(fit)))
  V <- sandwich::vcovCL(fit,cluster=data[keys],type="HC1",cadjust=TRUE)
  b <- stats::coef(fit)
  stopifnot(all(is.finite(V)),all(diag(V)>0))
  se <- sqrt(diag(V))
  df <- min(dep$units)-1
  radius <- stats::qt((1+level)/2,df)*se
  data.frame(label=names(b),estimate=unname(b),se=unname(se),df,
    low=unname(b-radius),high=unname(b+radius))
}
