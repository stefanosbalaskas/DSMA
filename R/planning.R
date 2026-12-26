dsma_sparse <- function(data,outcome,participant,stimulus,predictors=character(),
                        slopes=list(),dispersion=NULL,family="gaussian",df=5) {
  groups <- c(participant,stimulus)
  vars <- c(outcome,groups,predictors,dispersion)
  stopifnot(is.data.frame(data),length(groups)==2,length(outcome)==1,
    !anyDuplicated(c(groups,outcome,predictors)),all(make.names(vars)==vars),
    !any(vars=="."),all(vars %in% names(data)),!anyNA(data[vars]),
    is.numeric(data[[outcome]]),all(is.finite(data[[outcome]])),
    !length(slopes)||(!is.null(names(slopes))&&all(names(slopes)%in%groups)),
    all(unlist(slopes)%in%predictors),length(df)==1,is.finite(df),df>2,
    !length(dispersion)||family%in%c("gaussian","student","gamma","nbinom2"))
  random <- vapply(groups,function(g) {
    data_id <- design_id(data[[g]],nrow(data))
    stopifnot(max(data_id)>1,max(data_id)<nrow(data))
    paste0("(",paste(c("1",slopes[[g]]),collapse="+"),"|",g,")")
  },character(1))
  families <- list(gaussian=stats::gaussian(),student=glmmTMB::t_family(),
    gamma=stats::Gamma(link="log"),poisson=stats::poisson(),
    nbinom2=glmmTMB::nbinom2(),binomial=stats::binomial())
  stopifnot(length(family)==1,family%in%names(families))
  args <- list(formula=stats::as.formula(paste(outcome,"~",
    paste(c("1",predictors,random),collapse="+"))),data=data,
    family=families[[family]],dispformula=stats::reformulate(c("1",dispersion)),
    REML=family=="gaussian",sparseX=c(cond=TRUE))
  if(family=="student") {
    args$start <- list(psi=log(df))
    args$map <- list(psi=factor(NA))
  }
  z <- capture_fit(do.call(glmmTMB::glmmTMB,args))
  m <- z$fit
  ok <- isTRUE(m$fit$convergence==0)&&isTRUE(m$sdr$pdHess)&&!length(z$notes)
  list(model=m,coefficients=lme4::fixef(m),variance=lme4::VarCorr(m),
       notes=z$notes,converged=ok,status=c("review","ok")[1L+ok])
}

dsma_selection <- function(y,grid=seq(-2,2,.25),stratum=rep(1,length(y)),threshold=0) {
  check_numeric(grid,2)
  stopifnot(is.numeric(y),is.null(dim(y)),all(is.na(y)|is.finite(y)),all(diff(grid)>0))
  groups <- split(y,design_id(stratum,length(y)))
  calc <- function(x) {
    a <- x[!is.na(x)]
    stopifnot(length(a)>0)
    vapply(grid,function(g) {
      w <- exp(g*(a-a[which.max(g*a)]))
      sum(a)+sum(is.na(x))*stats::weighted.mean(a,w)
    },numeric(1))
  }
  estimate <- Reduce("+",lapply(groups,calc))/length(y)
  list(rows=data.frame(grid,estimate),tipping=dsma_tipping(grid,estimate,threshold),
       observed=mean(y,na.rm=TRUE))
}

dsma_boundary_test <- function(y,person,item,component=c("person","item"),value=0) {
  component <- match.arg(component)
  check_numeric(value,1)
  stopifnot(length(value)==1,value==0)
  d <- cross_design(y,person,item)
  nuisance <- list(person=d$B,item=d$A)[[component]]
  df <- ncol(d$A)+ncol(d$B)-1-ncol(nuisance)
  ss <- sum(qr.resid(qr(nuisance),d$u)^2)-d$rss
  Fstat <- max(0,ss/df)/(d$rss/d$df)
  data.frame(component,Fstat,df1=df,df2=d$df,
    p=stats::pf(Fstat,df,d$df,lower.tail=FALSE))
}

dsma_power <- function(people,items,effect,variance=c(1,1,1),B=2000L,
                       alpha=.05,target=.8,seed=1L) {
  risk_alpha(alpha)
  risk_alpha(target)
  check_numeric(effect,1)
  check_numeric(variance,3)
  sizes <- c(people,items)
  check_numeric(sizes,2)
  stopifnot(length(people)>0,length(items)>0,all(sizes>=2 & sizes==floor(sizes)),
    length(effect)==1,length(variance)==3,all(variance>=0),variance[3]>0)
  restore <- design_seed(seed,B)
  on.exit(restore())
  grid <- expand.grid(people=unique(people),items=unique(items))
  rows <- do.call(rbind,lapply(seq_len(nrow(grid)),function(j) {
    p <- grid$people[j]
    i <- grid$items[j]
    nu <- c(p-1,i-1,(p-1)*(i-1))
    mu <- variance[3]+variance*c(i,p,0)
    ms <- matrix(stats::rchisq(3*B,nu)*mu/nu,3)
    v <- ms[1,]+ms[2,]-ms[3,]
    df <- v^2/colSums(ms^2/nu)
    valid <- v>0 & df>=2
    radius <- stats::qt(1-alpha/2,pmax(2,df))*sqrt(pmax(0,v)/(p*i))
    z <- stats::rnorm(B,sd=sqrt(sum(variance/c(p,i,p*i))))
    power <- mean(valid & abs(z+effect)>radius)
    data.frame(people=p,items=i,cells=p*i,power,mcse=sqrt(power*(1-power)/B),
      null_rate=mean(valid & abs(z)>radius),review=mean(!valid))
  }))
  eligible <- rows[rows$power>=target,,drop=FALSE]
  list(rows=rows,minimum=utils::head(eligible[order(eligible$cells),,drop=FALSE],1),
       B=B,seed=seed,alpha=alpha,target=target)
}
