flow_result <- function(data,tables,values=list(),plots="missing",notes=character(),seed=1L) {
  a <- dsma_audit(data,steps=list(Overview=function(d,r) tables[[1]]),seed=seed)
  a$tables <- tables
  a$values <- values
  a$plots <- plots
  a$warnings <- notes
  a$limitations <- c(a$limitations,notes)
  a$metadata <- list(seed=seed,version=a$version,n=nrow(data))
  class(a) <- c("dsma_flow","dsma_audit")
  a
}
summary.dsma_flow <- function(object,...) object$tables
dsma_tables <- function(x) x$tables
dsma_plots <- function(x) x$plots
dsma_warnings <- function(x) x$warnings

dsma_overview <- function(data) {
  stopifnot(is.data.frame(data),nrow(data)>0,ncol(data)>0,!anyDuplicated(names(data)))
  tab <- data.frame(variable=names(data),type=vapply(data,function(z) class(z)[1],character(1)),
    missing=colSums(is.na(data)),distinct=vapply(data,function(z) length(unique(z[!is.na(z)])),integer(1)))
  flow_result(data,list(overview=tab,duplicates=data.frame(duplicates=sum(duplicated(data)))))
}

flow_values <- function(data,variables) {
  stopifnot(length(variables)>0,all(variables%in%names(data)),!anyDuplicated(variables))
  lapply(data[variables],function(x) {
    y <- x[!is.na(x)]
    check_numeric(y,8)
    stopifnot(stats::sd(y)>0)
    y
  })
}

dsma_explore <- function(data,variables=names(data)[vapply(data,is.numeric,logical(1))],group=NULL) {
  values <- flow_values(data,variables)
  groups <- if(is.null(group)) rep("All",nrow(data)) else addNA(as.factor(data[[group]]))
  stopifnot(length(groups)==nrow(data))
  tab <- do.call(rbind,lapply(variables,function(nm) {
    parts <- split(data[[nm]],groups,drop=TRUE)
    do.call(rbind,lapply(seq_along(parts),function(j) {
      y <- parts[[j]]
      x <- y[!is.na(y)]
      if(!length(x)) return(data.frame(variable=nm,group=names(parts)[j],n=0,
        missing=length(y),mean=NA,sd=NA,median=NA,mad=NA,iqr=NA,min=NA,max=NA,zeros=NA))
      data.frame(variable=nm,group=names(parts)[j],n=length(x),missing=sum(is.na(y)),
        mean=mean(x),sd=stats::sd(x),median=stats::median(x),mad=stats::mad(x),
        iqr=stats::IQR(x),min=min(x),max=max(x),zeros=mean(x==0))
    }))
  }))
  shape <- do.call(rbind,lapply(values,function(x) {
    z <- dsma_shape(x)
    r <- dsma_robust(x)
    data.frame(skew=z$skew,kurtosis=z$kurtosis,bowley=z$bowley,medcouple=r$medcouple,
      t(r$ordinary),t(r$trimmed),check.names=TRUE)
  }))
  flow_result(data,list(descriptive=tab,shape=shape,
    deciles=as.data.frame(t(vapply(values,stats::quantile,numeric(11),probs=0:10/10)))),
    values,c("histogram","density","boxplot","violin","raincloud","ecdf","qq"))
}

flow_tests <- function(u) {
  n <- length(u)
  u <- sort(pmin(1-1e-14,pmax(1e-14,u)))
  j <- seq_len(n)
  c(AD=-n-sum((2*j-1)*(log(u)+log1p(-rev(u))))/n,
    CvM=1/(12*n)+sum((u-(j-.5)/n)^2),KS=max(j/n-u,u-(j-1)/n))
}

dsma_normality <- function(data,variables=names(data)[vapply(data,is.numeric,logical(1))],
                           bootstrap=199L,seed=1L) {
  values <- flow_values(data,variables)
  restore <- design_seed(seed,bootstrap)
  on.exit(restore())
  tab <- do.call(rbind,lapply(names(values),function(nm) {
    y <- values[[nm]]
    n <- length(y)
    calc <- function(x) {
      z <- dsma_shape(x)
      c(flow_tests(stats::pnorm(x,mean(x),stats::sd(x))),
        JB=n*(z$skew^2/6+(z$kurtosis-3)^2/24))
    }
    observed <- calc(y)
    sims <- replicate(bootstrap,calc(stats::rnorm(n)))
    p <- (1+rowSums(sims>=observed))/(bootstrap+1)
    if(n<=5000) {
      sw <- stats::shapiro.test(y)
      observed <- c(observed,Shapiro=unname(sw$statistic))
      p <- c(p,sw$p.value)
    }
    data.frame(variable=nm,test=names(observed),statistic=unname(observed),p=unname(p))
  }))
  tab$holm <- stats::p.adjust(tab$p,"holm")
  flow_result(data,list(normality=tab),values,c("qq","detrended","histogram","boxplot"),
    "Independent continuous observations assumed. Assess conditional residuals separately.",seed)
}

dsma_distribution <- function(data,variable,participant=NULL,stimulus=NULL,
                              bootstrap=199L,seed=1L,type="continuous",families=NULL) {
  stopifnot(length(variable)==1)
  a <- dsma_explore(data,variable)
  y <- a$values[[1]]
  ids <- c(participant,stimulus)
  fit <- dsma_fit(y,type,families,bootstrap,seed=seed)
  stopifnot(length(fit$details)>0)
  restore <- design_seed(seed,bootstrap)
  on.exit(restore())
  a$metadata$seed <- a$seed <- seed
  a$fit <- fit
  a$tables$candidates <- fit$table
  a$plots <- c(a$plots,"pp","cullen_frey","robust_shape","bootstrap","lmoment",
    "mean_excess","survival","ranking","quantile","rootogram","stability","sensitivity")
  index <- lapply(data[ids],function(g) design_id(g[!is.na(data[[variable]])],length(y)))
  cloud <- replicate(bootstrap,{
    w <- rep(1,length(y))
    for(g in index) w <- w*tabulate(sample.int(max(g),max(g),TRUE),max(g))[g]
    b <- if(length(index)) rep(y,w) else sample(y,replace=TRUE)
    if(length(unique(b))<2||length(b)<4) return(rep(NA_real_,3))
    z <- dsma_shape(b)
    c(z$skew^2,z$kurtosis,mean(b))
  })
  a$cloud <- t(cloud)
  a$tables$resampling <- data.frame(requested=bootstrap,valid=sum(is.finite(cloud[1,])))
  a$warnings <- if(length(ids)) "Only shape resampling uses identities. Row-wise fit tests and validation are withheld." else
    "Model comparison assumes independent observations. A large p-value does not establish fit."
  if(length(ids)) {
    a$tables$candidates[c("p","holm","flag","cv_logloss")] <- NA
    a$fit$table <- a$tables$candidates
  }
  a$limitations <- c(a$limitations,a$warnings)
  a
}

dsma_workflow <- function(data,outcome,participant=NULL,stimulus=NULL,bootstrap=199L,
                          seed=1L,type="continuous",families=NULL) {
  a <- dsma_distribution(data,outcome,participant,stimulus,bootstrap,seed,type,families)
  a$tables <- c(dsma_overview(data)$tables,a$tables)
  if(is.null(participant)&&is.null(stimulus)&&type=="continuous")
    a$tables <- c(a$tables,dsma_normality(data,outcome,bootstrap,seed)$tables)
  a
}
