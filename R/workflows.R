flow_result <- function(data,tables,values=list(),plots="missing",notes=character(),seed=1L) {
  a <- dsma_audit(data,steps=list(Overview=function(d,r) tables[[1]]),seed=seed)
  a$inputs <- list(data=data)
  a$constructor <- "dsma_overview"
  a$results <- list()
  a$tables <- tables
  a$register <- data.frame(step=names(tables),status="computed")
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
  a <- flow_result(data,list(descriptive=tab,shape=shape,
    deciles=as.data.frame(t(vapply(values,stats::quantile,numeric(11),probs=0:10/10)))),
    values,c("histogram","density","boxplot","violin","raincloud","ecdf","qq"))
  a$constructor <- "dsma_explore"
  a$inputs <- list(data=data,variables=variables,group=group)
  a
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
  a <- flow_result(data,list(normality=tab),values,c("qq","detrended","histogram","boxplot"),
    "Independent continuous observations assumed. Assess conditional residuals separately.",seed)
  if(length(variables)>1) {
    M <- as.matrix(stats::na.omit(data[variables]))
    n <- nrow(M)
    k <- ncol(M)
    stopifnot(n>k+1,n<=2000,qr(scale(M,scale=FALSE))$rank==k)
    multi <- function(X) {
      Z <- qr.Q(qr(scale(X,scale=FALSE)))*sqrt(n)
      G <- tcrossprod(Z)
      D <- diag(G)
      h <- (n*(2*k+1)/4)^(1/(k+4))/sqrt(2)
      H <- n*(mean(exp(-h^2*(outer(D,D,"+")-2*G)/2))-
        2*(1+h^2)^(-k/2)*mean(exp(-h^2*D/(2*(1+h^2))))+(1+2*h^2)^(-k/2))
      c(Mardia_skew=mean(G^3),Mardia_kurtosis=mean(D^2),Henze_Zirkler=H)
    }
    obs <- multi(M)
    ref <- replicate(bootstrap,multi(matrix(stats::rnorm(n*k),n)))
    lo <- (1+rowSums(ref<=obs))/(bootstrap+1)
    hi <- (1+rowSums(ref>=obs))/(bootstrap+1)
    hi[2] <- min(1,2*min(lo[2],hi[2]))
    a$tables$joint <- data.frame(test=names(obs),complete=n,statistic=unname(obs),
      p=unname(hi),holm=unname(stats::p.adjust(hi,"holm")))
    a$register <- data.frame(step=names(a$tables),status="computed")
  }
  a$constructor <- "dsma_normality"
  a$inputs <- list(data=data,variables=variables,bootstrap=bootstrap,seed=seed)
  a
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
  a$constructor <- "dsma_distribution"
  a$inputs <- list(data=data,variable=variable,participant=participant,stimulus=stimulus,
    bootstrap=bootstrap,seed=seed,type=type,families=families)
  a$tables$candidates <- fit$table
  a$plots <- c(a$plots,"pp","cullen_frey","robust_shape","bootstrap","lmoment",
    "mean_excess","survival","ranking","quantile","rootogram","stability","sensitivity")
  index <- lapply(data[ids],function(g) design_id(g[!is.na(data[[variable]])],length(y)))
  codes <- names(fit$details)
  cloud <- replicate(bootstrap,{
    w <- rep(1,length(y))
    for(g in index) w <- w*tabulate(sample.int(max(g),max(g),TRUE),max(g))[g]
    b <- if(length(index)) rep(y,w) else sample(y,replace=TRUE)
    if(length(unique(b))<2||length(b)<4) return(rep(NA_real_,3+length(codes)))
    z <- dsma_shape(b)
    aic <- vapply(codes,function(code) flow_refit({
      model <- fit_one(b,code)
      2*(length(model$parameters)-model$ll)
    },1),numeric(1))
    c(z$skew^2,z$kurtosis,mean(b),aic)
  })
  a$cloud <- t(cloud[1:3,,drop=FALSE])
  scores <- t(cloud[-(1:3),,drop=FALSE])
  valid_draw <- stats::complete.cases(scores)
  wins <- scores==apply(scores,1,min)
  share <- colSums(wins/rowSums(wins),na.rm=TRUE)/max(1,sum(valid_draw))
  share[rep(!any(valid_draw),length(share))] <- NA_real_
  a$tables$stability <- data.frame(family=codes,first_share=unname(share),
    comparable=sum(valid_draw))
  a$tables$distance <- do.call(rbind,lapply(names(fit$details),function(nm) {
    diff <- abs(sort(y)-fit$details[[nm]]$theoretical)
    p <- stats::ppoints(length(y))
    data.frame(family=nm,wasserstein_approx=mean(diff),
      tail_error=stats::weighted.mean(diff,1/(p*(1-p))))
  }))
  if(!length(ids)&&type=="continuous") {
    a$tables$refits <- do.call(rbind,lapply(names(fit$details),function(nm) {
      f <- fit_one(y,nm)
      score <- function(v,m) {
        u <- do.call(getExportedValue("stats",paste0("p",nm)),c(list(v),m$parameters))
        c(flow_tests(u)[1:2],unlist(m$parameters))
      }
      observed <- score(y,f)
      boot <- replicate(bootstrap,flow_refit({
        v <- f$sim()
        score(v,fit_one(v,nm))
      },length(observed)))
      valid <- colSums(!is.finite(boot))==0
      prob <- (1+rowSums(boot[1:2,,drop=FALSE]>=observed[1:2]))/(bootstrap+1)
      limits <- t(apply(boot[-(1:2),,drop=FALSE],1,stats::quantile,
        probs=c(.025,.975),na.rm=TRUE,names=FALSE))
      limits[rep(!all(valid),nrow(limits)),] <- NA_real_
      data.frame(family=nm,parameter=names(observed)[-(1:2)],
        estimate=unname(observed[-(1:2)]),low=limits[,1],high=limits[,2],
        AD_p=unname(prob[1]),CvM_p=unname(prob[2]),valid=sum(valid),row.names=NULL)
    }))
  }
  a$tables$resampling <- data.frame(requested=bootstrap,valid=sum(is.finite(cloud[1,])))
  a$warnings <- if(length(ids)) "Shape and candidate resampling use identities. Row-wise fit tests and validation are withheld." else
    "Model comparison assumes independent observations. A large p-value does not establish fit."
  if(length(ids)) {
    a$tables$candidates[c("p","holm","flag","cv_logloss")] <- NA
    a$fit$table <- a$tables$candidates
  }
  a$register <- data.frame(step=names(a$tables),status="computed")
  a$limitations <- c(a$limitations,a$warnings)
  a
}

dsma_workflow <- function(data,outcome,participant=NULL,stimulus=NULL,bootstrap=199L,
                          seed=1L,type="continuous",families=NULL) {
  a <- dsma_distribution(data,outcome,participant,stimulus,bootstrap,seed,type,families)
  a$constructor <- "dsma_workflow"
  names(a$inputs)[2] <- "outcome"
  a$tables <- c(dsma_overview(data)$tables,a$tables)
  if(is.null(participant)&&is.null(stimulus)&&type=="continuous")
    a$tables <- c(a$tables,dsma_normality(data,outcome,bootstrap,seed)$tables)
  a$register <- data.frame(step=names(a$tables),status="computed")
  a
}

flow_refit <- function(expr,n) {
  tryCatch(expr,error=function(e) rep(NA_real_,n))
}
