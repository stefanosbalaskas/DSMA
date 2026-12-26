dsma_compare <- function(data,outcome,group,design=c("independent","paired"),
                         id=NULL,level=.95,margin=NULL) {
  design <- match.arg(design)
  risk_alpha(level)
  cols <- c(outcome,group,id)
  stopifnot(is.data.frame(data),length(group)==1,length(outcome)==1,
    all(cols%in%names(data)),!anyDuplicated(cols),!anyNA(data[cols]))
  y <- data[[outcome]]
  check_numeric(y,4)
  g <- droplevels(as.factor(data[[group]]))
  parts <- split(y,g)
  stopifnot(length(parts)>=2,all(lengths(parts)>=2))
  paired <- design=="paired"
  if(paired) {
    stopifnot(length(id)==1)
    ids <- split(data[[id]],g)
    stopifnot(all(vapply(ids,function(v) !anyDuplicated(v)&&setequal(v,ids[[1]]),logical(1))))
    parts <- Map(function(v,i) v[match(ids[[1]],i)],parts,ids)
  } else stopifnot(is.null(id))
  if(!is.null(margin)) stopifnot(length(margin)==1,is.finite(margin),margin>0)
  pairs <- utils::combn(names(parts),2,simplify=FALSE)
  rows <- do.call(rbind,lapply(pairs,function(u) {
    a <- parts[[u[1]]]
    b <- parts[[u[2]]]
    z <- stats::t.test(b,a,paired=paired,conf.level=level)
    diff <- mean(b)-mean(a)
    nu <- length(a)+length(b)-2
    pooled <- sqrt(((length(a)-1)*stats::var(a)+(length(b)-1)*stats::var(b))/nu)
    effect <- if(paired) diff/stats::sd(b-a) else
      exp(lgamma(nu/2)-log(nu/2)/2-lgamma((nu-1)/2))*diff/pooled
    d <- data.frame(label=paste(u[2],"-",u[1]),estimate=diff,low=z$conf.int[1],
      high=z$conf.int[2],se=z$stderr,df=unname(z$parameter),p=z$p.value,
      measure=if(paired) "dz" else "Hedges g",standardized=effect)
    if(!is.null(margin)) d$equivalence_p <- max(stats::pt((diff-margin)/z$stderr,d$df),
      stats::pt((-diff-margin)/z$stderr,d$df))
    d
  }))
  rows$holm <- stats::p.adjust(rows$p,"holm")
  if(!is.null(margin)) rows$equivalence_holm <- stats::p.adjust(rows$equivalence_p,"holm")
  tab <- list(intervals=rows,groups=data.frame(label=names(parts),n=lengths(parts),
    mean=vapply(parts,mean,numeric(1)),sd=vapply(parts,stats::sd,numeric(1))))
  if(!paired&&length(parts)>2) {
    test <- stats::oneway.test(y~g)
    tab$welch <- data.frame(F=unname(test$statistic),p=test$p.value)
  }
  diagnostic_flow("dsma_compare",list(data=data,outcome=outcome,group=group,
    design=design,id=id,level=level,margin=margin),data,tab,c("forest","group_means","standardized"),
    "Differences follow factor order. Intervals are pointwise. Holm adjustments apply separately to difference and equivalence tests.")
}

dsma_effects <- function(data,outcome,group,design="independent",id=NULL,level=.95) {
  a <- dsma_compare(data,outcome,group,design,id,level)
  a$constructor <- "dsma_effects"
  a$inputs$margin <- NULL
  a$plots <- c("standardized","forest","group_means")
  a
}

dsma_reliability <- function(data,items,reverse=character(),bounds=NULL,B=999L,
                             level=.95,seed=1L) {
  risk_alpha(level)
  restore <- design_seed(seed,B)
  on.exit(restore())
  k <- length(items)
  stopifnot(k>=3,!anyDuplicated(items),all(reverse%in%items),B>=2)
  X <- as.matrix(data[items])
  X <- X[stats::complete.cases(X),,drop=FALSE]
  stopifnot(is.numeric(X),nrow(X)>=5,all(is.finite(X)),all(apply(X,2,stats::sd)>0))
  if(length(reverse)) {
    check_numeric(bounds,2)
    stopifnot(length(bounds)==2,min(X)>=bounds[1],max(X)<=bounds[2])
    X[,reverse] <- sum(bounds)-X[,reverse]
  }
  alpha <- function(S) {
    p <- ncol(S)
    p/(p-1)*(1-sum(diag(S))/sum(S))
  }
  S <- stats::cov(X)
  stopifnot(sum(S)>0)
  boot <- replicate(B,alpha(stats::cov(X[sample.int(nrow(X),replace=TRUE),,drop=FALSE])))
  ci <- stats::quantile(boot,c((1-level)/2,(1+level)/2),na.rm=TRUE,names=FALSE)
  ci[rep(any(!is.finite(boot)),2)] <- NA_real_
  rows <- do.call(rbind,lapply(seq_len(k),function(j) {
    rest <- rowSums(X[,-j,drop=FALSE])
    data.frame(item=items[j],corrected=stats::cor(X[,j],rest),deleted=alpha(S[-j,-j]))
  }))
  tab <- list(scale=data.frame(n=nrow(X),excluded=nrow(data)-nrow(X),alpha=alpha(S),
    standardized=alpha(stats::cov2cor(S)),low=ci[1],high=ci[2],valid=sum(is.finite(boot))),items=rows)
  diagnostic_flow("dsma_reliability",list(data=data,items=items,reverse=reverse,
    bounds=bounds,B=B,level=level,seed=seed),data,tab,c("item_rest","alpha_deleted"),
    "Complete cases and independent rows assumed. Alpha does not establish dimensionality or validity.",seed)
}

dsma_sample_size <- function(people,items,effect,variance=c(1,1,1),B=5000L,
                             alpha=.05,target=.8,seed=1L,cost=c(1,1,1)) {
  check_numeric(cost,3)
  stopifnot(length(cost)==3,all(cost>=0))
  r <- dsma_power(people,items,effect,variance,B,alpha,target,seed)$rows
  r$cost <- as.numeric(as.matrix(r[c("people","items","cells")])%*%cost)
  z <- stats::qnorm(.95)
  r$lower <- (r$power+z^2/(2*B)-z*sqrt(r$mcse^2+z^2/(4*B^2)))/(1+z^2/B)
  r$eligible <- r$lower>=target
  r <- r[order(r$cost,r$cells),]
  diagnostic_flow("dsma_sample_size",list(people=people,items=items,effect=effect,
    variance=variance,B=B,alpha=alpha,target=target,seed=seed,cost=cost),r,
    list(designs=r,choice=utils::head(r[r$eligible,,drop=FALSE],1)),
    c("power_cost","null_size"),"Check null rejection and review rates. Pointwise Monte Carlo bounds do not account for searching many designs.",seed)
}
