dsma_uncertainty <- function(x,variable,from,to,method=c("parametric","cases"),
                             B=499L,level=.95,seed=1L) {
  method <- match.arg(method)
  risk_alpha(level)
  restore <- design_seed(seed,B)
  on.exit(restore())
  if(!inherits(x,"dsma_hierarchy")||is.null(x$spec)||B<2)
    stop("Refit the model with DSMA 1.1 and choose at least two draws")
  base <- dsma_standardize(x,variable,from,to)
  g <- c(x$spec$person,x$spec$item)
  if(length(g)>1&&method=="cases") stop("Use parametric simulation for crossed groups")
  d <- x$data
  groups <- if(length(g)==1) split(seq_len(nrow(d)),d[[g]]) else NULL
  draws <- data.frame(draw=seq_len(B),difference=NA_real_,status="failed",notes="")
  for(j in seq_len(B)) {
    result <- tryCatch({
      if(method=="parametric") {
        b <- d
        b[[x$spec$outcome]] <- stats::simulate(x$model,nsim=1)[[1]]
      } else if(!length(g)) {
        b <- d[sample.int(nrow(d),replace=TRUE),,drop=FALSE]
      } else {
        pick <- sample.int(length(groups),replace=TRUE)
        b <- d[unlist(groups[pick],use.names=FALSE),,drop=FALSE]
        b[[g]] <- factor(rep(seq_along(pick),lengths(groups[pick])))
      }
      m <- do.call(dsma_hierarchical,c(list(data=b,predictors=x$predictors,
        family=x$family),x$spec))
      list(value=dsma_standardize(m,variable,from,to)$difference,
           status=m$table$status,notes=m$table$notes)
    },error=function(e) list(value=NA_real_,status="failed",notes=conditionMessage(e)))
    draws[j,2:4] <- list(result$value,result$status,result$notes)
  }
  good <- draws$status=="ok"&is.finite(draws$difference)
  limits <- if(all(good)&&base$status=="ok") stats::quantile(draws$difference,
    c((1-level)/2,(1+level)/2),names=FALSE) else c(NA_real_,NA_real_)
  list(estimate=base$difference,lower=limits[1],upper=limits[2],
       method=method,level=level,valid=sum(good),rows=draws,seed=seed,
       status=if(anyNA(limits)) "review" else "ok")
}

dsma_crosscal <- function(persons=30L,items=20L,sd=c(1,1,1),effect=.5,
                          B=2000L,seed=1L) {
  restore <- design_seed(seed,B)
  on.exit(restore())
  check_numeric(sd,3)
  check_numeric(effect,1)
  for(z in list(persons,items)) if(!is.numeric(z)||length(z)!=1||
     !is.finite(z)||z<2||z!=floor(z)) stop("Need two or more levels per factor")
  if(length(sd)!=3||any(sd<0)||sum(sd)==0||length(effect)!=1||B<2)
    stop("Check variance components, effect and draws")
  n <- persons*items
  truth <- sum(sd^2/c(persons,items,n))
  a <- replicate(B,{
    y <- matrix(stats::rnorm(n,sd=sd[3]),persons)+stats::rnorm(persons,sd=sd[1])+
       rep(stats::rnorm(items,sd=sd[2]),each=persons)
    r <- rowMeans(y)
    s <- colMeans(y)
    e <- y-r-rep(s,each=persons)+mean(y)
    noise <- sum(e^2)/((persons-1)*(items-1))
    v <- stats::var(r)/persons+stats::var(s)/items-noise/n
    c(mean(y),stats::var(as.vector(y))/n,v,truth)
  })
  do.call(rbind,lapply(2:4,function(j) {
    valid <- a[j,]>0
    radius <- stats::qnorm(.975)*sqrt(a[j,valid])
    null <- abs(a[1,valid])>radius
    power <- abs(a[1,valid]+effect)>radius
    data.frame(method=c("iid","crossed","known")[j-1],B=B,valid=sum(valid),
      invalid=sum(!valid),bias=mean(a[1,]),variance_bias=mean(a[j,])-truth,
      type1=mean(null),coverage=mean(!null),power=mean(power),
      mcse=stats::sd(null)/sqrt(sum(valid)))
  }))
}
