measurement_fit <- function(data,scales) {
  items <- unlist(scales,use.names=FALSE)
  factors <- names(scales)
  stopifnot(is.list(scales),length(scales)>0,!is.null(factors),all(lengths(scales)>=3),
    !anyDuplicated(c(items,factors)),all(items%in%names(data)),
    all(make.names(c(items,factors))==c(items,factors)),
    all(vapply(data[items],is.numeric,logical(1))))
  d <- data[stats::complete.cases(data[items]),items,drop=FALSE]
  stopifnot(nrow(d)>length(items),all(is.finite(as.matrix(d))))
  syntax <- paste(factors,"=~",vapply(scales,paste,character(1),collapse=" + "))
  fit <- lavaan::cfa(paste(syntax,collapse="\n"),data=d,std.lv=TRUE)
  stopifnot(lavaan::lavInspect(fit,"converged"))
  est <- lavaan::lavInspect(fit,"est")
  std <- lavaan::lavInspect(fit,"std.all")
  stopifnot(all(diag(est$theta)>0),min(eigen(est$psi,symmetric=TRUE,only.values=TRUE)$values)>0)
  loadings <- do.call(rbind,lapply(factors,function(f) {
    v <- scales[[f]]
    data.frame(factor=f,item=v,loading=est$lambda[v,f],standardized=std$lambda[v,f],
      residual=diag(est$theta)[v],row.names=NULL)
  }))
  summary <- do.call(rbind,lapply(factors,function(f) {
    z <- loadings[loadings$factor==f,]
    raw <- sum(z$loading)^2
    unit <- sum(z$standardized)^2
    data.frame(factor=f,omega=raw/(raw+sum(z$residual)),
      composite=unit/(unit+sum(1-z$standardized^2)),AVE=mean(z$standardized^2))
  }))
  indices <- lavaan::fitMeasures(fit,c("chisq","df","cfi","tli","rmsea","srmr"))
  list(tables=list(scale=summary,loadings=loadings,
    fit=data.frame(measure=names(indices),value=as.numeric(indices)),
    sample=data.frame(used=nrow(d),excluded=nrow(data)-nrow(d))),
    cor=abs(stats::cor(d)),latent=est$psi)
}

dsma_omega <- function(data,items) {
  f <- measurement_fit(data,list(DSMAfactor=items))
  diagnostic_flow("dsma_omega",list(data=data,items=items),data,f$tables,
    c("loadings","reliability"),
    "Continuous single-factor model with independent errors. Check item direction, fit and residuals. Three indicators give a just-identified model.")
}

dsma_validity <- function(data,scales) {
  stopifnot(length(scales)>=2)
  f <- measurement_fit(data,scales)
  within_mean <- function(v) {
    A <- f$cor[v,v]
    mean(A[lower.tri(A)])
  }
  f$tables$pairs <- do.call(rbind,lapply(utils::combn(names(scales),2,simplify=FALSE),function(pair) {
    a <- scales[[pair[1]]]
    b <- scales[[pair[2]]]
    den <- sqrt(within_mean(a)*within_mean(b))
    stopifnot(den>0)
    rho <- f$latent[pair[1],pair[2]]
    ave <- f$tables$scale$AVE[f$tables$scale$factor%in%pair]
    data.frame(label=paste(pair,collapse=" / "),correlation=rho,
      HTMT=mean(f$cor[a,b])/den,fornell_larcker=all(ave>rho^2))
  }))
  diagnostic_flow("dsma_validity",list(data=data,scales=scales),data,f$tables,
    c("validity","loadings","reliability"),
    "Simple-structure correlated factors with continuous indicators. HTMT uses absolute correlations. Thresholds alone cannot establish validity.")
}
