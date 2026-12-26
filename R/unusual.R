esd_flags <- function(x,alpha) {
  count <- max(1,floor(length(x)*.1))
  candidates <- integer(count)
  pass <- logical(count)
  left <- seq_along(x)
  for(j in seq_len(count)) {
    v <- x[left]
    n <- length(v)
    score <- abs(v-mean(v))/max(stats::sd(v),.Machine$double.eps)
    i <- which.max(score)
    t <- stats::qt(alpha/(2*n),n-2,lower.tail=FALSE)
    pass[j] <- score[i]>(n-1)*t/sqrt(n*(n-2+t^2))
    candidates[j] <- left[i]
    left <- left[-i]
  }
  list(grubbs=seq_along(x)==candidates[1]&pass[1],
       esd=seq_along(x)%in%candidates[seq_len(max(c(0,which(pass))))])
}

isolation_scores <- function(X,trees) {
  n <- nrow(X)
  m <- min(n,256)
  adjust <- function(k) 2*(sum(1/seq_len(k-1))-(k-1)/k)
  depth <- ceiling(log2(m))
  tree <- function(train,test,h) {
    if(length(train)<=1||h>=depth) return(rep(h+adjust(length(train)),length(test)))
    limits <- apply(X[train,,drop=FALSE],2,range)
    cols <- which(limits[1,]<limits[2,])
    if(!length(cols)) return(rep(h+adjust(length(train)),length(test)))
    j <- cols[sample.int(length(cols),1)]
    cut <- stats::runif(1,limits[1,j],limits[2,j])
    a <- X[train,j]<=cut
    b <- X[test,j]<=cut
    val <- numeric(length(test))
    val[b] <- tree(train[a],test[b],h+1)
    val[!b] <- tree(train[!a],test[!b],h+1)
    val
  }
  path <- replicate(trees,tree(sample.int(n,m),seq_len(n),0))
  2^(-rowMeans(path)/adjust(m))
}

dsma_outliers <- function(data,variables,method="all",alpha=.05,trees=64L,seed=1L) {
  risk_alpha(alpha)
  stopifnot(method%in%c("all","univariate"))
  flow_values(data,variables)
  restore <- design_seed(seed,trees)
  on.exit(restore())
  tab <- do.call(rbind,lapply(variables,function(nm) {
    y <- data[[nm]]
    keep <- !is.na(y)
    x <- y[keep]
    q <- stats::quantile(x,c(.25,.75))
    i <- diff(q)
    m <- stats::mad(x)
    z <- (y-stats::median(x))/m
    z[!is.finite(z)] <- NA_real_
    a <- robustbase::adjboxStats(x)$stats[c(1,5)]
    flags <- esd_flags(x,alpha)
    j <- match(seq_along(y),which(keep))
    data.frame(row=seq_along(y),variable=nm,value=y,modified_z=z,
      mad=abs(z)>3.5,tukey=y<q[1]-1.5*i|y>q[2]+1.5*i,
      adjusted=y<a[1]|y>a[2],grubbs=flags$grubbs[j],esd=flags$esd[j])
  }))
  tables <- list(univariate=tab)
  plots <- c("outlier_values","outlier_box")
  if(method=="all"&&length(variables)>1) {
    X <- as.matrix(data[variables])
    ok <- stats::complete.cases(X)
    x <- X[ok,,drop=FALSE]
    n <- nrow(x)
    k <- ncol(x)
    stopifnot(n>=max(10,3*k),n<=3000,qr(scale(x))$rank==k)
    fit <- robustbase::covMcd(x)
    md <- stats::mahalanobis(x,colMeans(x),stats::cov(x))
    robust <- stats::mahalanobis(x,fit$center,fit$cov)
    Z <- scale(x)
    nb <- min(n-1,max(3,floor(sqrt(n))))
    D <- as.matrix(stats::dist(Z))
    diag(D) <- Inf
    neighbors <- apply(D,2,function(d) order(d)[seq_len(nb)])
    near <- matrix(D[cbind(c(neighbors),rep(seq_len(n),each=nb))],nb)
    reach <- pmax(near,matrix(near[nb,][neighbors],nb))
    density <- 1/pmax(colMeans(reach),.Machine$double.eps)
    lof <- colMeans(matrix(density[neighbors],nb))/density
    directions <- matrix(stats::rnorm(k*trees),k)
    proj <- Z%*%directions
    score <- apply(proj,2,function(y) abs(y-stats::median(y))/max(stats::mad(y),1e-12))
    multi <- data.frame(distance=md,robust=robust,flag=robust>stats::qchisq(1-alpha,k),
      lof=lof,isolation=isolation_scores(Z,trees),projection=apply(score,1,max))
    tables$multivariate <- data.frame(row=seq_len(nrow(X)),multi[match(seq_len(nrow(X)),which(ok)),])
    plots <- c(plots,"distance","local","isolation","projection")
  }
  diagnostic_flow("dsma_outliers",list(data=data,variables=variables,method=method,
    alpha=alpha,trees=trees,seed=seed),data,tables,plots,
    "No rows removed. Gaussian ESD tests and approximate distance cutoffs are screening tools. Inspect source records.",seed)
}
