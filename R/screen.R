dsma_screen <- function(x, cluster = NULL, B = 499, seed = 1,
                        families = c("normal","gamma","lognormal","exponential")) {
  check_numeric(x, 8)
  choices <- c("normal","gamma","lognormal","exponential")
  if (!is.character(families) || !length(families) || anyDuplicated(families) ||
      !all(families %in% choices)) stop("Choose distinct supported families.")
  integer_ok <- function(z,lo) is.numeric(z) && length(z)==1 && is.finite(z) &&
    z>=lo && z<=.Machine$integer.max && z==floor(z)
  if (!integer_ok(B,1) || !integer_ok(seed,0)) stop("Invalid B or seed.")
  grouped <- !is.null(cluster)
  if (!grouped) cluster <- seq_along(x)
  if (!is.atomic(cluster) || !is.null(dim(cluster)) || length(cluster)!=length(x) ||
      anyNA(cluster) || any(!nzchar(trimws(as.character(cluster))))) stop("Invalid cluster.")
  ids <- split(seq_along(x),match(cluster,unique(cluster)))
  k <- length(ids)
  if(k<2) stop("Need at least two resampling units.")
  eligible <- families=="normal" | min(x)>0
  if(!any(eligible)) stop("No eligible candidates. Positive families require x > 0.")
  keep <- families[eligible]
  probs <- (1:19)/20
  calc <- function(y) {
    if(length(y)<4 || max(y)==min(y)) return(NULL)
    z <- dsma_shape(y)
    m <- mean(y)
    s <- sqrt(mean((y-m)^2))
    if(!is.finite(s) || s<=0) return(NULL)
    q <- stats::quantile(y,probs,names=FALSE)
    scores <- vapply(keep,function(f) {
      pred <- switch(f,
        normal=stats::qnorm(probs,m,s),
        gamma=stats::qgamma(probs,shape=(m/s)^2,scale=s^2/m),
        exponential=stats::qexp(probs,rate=1/m),
        lognormal={
          v <- log1p((s/m)^2)
          stats::qlnorm(probs,log(m)-v/2,sqrt(v))
        })
      mean(abs(q-pred))/s
    },numeric(1))
    screen_scores(z,scores)
  }
  point <- calc(x)
  if(is.null(point)) stop("Undefined moments or candidate scores.")
  had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had) old <- get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
    rm(list=".Random.seed",envir=.GlobalEnv))
  set.seed(seed)
  draws <- matrix(NA_real_,B,length(point),dimnames=list(NULL,names(point)))
  for(i in seq_len(B)) {
    v <- calc(x[unlist(ids[sample.int(k,k,replace=TRUE)],use.names=FALSE)])
    if(!is.null(v)) draws[i,] <- v
  }
  valid <- is.finite(draws[,1])
  votes <- rep(NA_real_,length(families))
  if(any(valid)) {
    a <- draws[valid,keep,drop=FALSE]
    wins <- a==apply(a,1,min)
    votes[eligible] <- colMeans(wins/rowSums(wins))
  }
  if(!all(valid)) warning("Some draws were undefined. Inspect valid and B.")
  structure(list(candidates=data.frame(family=families,eligible=eligible,
    distance=unname(point[families]),first_share=votes),
    shape=point[1:3],draws=draws,valid=sum(valid),B=B,seed=seed,
    units=k,resampling=if(grouped) "cluster" else "row"),class="dsma_screen")
}

plot.dsma_screen <- function(x, ...) {
  a <- x$draws[,1]^2
  b <- x$draws[,2]
  u <- x$shape[1]^2
  v <- x$shape[2]
  graphics::plot(c(a,u),c(b,v),pch=16,cex=.65,col="#00776C45",
    xlim=c(0,max(1,a,u,na.rm=TRUE)*1.05),ylim=c(1,max(4,b,v,na.rm=TRUE)*1.05),
    xlab="Squared skewness",ylab="Pearson kurtosis",...)
  graphics::abline(1,1,lty=3)
  graphics::abline(3,1.5,lty=2)
  graphics::points(0,3,pch=4)
  graphics::points(u,v,pch=19,col="#BA4011",cex=1.4)
}

screen_scores <- function(z,scores) {
  if(any(!is.finite(scores))) return(NULL)
  c(skew=z$skew,kurtosis=z$kurtosis,bowley=z$bowley,scores)
}
