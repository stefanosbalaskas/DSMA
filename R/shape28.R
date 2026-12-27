dsma_lmoments <- function(x,trim=1L) {
  a <- dsma_robust(x,trim)
  data.frame(trim=c(0,trim),rbind(a$ordinary,a$trimmed),row.names=NULL)
}

q28 <- function(x,p) stats::quantile(x,p,names=FALSE,type=7)

point28 <- function(x) {
  u <- x-mean(x)
  v <- sqrt(mean(u^2))
  z <- u/ifelse(v>0,v,NA_real_)
  q <- q28(x,(1:7)/8)
  den <- q[6]-q[2]
  a <- dsma_robust(x,1)
  g <- mean(z^3)
  c(skew=g,skew2=g^2,kurtosis=mean(z^4),
    bowley=ifelse(den>0,(q[2]+q[6]-2*q[4])/den,NA_real_),
    moors=ifelse(den>0,(q[7]-q[5]+q[3]-q[1])/den,NA_real_),
    medcouple=a$medcouple,tau3=unname(a$ordinary[5]),tau4=unname(a$ordinary[6]),
    trimmed3=unname(a$trimmed[5]),trimmed4=unname(a$trimmed[6]))
}

axis28 <- function(x,g) {
  if(is.null(g)) return(NULL)
  stopifnot(is.atomic(g),is.null(dim(g)),length(g)==length(x),!anyNA(g),length(unique(g))>=2)
  match(g,unique(g))
}

indices28 <- function(x,participant,stimulus,B,seed) {
  check_numeric(x,8)
  stopifnot(is.null(dim(x)),length(unique(x))>1)
  reset <- design_seed(seed,B)
  on.exit(reset())
  stopifnot(B>=2)
  i <- axis28(x,participant)
  j <- axis28(x,stimulus)
  n <- length(x)
  freq <- function(a) {
    if(is.null(a)) return(1L)
    m <- max(a)
    tabulate(sample.int(m,m,replace=TRUE),m)[a]
  }
  lapply(seq_len(B),function(b) {
    if(is.null(i)&&is.null(j)) return(sample.int(n,n,replace=TRUE))
    rep(seq_len(n),freq(i)*freq(j))
  })
}

cloud28 <- function(x,idx,level) {
  risk_alpha(level)
  center <- point28(x)
  draws <- t(vapply(idx,function(i) {
    if(length(i)<6||length(unique(x[i]))<2) return(center*NA_real_)
    point28(x[i])
  },center))
  limits <- t(apply(draws,2,function(z) {
    z <- z[is.finite(z)]
    if(length(z)<2) return(c(NA_real_,NA_real_))
    q28(z,c(1-level,1+level)/2)
  }))
  list(summary=data.frame(measure=names(center),estimate=center,
    low=limits[,1],high=limits[,2],valid=colSums(is.finite(draws)),B=nrow(draws),
    row.names=NULL),draws=draws,level=level)
}

dsma_shape_uncertainty <- function(x,B=499L,level=.95,seed=1L) {
  cloud28(x,indices28(x,NULL,NULL,B,seed),level)
}

dsma_shape_cluster <- function(x,participant,stimulus=NULL,B=499L,level=.95,seed=1L) {
  stopifnot(!is.null(participant))
  cloud28(x,indices28(x,participant,stimulus,B,seed),level)
}

dsma_shape_map <- function(x,cloud=NULL) {
  check_numeric(x,6)
  a <- point28(x)
  old <- graphics::par(mfrow=c(1,3),mar=c(4,4,3,1))
  on.exit(graphics::par(old))
  panel <- function(h,v,title,ref) {
    d <- rbind(a[c(h,v)],if(!is.null(cloud)) cloud$draws[,c(h,v),drop=FALSE])
    d <- d[is.finite(d[,1])&is.finite(d[,2]),,drop=FALSE]
    graphics::plot(rbind(d,ref),type="n",xlab=h,ylab=v,main=title)
    if(h=="skew2") {
      graphics::abline(1,1,lty=3)
      graphics::abline(3,1.5,lty=2,col="#476B9E")
    }
    graphics::points(d,pch=16,col="#00665F44",cex=.65)
    graphics::points(ref,pch=c(3,2),cex=1.2)
    graphics::points(a[h],a[v],col="#AC4219",pch=19,cex=1.25)
  }
  panel("skew2","kurtosis","Cullen-Frey",rbind(c(0,3),c(4,9)))
  panel("tau3","tau4","L-moments",rbind(c(0,.12260172),c(1/3,1/6)))
  q <- (1:7)/8
  robust <- function(y) c((y[2]+y[6]-2*y[4])/(y[6]-y[2]),(y[7]-y[5]+y[3]-y[1])/(y[6]-y[2]))
  panel("bowley","moors","Quantiles",rbind(robust(stats::qnorm(q)),robust(stats::qexp(q))))
  invisible(a)
}

dsma_tail_audit <- function(x,probs=c(.90,.95,.99)) {
  check_numeric(x,4)
  stopifnot(is.numeric(probs),length(probs)>0,all(probs>.5 & probs<1))
  low <- q28(x,1-probs)
  high <- q28(x,probs)
  data.frame(prob=probs,low,high,below=vapply(low,function(t) sum(x<t),numeric(1)),
    above=vapply(high,function(t) sum(x>t),numeric(1)),
    lower_mean=vapply(low,function(t) mean(x[x<=t]),numeric(1)),
    upper_mean=vapply(high,function(t) mean(x[x>=t]),numeric(1)))
}

dsma_quantile_compare <- function(x,y,probs=c(.01,.05,.25,.5,.75,.95,.99)) {
  check_numeric(x,2)
  check_numeric(y,2)
  stopifnot(is.numeric(probs),length(probs)>0,all(probs>=0 & probs<=1))
  a <- q28(x,probs)
  b <- q28(y,probs)
  data.frame(prob=probs,x=a,y=b,difference=a-b)
}

dsma_distribution_distance <- function(x,y) {
  check_numeric(x,1)
  check_numeric(y,1)
  z <- sort(unique(c(x,y)))
  gap <- (findInterval(z,sort(x))/length(x)-findInterval(z,sort(y))/length(y))
  delta <- diff(z)
  g <- gap[-length(z)]
  data.frame(wasserstein=sum(abs(g)*delta),energy=sqrt(2*sum(g^2*delta)),KS=max(abs(gap)))
}

dsma_conditional_shape <- function(x,participant=NULL,stimulus=NULL,fitted=NULL) {
  check_numeric(x,6)
  sets <- list(pooled=x)
  for(nm in c("participant","stimulus")) {
    g <- axis28(x,if(nm=="participant") participant else stimulus)
    if(is.null(g)) next
    means <- as.numeric(tapply(x,g,mean))
    sets[[paste0("within_",nm)]] <- x-means[g]
    sets[[paste0("between_",nm)]] <- means
  }
  if(!is.null(fitted)) {
    check_numeric(fitted,length(x))
    stopifnot(length(fitted)==length(x))
    sets$residual <- x-fitted
    sets$predicted <- fitted
  }
  do.call(rbind,lapply(names(sets),function(k) {
    y <- sets[[k]]
    z <- if(length(y)<6) point28(x)*NA_real_ else point28(y)
    data.frame(source=k,n=length(y),as.list(z),row.names=NULL)
  }))
}
