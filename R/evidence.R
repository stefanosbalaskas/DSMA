risk_alpha <- function(alpha) {
  check_numeric(alpha,1)
  if(length(alpha)!=1||alpha<=0||alpha>=1) stop("Use a scalar probability")
}

dsma_allocation <- function(counts,prior=rep(1,5),d=0,k=0,B=2000L,seed=1L) {
  restore <- design_seed(seed,B)
  on.exit(restore())
  check_numeric(counts,5)
  check_numeric(prior,5)
  check_numeric(d,1)
  check_numeric(k,1)
  if(length(counts)!=5||length(prior)!=5||any(counts<0|counts!=floor(counts))||
     sum(counts)==0||any(prior<=0)||B<2) stop("Check five counts and prior shapes")
  a <- counts+prior
  y <- matrix(stats::rgamma(B*5,rep(a,each=B)),B)
  p <- y/rowSums(y)
  q <- p[,1]/(p[,1]+p[,2])
  if(any(!is.finite(q))||any(p[,5]>=1)) stop("Numerically degenerate prior or counts")
  grid <- expand.grid(d=d,k=k)
  exact <- a[1]/sum(a[1:2])*sum(a[1:3])/sum(a[1:4])
  out <- do.call(rbind,lapply(seq_len(nrow(grid)),function(i) {
    r <- p[,1]+p[,3]*stats::plogis(stats::qlogis(q)+grid$d[i])
    z <- r+p[,5]*stats::plogis(stats::qlogis(pmin(1,r/(1-p[,5])))+grid$k[i])
    data.frame(grid[i,],mean=mean(z),mcse=stats::sd(z)/sqrt(B),
      low=unname(stats::quantile(z,.025)),high=unname(stats::quantile(z,.975)))
  }))
  list(rows=out,reference_mean=unname(exact),
       empirical_bounds=c(counts[1],sum(counts[c(1,3,5)]))/sum(counts))
}

dsma_sequence <- function(observed,N,alpha=.05,targets=1L) {
  risk_alpha(alpha)
  check_numeric(observed,1)
  check_numeric(N,1)
  check_numeric(targets,1)
  if(length(N)!=1||N!=floor(N)||N<length(observed)||N>1e6||
     length(targets)!=1||targets<1||targets!=floor(targets)||
     any(!observed %in% 0:1)) stop("Invalid finite population audit")
  kept <- 0:N
  s <- cumsum(observed)
  path <- matrix(NA_real_,length(s),2)
  for(t in seq_along(s)) {
    ll <- stats::dhyper(s[t],kept,N-kept,t,log=TRUE)
    kept <- kept[ll>log(alpha)-log(targets)-log(t+1)]
    if(!length(kept)) break
    path[t,] <- range(kept)
  }
  data.frame(t=seq_along(s),successes=s,lower=path[,1],upper=path[,2])
}

dsma_record <- function(score,person,alpha=.1,target=c("average","complete")) {
  target <- match.arg(target)
  risk_alpha(alpha)
  check_numeric(score,1)
  j <- design_id(person,length(score))
  m <- max(j)
  w <- if(target=="average") 1/tabulate(j)[j] else rep(1,length(j))
  if(target=="complete") {
    score <- as.numeric(tapply(score,j,max))
    w <- rep(1,m)
  }
  ix <- order(score)
  need <- (m+1)*(1-alpha)
  total <- cumsum(w[ix])
  total[length(total)] <- m
  hit <- which(total>=need)
  cutoff <- if(length(hit)) score[ix[hit[1]]] else Inf
  list(target=target,participants=m,cutoff=cutoff,
    calibration_loss=sum(w[score>cutoff])/m)
}

dsma_bound <- function(loss,person,item,item2=NULL,weights=NULL,alpha=.05) {
  risk_alpha(alpha)
  check_numeric(loss,1)
  n <- length(loss)
  p <- design_id(person,n)
  design_id(item,n)
  if(!is.null(item2)) design_id(item2,n)
  if(is.null(weights)) weights <- rep(1,n)
  check_numeric(weights,n)
  if(any(loss<0|loss>1)||length(weights)!=n||any(weights<0)||
     !is.finite(sum(weights))||sum(weights)<=0) stop("Check bounded losses and weights")
  w <- weights/sum(weights)
  a <- as.character(item)
  b <- if(is.null(item2)) a else as.character(item2)
  col <- integer(n)
  for(j in seq_len(n)) {
    prev <- seq_len(j-1)
    adjacent <- p[prev]==p[j]|a[prev] %in% c(a[j],b[j])|b[prev] %in% c(a[j],b[j])
    col[j] <- min(setdiff(seq_len(j),col[prev[adjacent]]))
  }
  proxy <- sum(sqrt(as.numeric(rowsum(w^2,col))))^2
  radius <- sqrt(proxy*(log(2)-log(alpha))/2)
  mu <- sum(w*loss)
  list(estimate=mu,lower=max(0,mu-radius),upper=min(1,mu+radius),
       proxy=proxy,colors=col)
}
