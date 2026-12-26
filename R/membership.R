dsma_components <- function(gain,person,left,right,target=c("row","person"),
                            shock=0) {
  check_numeric(gain,6)
  check_numeric(shock,1)
  if(any(shock<0)||any(!is.finite(shock^2))) stop("Invalid shock SD")
  target <- match.arg(target)
  n <- length(gain)
  p <- design_id(person,n)
  design_id(left,n)
  design_id(right,n)
  pool <- unique(c(as.character(left),as.character(right)))
  a <- match(as.character(left),pool)
  b <- match(as.character(right),pool)
  if(any(a==b)) stop("A pair requires distinct items")
  w <- if(target=="row") rep(1/n,n) else 1/(max(p)*tabulate(p)[p])
  # A list of nonzero entries per row for each incidence design.
  entry <- function(id,value=1) list(id=id,value=value)
  Z <- list(person=list(entry(p)),additive=list(entry(a),entry(b)),
    signed=list(entry(a),entry(b,-1)),
    interaction=list(entry(paste(p,a),1/sqrt(2)),entry(paste(p,b),1/sqrt(2))))
  total <- function(x,id) as.numeric(rowsum(x,id,reorder=FALSE))
  moment <- function(z,v) {
    id <- unlist(lapply(z,function(u) u$id),use.names=FALSE)
    x <- unlist(lapply(z,function(u) u$value*v),use.names=FALSE)
    sum(total(x,id)^2)
  }
  center <- function(z) {
    id <- unlist(lapply(z,function(u) u$id),use.names=FALSE)
    j <- match(id,unique(id))
    v <- unlist(lapply(z,function(u) rep(u$value,n)),use.names=FALSE)
    as.numeric(rowSums(matrix(v*total(v,j)[j],nrow=n)))
  }
  # tr(R K R L) from joint incidence counts and kernel row sums.
  inner <- function(z,h) {
    ids <- values <- list()
    for(u in z) for(v in h) {
      ids[[length(ids)+1]] <- paste(u$id,v$id,sep="/")
      values[[length(values)+1]] <- rep(u$value*v$value,n)
    }
    sum(total(unlist(values),unlist(ids))^2)
  }
  nm <- c(names(Z),"residual")
  G <- matrix(0,5,5,dimnames=list(nm,nm))
  s <- lapply(Z,center)
  for(i in 1:4) {
    for(j in seq_len(i)) G[i,j] <- G[j,i] <- inner(Z[[i]],Z[[j]])-
      2*sum(s[[i]]*s[[j]])/n+mean(s[[i]])*mean(s[[j]])
    G[i,5] <- G[5,i] <- n*sum(vapply(Z[[i]],function(u) u$value^2,numeric(1)))-mean(s[[i]])
  }
  G[5,5] <- n-1
  rank <- qr(G)$rank
  if(rank<5) stop("Unidentified covariance components in this design")
  quad <- function(v) c(vapply(Z,moment,numeric(1),v=v),residual=sum(v^2))
  q <- quad(gain-mean(gain))
  loads <- quad(w)
  raw <- as.numeric(solve(G,q))
  scale <- sqrt(diag(G))
  fit <- nnls::nnls(G/scale,q/scale)
  constrained <- as.numeric(stats::coef(fit))
  X <- G/scale
  gradient <- drop(crossprod(X,X%*%constrained-q/scale))
  tol <- 1e-7*max(1,abs(crossprod(X,q/scale)))
  verify_nnls(constrained,gradient,tol)
  rows <- data.frame(component=nm,raw=raw,nonnegative=constrained,
    load=unname(loads),contribution=unname(loads)*constrained)
  variance <- sum(rows$contribution)
  list(rows=rows,estimate=sum(w*gain),target=target,gram=G,moments=q,rank=rank,
    condition=kappa(G,exact=TRUE),raw_variance=sum(loads*raw),variance=variance,
    sensitivity=data.frame(shock_sd=shock,variance=variance+shock^2,
      se=sqrt(variance+shock^2)),boundary=any(constrained==0))
}

verify_nnls <- function(constrained,gradient,tol) {
  if(length(constrained)!=5||any(!is.finite(constrained))||any(constrained<0)||
     any(!is.finite(gradient))||any(gradient< -tol)||any(abs(gradient[constrained>0])>tol))
    stop("Nonnegative optimum failed verification")
}
