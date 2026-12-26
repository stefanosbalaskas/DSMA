prob_check <- function(p) {
  if(!is.matrix(p)||!is.numeric(p)||ncol(p)<2||!nrow(p)||is.null(colnames(p))||
     anyNA(colnames(p))||any(!nzchar(colnames(p)))||anyDuplicated(colnames(p))||
     any(!is.finite(p))||any(p<0|p>1)||any(abs(rowSums(p)-1)>1e-8))
    stop("Supply a finite probability matrix with unique named classes")
}
possible_labels <- function(y,p) {
  if(is.matrix(y)) {
    if(!is.logical(y)||anyNA(y)||!identical(dim(y),dim(p))||
       !identical(colnames(y),colnames(p))||any(rowSums(y)==0))
      stop("Invalid possible-label matrix")
    return(y)
  }
  if(!is.atomic(y)||!is.null(dim(y))||length(y)!=nrow(p)||anyNA(y))
    stop("Supply one class per row")
  j <- match(as.character(y),colnames(p))
  if(anyNA(j)) stop("Unknown class")
  a <- p>1
  a[cbind(seq_along(j),j)] <- TRUE
  a
}

dsma_conformal <- function(y,calibration,test,alpha=0.1,cluster=NULL) {
  if(!is.numeric(alpha)||length(alpha)!=1||!is.finite(alpha)||alpha<=0||alpha>=1)
    stop("alpha must be between zero and one")
  classification <- is.matrix(calibration)
  if(classification) {
    prob_check(calibration)
    prob_check(test)
    if(!identical(colnames(calibration),colnames(test))) stop("Align class columns")
    a <- possible_labels(y,calibration)
    s <- 1-calibration
    lo <- apply(ifelse(a,s,Inf),1,min)
    hi <- apply(ifelse(a,s,-Inf),1,max)
  } else {
    check_numeric(y,1)
    check_numeric(calibration,1)
    check_numeric(test,1)
    if(length(y)!=length(calibration)) stop("Calibration length mismatch")
    lo <- hi <- abs(y-calibration)
    if(any(!is.finite(hi))) stop("Nonfinite residual")
  }
  if(!is.null(cluster)) {
    id <- design_id(cluster,length(hi))
    lo <- as.numeric(tapply(lo,id,max))
    hi <- as.numeric(tapply(hi,id,max))
  }
  n <- length(hi)
  k <- ceiling((n+1)*(1-alpha))
  cut <- function(v) sort(c(v,Inf))[k]
  q <- cut(hi)
  prediction <- if(classification) 1-test<=q else cbind(lower=test-q,upper=test+q)
  structure(list(prediction=prediction,test=test,alpha=alpha,units=n,rank=k,
    cutoff=q,lower_cutoff=cut(lo),clustered=!is.null(cluster),
    classification=classification),class="dsma_conformal")
}

dsma_evaluate <- function(object,y,cluster=NULL,max_width=Inf) {
  if(!inherits(object,"dsma_conformal")) stop("Expected a DSMA prediction")
  a <- object$prediction
  n <- nrow(a)
  if(object$classification) {
    possible <- possible_labels(y,a)
    lower <- rowSums(possible & !a)==0
    upper <- rowSums(possible & a)>0
    size <- rowSums(a)
    accept <- size==1
  } else {
    check_numeric(y,n)
    if(length(y)!=n || length(max_width)!=1||!is.numeric(max_width)||
       is.na(max_width)||max_width<0) stop("Check outcomes or width")
    lower <- upper <- y>=a[,1] & y<=a[,2]
    size <- a[,2]-a[,1]
    accept <- is.finite(size) & size<=max_width
  }
  if(object$clustered && is.null(cluster)) stop("Provide held-out cluster IDs")
  id <- if(is.null(cluster)) seq_len(n) else design_id(cluster,n)
  units <- c(lower=mean(tapply(lower,id,all)),upper=mean(tapply(upper,id,all)))
  list(n=n,nominal=1-object$alpha,coverage=c(lower=mean(lower),upper=mean(upper)),
    simultaneous=units,mean_size=mean(size),acceptance=mean(accept),
    selective_error=if(any(accept)) c(lower=mean(!upper[accept]),upper=mean(!lower[accept]))
      else c(lower=NA_real_,upper=NA_real_),
    rows=data.frame(lower,upper,size,accept))
}

dsma_calibration <- function(y,prob,bins=10L) {
  prob_check(prob)
  if(is.matrix(y)||!is.numeric(bins)||length(bins)!=1||!is.finite(bins)||
     bins<1||bins!=floor(bins)) stop("Require exact labels and positive integer bins")
  z <- possible_labels(y,prob)
  j <- cbind(seq_len(nrow(prob)),max.col(prob,ties.method="first"))
  p <- prob[j]
  hit <- z[j]
  groups <- split(seq_along(p),pmin(bins,1+floor(p*bins)))
  tab <- t(vapply(groups,function(i) c(n=length(i),confidence=mean(p[i]),
                                        accuracy=mean(hit[i])),numeric(3)))
  list(brier=mean(rowSums((prob-z)^2)),logloss=-mean(log(prob[z])),
    ece=sum(tab[,1]*abs(tab[,2]-tab[,3]))/length(p),reliability=tab)
}

dsma_shift <- function(evaluation,group,weights=NULL) {
  r <- evaluation$rows
  id <- design_id(group,nrow(r))
  if(is.null(weights)) weights <- rep(1,nrow(r))
  check_numeric(weights,nrow(r))
  if(length(weights)!=nrow(r)||any(weights<0)) stop("Invalid weights")
  do.call(rbind,lapply(seq_len(max(id)),function(j) {
    i <- id==j & weights>0
    w <- weights[i]
    if(!length(w)||!is.finite(sum(w))) stop("Need positive finite group mass")
    w <- w/sum(w)
    data.frame(group=as.character(group[i][1]),n=sum(i),effective_n=1/sum(w^2),
      lower=sum(w*r$lower[i]),upper=sum(w*r$upper[i]),
      gap=sum(w*r$lower[i])-evaluation$nominal,
      size=sum(w*r$size[i]),acceptance=sum(w*r$accept[i]))
  }))
}
