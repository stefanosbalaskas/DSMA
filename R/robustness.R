dsma_tost <- function(estimate,se,margin,df=Inf,alpha=.05) {
  check_numeric(estimate,1)
  n <- length(estimate)
  check_numeric(se,n)
  check_numeric(margin,1)
  check_numeric(alpha,1)
  if(length(se)!=n || any(se<=0) || length(margin)!=1 || margin<=0 ||
     length(alpha)!=1 || alpha<=0 || alpha>=.5 || !is.numeric(df) ||
     !is.null(dim(df)) || !length(df) || !(length(df) %in% c(1,n)) ||
     anyNA(df) || any(df<=0)) stop("Invalid uncertainty or decision controls")
  left <- stats::pt((estimate+margin)/se,df,lower.tail=FALSE)
  right <- stats::pt((estimate-margin)/se,df)
  radius <- stats::qt(alpha,df,lower.tail=FALSE)*se
  data.frame(p_lower=left,p_upper=right,p_tost=pmax(left,right),
             equivalent=pmax(left,right)<alpha,
             eq_low=estimate-radius,eq_high=estimate+radius)
}

dsma_multiverse <- function(data,choices,analyse) {
  if(!is.data.frame(data)||!nrow(data)||!is.list(choices)||!length(choices)||
     is.null(names(choices))||anyNA(names(choices))||any(!nzchar(names(choices)))||
     anyDuplicated(names(choices))||any(lengths(choices)==0)||
     any(names(choices) %in% c("id","estimate","se","df","estimand","scale","error","warning")))
    stop("Supply data and named decision vectors")
  grid <- expand.grid(choices,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  if(anyDuplicated(grid)) stop("Duplicate specifications")
  out <- lapply(seq_len(nrow(grid)),function(i) {
    warn <- character()
    z <- tryCatch(withCallingHandlers({
      a <- analyse(data,grid[i,,drop=FALSE])
      if(!is.list(a)) stop("Return a named list")
      for(j in c("estimate","se","df")) {
        v <- a[[j]]
        if(!is.numeric(v)||length(v)!=1||is.na(v)||
           (j!="df"&&!is.finite(v))||(j!="estimate"&&v<=0)) stop("Invalid ",j)
      }
      for(j in c("estimand","scale")) {
        v <- a[[j]]
        if(!is.character(v)||length(v)!=1||is.na(v)||!nzchar(trimws(v))) stop("Invalid ",j)
      }
      data.frame(estimate=unname(a$estimate),se=unname(a$se),df=unname(a$df),
                 estimand=a$estimand,scale=a$scale,error="")
    },warning=function(w) {
      warn <<- c(warn,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) data.frame(estimate=NA_real_,se=NA_real_,df=NA_real_,
       estimand=NA_character_,scale=NA_character_,error=conditionMessage(e)))
    z$warning <- paste(warn,collapse=" | ")
    z
  })
  cbind(id=seq_len(nrow(grid)),grid,do.call(rbind,out))
}

dsma_robustness <- function(results,margin,alpha=.05,weights=NULL) {
  r <- results
  if(!is.data.frame(r)||!nrow(r)||
     !all(c("estimate","se","df","estimand","scale") %in% names(r))||
     anyNA(r[,c("estimand","scale")])||length(unique(r$estimand))!=1||
     length(unique(r$scale))!=1||!nzchar(trimws(as.character(r$estimand[1])))||
     !nzchar(trimws(as.character(r$scale[1])))||any(nzchar(r$error))||
     any(nzchar(r$warning))) stop("Resolve failed or warned fits and align targets and scales")
  n <- nrow(r)
  z <- dsma_tost(r$estimate,r$se,margin,r$df,alpha)
  if(is.null(weights)) weights <- rep(1,n)
  check_numeric(weights,n)
  if(length(weights)!=n||any(weights<0)||sum(weights)<=0||!is.finite(sum(weights)))
    stop("Invalid model weights")
  w <- weights/sum(weights)
  x <- r$estimate
  avg <- sum(w*x)
  between <- sum(w*(x-avg)^2)
  rad <- stats::qt(alpha/2,r$df,lower.tail=FALSE)*r$se
  decision <- ifelse(z$equivalent,"equivalent",ifelse(x-rad>margin,"positive",
              ifelse(x+rad< -margin,"negative","inconclusive")))
  evidence <- data.frame(r,z,weight=w,low=x-rad,high=x+rad,
                         practical=abs(x)>margin,decision=decision)
  conclusion <- if(n==1) "single specification" else if(length(unique(decision))>1)
    "assumption-sensitive" else if(decision[1]=="inconclusive") "inconclusive" else
    paste("consistent",decision[1])
  structure(list(evidence=evidence,margin=margin,alpha=alpha,
    conclusion=conclusion,range=range(x),positive_share=mean(x>0),
    negative_share=mean(x<0),practical_share=mean(abs(x)>margin),
    average=avg,between_sd=sqrt(between),
    mixture_sd=sqrt(sum(w*r$se^2)+between)),class="dsma_robustness")
}

plot.dsma_robustness <- function(x,...) {
  d <- x$evidence
  d <- d[order(d$estimate),]
  i <- seq_len(nrow(d))
  graphics::plot(i,d$estimate,type="n",ylim=range(d$low,d$high,x$margin,-x$margin),
                 xlab="Specification rank",ylab=as.character(d$scale[1]),...)
  graphics::abline(h=0,col="grey50")
  graphics::abline(h=c(-1,1)*x$margin,lty=2,col="#AA512D")
  graphics::segments(i,d$low,i,d$high,col="#496878")
  graphics::points(i,d$estimate,pch=19,col="#00776C")
  invisible(d)
}

dsma_influence <- function(data,person,item,estimate,item2=NULL) {
  n <- nrow(data)
  design_id(person,n)
  design_id(item,n)
  if(!is.null(item2)) design_id(item2,n)
  run <- function(d) {
    a <- estimate(d)
    check_numeric(a,1)
    if(length(a)!=1) stop("Expected one estimate")
    unname(a)
  }
  full <- run(data)
  remove <- function(x,y=NULL,unit) {
    x <- as.character(x)
    y <- if(is.null(y)) x else as.character(y)
    do.call(rbind,lapply(unique(c(x,y)),function(j) {
      keep <- x!=j & y!=j
      a <- tryCatch(run(data[keep,,drop=FALSE]),error=identity)
      failed <- inherits(a,"error")
      data.frame(unit=unit,id=j,removed=sum(!keep),full=full,
        deleted=if(failed) NA_real_ else a,change=if(failed) NA_real_ else a-full,
        error=if(failed) conditionMessage(a) else "")
    }))
  }
  rbind(remove(person,unit="person"),remove(item,item2,"item"))
}
