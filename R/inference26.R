dsma_matching <- function(mask,method=c("maximum","greedy","weighted"),weights=NULL) {
  method <- match.arg(method)
  stopifnot(is.matrix(mask),is.logical(mask),!anyNA(mask),any(mask))
  ij <- which(mask,arr.ind=TRUE)
  i <- ij[,1]
  j <- ij[,2]
  n <- length(i)
  if(method=="greedy") {
    keep <- logical(n)
    for(k in order(rowSums(mask)[i]+colSums(mask)[j],i,j))
      keep[k] <- !(i[k]%in%i[keep] || j[k]%in%j[keep])
  } else {
    stopifnot(n*(as.double(nrow(mask))+ncol(mask))<=1e7)
    cost <- rep(1,n)
    if(method=="weighted") {
      stopifnot(is.numeric(weights),identical(dim(weights),dim(mask)),
                all(is.finite(weights[mask])))
      w <- weights[mask]
      cost <- 2*min(dim(mask))+1+w/max(1,max(abs(w)))
    }
    mat <- rbind(outer(unique(i),i,"=="),outer(unique(j),j,"=="))*1
    # The bipartite incidence matrix is totally unimodular.
    fit <- lpSolve::lp("max",cost,mat,rep("<=",nrow(mat)),rep(1,nrow(mat)))
    stopifnot(fit$status==0,all(abs(fit$solution-round(fit$solution))<1e-6))
    keep <- fit$solution>.5
  }
  stopifnot(!anyDuplicated(i[keep]),!anyDuplicated(j[keep]))
  data.frame(person=i[keep],item=j[keep],row.names=NULL)
}

dsma_matching_compare <- function(mask,weights=NULL) {
  methods <- c("greedy","maximum",if(!is.null(weights)) "weighted")
  do.call(rbind,lapply(methods,function(m) {
    z <- dsma_matching(mask,m,weights)
    data.frame(method=m,used=nrow(z),available=sum(mask),fraction=nrow(z)/sum(mask),
      weight=if(is.null(weights)) NA_real_ else sum(weights[as.matrix(z)]))
  }))
}

dsma_matching_sensitivity <- function(x,B=99L,level=.95,seed=1L) {
  risk_alpha(level)
  stopifnot(is.matrix(x),is.numeric(x),!any(is.infinite(x)),!any(is.nan(x)))
  restore <- design_seed(seed,B)
  on.exit(restore())
  mask <- !is.na(x)
  stopifnot(nrow(dsma_matching(mask))>=2)
  pairs <- lapply(seq_len(B),function(k)
    dsma_matching(mask,"weighted",matrix(stats::runif(length(x)),nrow(x))))
  rows <- do.call(rbind,lapply(pairs,function(z) {
    y <- x[as.matrix(z)]
    m <- mean(y)
    d <- stats::qt((1+level)/2,length(y)-1)*stats::sd(y)/sqrt(length(y))
    d <- ifelse(d>0,d,NA_real_)
    data.frame(used=length(y),estimate=m,low=m-d,high=m+d)
  }))
  list(rows=rows,pairs=pairs,unique_sets=length(unique(pairs)),seed=seed)
}

contrast26 <- function(model,term) {
  stopifnot(inherits(model,"lmerMod"),lme4::isREML(model),
    is.null(attr(lme4::getME(model,"X"),"col.dropped")))
  beta <- lme4::fixef(model)
  if(is.character(term)) {
    stopifnot(length(term)==1,term%in%names(beta))
    term <- as.numeric(names(beta)==term)
  }
  stopifnot(is.numeric(term),is.null(dim(term)),length(term)==length(beta),
    all(is.finite(term)),any(term!=0),is.null(names(term))||identical(names(term),names(beta)))
  unname(term)
}

test26 <- function(model,L,method,level,rhs) {
  risk_alpha(level)
  stopifnot(is.numeric(rhs),length(rhs)==1,is.finite(rhs))
  est <- sum(L*lme4::fixef(model))
  df <- Inf
  if(method=="Wald") {
    se <- sqrt(drop(L%*%as.matrix(stats::vcov(model))%*%L))
  } else {
    if(method=="Kenward-Roger") {
      V <- pbkrtest::vcovAdj(model)
      se <- sqrt(drop(L%*%as.matrix(V)%*%L))
      df <- as.numeric(pbkrtest::Lb_ddf(matrix(L,nrow=1),stats::vcov(model),V))
    } else {
    ans <- lmerTest::contest1D(lmerTest::as_lmerModLmerTest(model),L,ddf=method,rhs=rhs)
    se <- ans[["Std. Error"]]
    df <- ans[["df"]]
    }
  }
  stopifnot(length(se)==1,is.finite(se),se>0,length(df)==1,df>0)
  t <- (est-rhs)/se
  h <- stats::qt((1+level)/2,df)*se
  data.frame(method,estimate=est,se,df,statistic=t,p=2*stats::pt(-abs(t),df),
    low=est-h,high=est+h)
}

dsma_satterthwaite <- function(model,term,level=.95,rhs=0) {
  test26(model,contrast26(model,term),"Satterthwaite",level,rhs)
}

dsma_kenward_roger <- function(model,term,level=.95,rhs=0) {
  test26(model,contrast26(model,term),"Kenward-Roger",level,rhs)
}

dsma_fixed_tests <- function(model,term,level=.95,rhs=0) {
  L <- contrast26(model,term)
  do.call(rbind,lapply(c("Wald","Satterthwaite","Kenward-Roger"),
    function(m) test26(model,L,m,level,rhs)))
}

dsma_failure_audit <- function(model) {
  stopifnot(inherits(model,"merMod"))
  info <- model@optinfo
  messages <- unlist(info$conv$lme4$messages)
  data.frame(singular=lme4::isSingular(model),
    nonconverged=any(info$conv$opt!=0)||any(!grepl("boundary .*singular",messages)),
    dropped=length(attr(lme4::getME(model,"X"),"col.dropped")),
    messages=paste(messages,collapse=" | "))
}

dsma_boot_precision <- function(exceed,valid,level=.95,looks=1L) {
  risk_alpha(level)
  for(z in list(exceed,valid,looks))
    stopifnot(is.numeric(z),length(z)==1,is.finite(z),z==floor(z))
  stopifnot(valid>=1,exceed>=0,exceed<=valid,looks>=1)
  p <- exceed/valid
  ci <- stats::binom.test(exceed,valid,conf.level=1-(1-level)/looks)$conf.int
  data.frame(exceed,valid,p=(exceed+1)/(valid+1),mcse=sqrt(p*(1-p)/valid),
             lower=ci[1],upper=ci[2])
}

dsma_boot_interval <- function(x,level=.95) {
  risk_alpha(level)
  q <- stats::quantile(x$draws$pivot,c((1+level)/2,(1-level)/2),na.rm=TRUE,names=FALSE)
  x$observed$estimate-q*x$observed$se
}

dsma_boot_failures <- function(x) {
  d <- x$draws
  data.frame(attempted=nrow(d),invalid=sum(!is.finite(d$pivot)),
    singular=sum(d$singular,na.rm=TRUE),nonconverged=sum(d$nonconverged,na.rm=TRUE),
    errors=sum(nzchar(d$error)))
}

dsma_boot_test <- function(model,term,B=999L,level=.95,rhs=0,seed=1L,looks=1L) {
  L <- contrast26(model,term)
  obs <- test26(model,L,"Wald",level,rhs)
  restore <- design_seed(seed,B)
  on.exit(restore())
  stopifnot(B>=2,all(stats::weights(model)==1),is.null(attr(stats::model.frame(model),"na.action")))
  # Shift the simulated fixed mean onto the null contrast.
  shift <- as.vector(lme4::getME(model,"X")%*%L)*(obs$estimate-rhs)/sum(L^2)
  y <- stats::simulate(model,nsim=B,re.form=NA)
  one <- function(k) {
    f <- lme4::refit(model,y[[k]]-shift)
    a <- dsma_failure_audit(f)
    t <- test26(f,L,"Wald",level,rhs)$statistic
    data.frame(pivot=ifelse(a$nonconverged,NA_real_,t),singular=a$singular,
      nonconverged=a$nonconverged,error="")
  }
  draws <- do.call(rbind,lapply(seq_len(B),function(k)
    tryCatch(one(k),error=function(e) data.frame(pivot=NA_real_,singular=NA,nonconverged=NA,error=conditionMessage(e)))))
  valid <- sum(is.finite(draws$pivot))
  stopifnot(valid>=2)
  precision <- dsma_boot_precision(sum(abs(draws$pivot)>=abs(obs$statistic),na.rm=TRUE),
    valid,level,looks)
  out <- list(observed=obs,draws=draws,precision=precision,seed=seed,level=level,rhs=rhs)
  out$interval <- dsma_boot_interval(out,level)
  out$failures <- dsma_boot_failures(out)
  out
}

dsma_boot_calibrate <- function(model,term,stages=c(499L,1999L,9999L),
                                level=.95,rhs=0,seed=1L) {
  stopifnot(length(stages)>0,all(diff(stages)>0))
  history <- list()
  for(n in stages) {
    z <- dsma_boot_test(model,term,n,level,rhs,seed,length(stages))
    p <- z$precision
    history[[length(history)+1]] <- data.frame(B=n,p)
    if(p$upper<1-level || p$lower>1-level) break
  }
  z$history <- do.call(rbind,history)
  z
}

dsma_inference_compare <- function(model,term,B=999L,level=.95,rhs=0,seed=1L) {
  rows <- dsma_fixed_tests(model,term,level,rhs)
  b <- dsma_boot_test(model,term,B,level,rhs,seed)
  r <- b$observed
  r$method <- "Bootstrap t"
  r$df <- NA_real_
  r$p <- b$precision$p
  r$low <- b$interval[1]
  r$high <- b$interval[2]
  list(rows=rbind(rows,r),fit=dsma_failure_audit(model),bootstrap=b,rhs=rhs,level=level)
}

dsma_inference_plot <- function(x) {
  d <- x$rows
  i <- seq_len(nrow(d))
  graphics::plot(d$estimate,i,xlim=range(d$low,d$high,x$rhs),yaxt="n",ylab="",
    xlab="Contrast",pch=19,col="#00665F")
  graphics::segments(d$low,i,d$high,i,col="#00665F",lwd=2)
  graphics::axis(2,i,d$method,las=1,cex.axis=.75)
  graphics::abline(v=x$rhs,lty=2)
  invisible(d)
}

dsma_inference_report <- function(x) {
  p <- x$bootstrap$precision
  a <- 1-x$level
  list(tests=x$rows,diagnostics=x$fit,failures=x$bootstrap$failures,
    precision=p,agreement=length(unique(x$rows$p<a))==1,
    review=any(x$fit$singular,x$fit$nonconverged,x$bootstrap$failures$invalid>0,
      x$bootstrap$failures$singular>0,p$lower<=a && p$upper>=a))
}

dsma_contrast_inference <- function(model,contrasts,level=.95) {
  risk_alpha(level)
  stopifnot(is.matrix(contrasts),nrow(contrasts)>0)
  tab <- do.call(rbind,lapply(seq_len(nrow(contrasts)),function(i)
    data.frame(contrast=i,dsma_fixed_tests(model,contrasts[i,],level))))
  tab$holm <- stats::ave(tab$p,tab$method,FUN=function(p) stats::p.adjust(p,"holm"))
  tab
}

dsma_df_diagnostics <- function(model,term) {
  a <- dsma_fixed_tests(model,term)
  data.frame(method=a$method,df=a$df,se_ratio=a$se/a$se[1],
    width_ratio=(a$high-a$low)/(a$high[1]-a$low[1]),singular=lme4::isSingular(model))
}

dsma_matching_plot <- function(mask,method=c("maximum","greedy","weighted"),weights=NULL) {
  method <- match.arg(method)
  z <- dsma_matching(mask,method,weights)
  edge <- which(mask,arr.ind=TRUE)
  graphics::plot(edge[,2],edge[,1],xlim=c(.5,ncol(mask)+.5),ylim=c(nrow(mask)+.5,.5),
    pch=16,col="#B1C6CB",xlab="Item",ylab="Participant",
    main=paste(method,"matching |",nrow(z),"of",sum(mask)))
  graphics::points(z$item,z$person,pch=18,cex=1.5,col="#00665F")
  invisible(z)
}
