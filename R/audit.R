audit_table <- function(x) {
  if(is.data.frame(x)) return(x)
  if(inherits(x,c("dsma_fit","dsma_qualification","dsma_hierarchy"))) return(x$table)
  if(inherits(x,"dsma_robustness")) return(x$evidence)
  if(inherits(x,"dsma_screen")) return(x$candidates)
  if(inherits(x,"dsma_missing")) return(x$sensitivity)
  if(inherits(x,c("zeroinfl","hurdle","survreg")))
    return(data.frame(term=names(stats::coef(x)),estimate=unname(stats::coef(x))))
  if(is.matrix(x)) return(as.data.frame(x))
  if(is.list(x)) {
    if(is.data.frame(x$prediction)||is.matrix(x$prediction))
      return(as.data.frame(x$prediction))
    if(is.matrix(x$reliability)) return(as.data.frame(x$reliability))
    if(is.data.frame(x$rows)) return(x$rows)
    if(is.list(x$splits)) return(do.call(rbind,lapply(x$splits,function(s)
      data.frame(train=length(s$train),test=length(s$test),excluded=s$excluded))))
    if(!is.null(x$ordinary)) return(data.frame(moment=names(x$ordinary),
      ordinary=x$ordinary,trimmed=x$trimmed))
  }
  NULL
}

audit_values <- function(x) {
  if(is.data.frame(x)||inherits(x,c("zeroinfl","hurdle","survreg"))) return(NULL)
  if(!is.list(x)) x <- list(value=x)
  ans <- list()
  for(n in names(x)) {
    v <- x[[n]]
    if(is.atomic(v)&&is.null(dim(v))&&length(v)>0&&length(v)<=6)
      ans[[n]] <- paste(format(v,digits=7),collapse=", ")
  }
  if(length(ans)) data.frame(metric=names(ans),value=unlist(ans,use.names=FALSE))
}

dsma_audit <- function(data,outcome=NULL,steps=list(),assumptions=character(),
                       seed=1L,title="Scientific audit") {
  if(!is.data.frame(data)||!nrow(data)||!is.character(title)||length(title)!=1||
     is.na(title)||!is.character(assumptions)||anyNA(assumptions)) stop("Invalid audit inputs")
  if(!is.list(steps)||length(steps) && (is.null(names(steps))||anyNA(names(steps))||
     any(!nzchar(names(steps)))||anyDuplicated(names(steps)))) stop("Name each analysis")
  args <- list(data=data,outcome=outcome,steps=steps,assumptions=assumptions,
               seed=seed,title=title)
  restore <- design_seed(seed,1)
  on.exit(restore())
  notes <- character()
  if(!is.null(outcome)) {
    if(length(outcome)!=1||!is.character(outcome)||!outcome %in% names(data)||
       !is.numeric(data[[outcome]])) stop("Choose one numeric outcome")
    x <- data[[outcome]]
    if(any(!is.finite(x))) notes <- "Descriptive summaries omit nonfinite rows. Other steps receive original data."
    if(any(names(steps) %in% c("Shape","Robust"))) stop("Reserved step name")
    steps <- c(list(Shape=function(d,r) dsma_shape(x[is.finite(x)]),
                    Robust=function(d,r) dsma_robust(x[is.finite(x)])),steps)
  }
  if(!length(steps)) stop("Provide outcome or analysis steps")
  results <- tables <- list()
  status <- character()
  for(n in names(steps)) {
    warn <- character()
    ans <- tryCatch(withCallingHandlers({
      z <- steps[[n]](data,results)
      if(is.null(z)) stop("Empty result")
      list(result=z,table=audit_table(z),values=audit_values(z))
    },warning=function(w) {
      warn <<- c(warn,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=identity)
    if(inherits(ans,"error")) {
      status[n] <- "failed"
      if(length(warn)) notes <- c(notes,paste(n,unique(warn)))
      notes <- c(notes,paste(n,conditionMessage(ans)))
      next
    }
    z <- ans$result
    results[[n]] <- z
    if(!is.null(ans$values)) tables[[paste(n,"summary")]] <- ans$values
    if(!is.null(ans$table)) tables[[paste(n,"evidence")]] <- ans$table
    if(inherits(z,c("dsma_hierarchy","dsma_qualification")) && any(z$table$status!="ok"))
      warn <- c(warn,"Inspect qualification table for warnings or failures.")
    if(is.list(z)&&is.character(z$status)&&any(z$status %in% c("review","weak","nonpositive"))) warn <- c(warn,"Inspect diagnostics and any excluded draws before using intervals.")
    if(inherits(z,"dsma_fit")) {
      warn <- c(warn,"Row-wise validation assumes independent observations.")
      if(any(z$table$status!="ok")) warn <- c(warn,"Incomplete or excluded candidates.")
      if(any(z$table$flag,na.rm=TRUE)) warn <- c(warn,"Holm-adjusted lack of fit detected.")
    }
    if(inherits(z,"dsma_robustness")) warn <- c(warn,"Pointwise intervals. Specifications can be dependent.")
    if(inherits(z,"dsma_missing")) warn <- c(warn,"Missingness assumptions are unverified.")
    if(inherits(z,"dsma_conformal") && !is.finite(z$cutoff)) warn <- c(warn,"Unbounded conformal cutoff.")
    if(is.list(z)&&identical(z$status,"invalid_negative")) warn <- c(warn,"Negative variance. No valid standard error.")
    if(is.data.frame(z)&&"error" %in% names(z)&&any(nzchar(z$error))) warn <- c(warn,"Failed analyses in evidence table.")
    if(length(warn)) notes <- c(notes,paste(n,unique(warn)))
    status[n] <- if(length(warn)) "review" else "ok"
  }
  structure(list(title=title,version=as.character(utils::packageVersion("DSMA")),
    R=R.version.string,seed=seed,n=nrow(data),assumptions=assumptions,
    limitations=c("Results depend on the supplied data and analytical choices.",notes),
    register=data.frame(step=names(status),status=unname(status)),
    tables=tables,results=results,inputs=args),class="dsma_audit")
}

plot.dsma_audit <- function(x,...) {
  old <- graphics::par(mfrow=c(2,2),mar=c(4,4,3,1))
  on.exit(graphics::par(old))
  for(n in names(x$results)) {
    z <- x$results[[n]]
    if(inherits(z,c("dsma_shape","dsma_screen","dsma_missing","dsma_robustness")))
      graphics::plot(z,...)
    if(inherits(z,"dsma_qualification") && length(z$residuals)) graphics::plot(z)
    if(inherits(z,"dsma_fit")&&length(z$details)) {
      d <- z$table
      if(any(is.finite(d$cv_logloss))) graphics::barplot(d$cv_logloss,
        names.arg=d$family,main=n,ylab="Held-out log loss",col="#00776C",las=2)
      graphics::plot(z,main=paste(n,names(z$details)[1]))
    }
  }
}
