library(DSMA)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(dsma_gain(c(-1e200,1e200),1:2,1:2))
reject(dsma_design(c(1,1,2),c(1,2,1),mode="crossed",folds=2))
reject(dsma_conformal(1e308,-1e308,0))
p <- cbind(a=.6,b=.4)
reject(dsma_partial(p,p>1,.5))
reject(dsma_missing(c(1,2,NA),c(0,4),probability=c(1e-310,.5,.5)))
reject(dsma_pool(list(1:4,2:5),function(x)c(1,-1)))
reject(dsma_allocation(c(0,0,0,0,1),rep(1e-200,5),B=10))
reject(dsma_screen(1:10*1e200,B=2))
reject(dsma_nested(mtcars,"mpg",1:32,1:32,
  list(bad=function(a,b) rep(1e200,nrow(b)))))
f <- suppressWarnings(dsma_fit(1:10*1e200,families="norm",B=1))
stopifnot(f$table$status=="Nonfinite parameters")
f <- suppressWarnings(dsma_fit(1:10*1e-200,families="norm",B=1))
stopifnot(f$table$status=="Nonfinite likelihood")
invisible(dsma_pit(1:12/13,rep(1:4,3),stratum=rep(1:2,each=6),B=9))
# An adversarial order can exhaust every surviving total.
path <- c(rep(0,40),rep(1,40))
stopifnot(dsma_stop(function(j) path[j],80,.1)$decision=="empty",
          anyNA(dsma_cumulative(path+1,80,2)$lower))
q <- dsma_gain(c(1,-1,-1,1),c(1,1,2,2),c(1,2,1,2))
stopifnot(q$status=="invalid_negative")
m <- dsma_hierarchical(mtcars,"mpg","wt",family="gaussian")
# Reproduce the reporting path for a fit previously flagged by a reviewer.
m$table$status <- "review"
u <- dsma_uncertainty(m,"wt",2,3,B=2)
stopifnot(is.na(u$lower),u$status=="review")
a <- dsma_audit(mtcars,steps=list(negative=function(d,r) q,
  interval=function(d,r) u,blank=function(d,r) data.frame()))
stopifnot(all(a$register$status[1:2]=="review"))
tmp <- tempfile()
dsma_report(a,tmp,"pdf")
unlink(tmp,recursive=TRUE)
(function() {
  old <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH=old))
  Sys.setenv(PATH=tempdir())
  reject(dsma_report(a,tempfile(),"docx"))
})()
g <- data.frame(y=1:20,x=1:20)
fit <- dsma_hierarchical(g,"y","x",family="poisson")
reject(dsma_standardize(fit,"x",1,1e6))

invisible(try(dsma_hierarchical(transform(mtcars,duplicate=wt),"mpg",
  c("wt","duplicate"),family="gaussian"),silent=TRUE))

# Solver status, malformed returns and infeasible weights must fail closed.
verify <- getFromNamespace("regret_solution","DSMA")
reject(verify(list(status=2),diag(2),1-diag(2),NULL,NULL))
reject(verify(list(status=0,solution=c(.5,.4,1),objval=1),diag(2),1-diag(2),NULL,NULL))
reject(verify(list(status=0,solution=c(.5,.5,.5),objval=.5),diag(2),1-diag(2),c(1,2),1))
