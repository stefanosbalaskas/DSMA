library(DSMA)
set.seed(180)
a <- dsma_compare(PlantGrowth,"weight","group",margin=.5)
b <- dsma_effects(sleep[20:1,],"extra","group","paired","ID")
stopifnot(nrow(a$tables$intervals)==3,abs(b$tables$intervals$estimate-1.58)<1e-8,
  abs(a$tables$welch$F-oneway.test(weight~group,PlantGrowth)$statistic)<1e-9)
x <- dsma_model_compare(mtcars,"mpg",list(weight="wt",both=c("wt","hp")),folds=4)
stopifnot(nrow(x$tables$predictions)==64,
  identical(x$tables$predictions$fold[1:32],x$tables$predictions$fold[33:64]))
d <- expand.grid(p=factor(1:16),i=factor(1:12))
d$x <- rnorm(nrow(d))
d$y <- d$x+rnorm(16)[d$p]+rnorm(12)[d$i]+rnorm(nrow(d))
v <- dsma_validation(d,"y","x",4,"p","i")
stopifnot(nrow(v$tables$folds)==16,
  nrow(dsma_validation(d,"y","x",4,stimulus="i")$tables$folds)==4,
  nrow(dsma_validation(d,"y","x",4,participant="p")$tables$folds)==4)
m <- dsma_multilevel(d,"y","p","i","x")
stopifnot(nrow(m$tables$random)==28,abs(m$tables$intervals$estimate[2]-1)<.25)
s <- dsma_sensitivity(mtcars,"mpg","wt",list(simple="wt",adjusted=c("wt","hp")))
z <- dsma_conclusions(data.frame(label=letters[1:3],estimate=c(-2,0,2),
  low=c(-3,-.1,1),high=c(-1,.1,3)),.25)
stopifnot(z$tables$decision$conclusion=="sensitive",s$tables$decision$conclusion=="below")
r <- dsma_reliability(attitude,c("rating","learning","raises"),B=49)
revdata <- attitude
revdata$raises <- 100-revdata$raises
rr <- dsma_reliability(revdata,c("rating","learning","raises"),"raises",c(0,100),B=49)
stopifnot(isTRUE(all.equal(r$tables,rr$tables)))
p <- dsma_sample_size(c(10,30,50),c(8,20),1,B=499,cost=c(30,10,1))
stopifnot(nrow(p$tables$designs)==6,nrow(dsma_sample_size(3,3,0,B=50)$tables$choice)==0)
grDevices::pdf(tempfile(),width=11,height=8)
for(obj in list(a,b,x,v,m,s,z,r,p)) {
  for(k in dsma_plots(obj)) plot(obj,type=k)
  stopifnot(isTRUE(all.equal(dsma_tables(obj),dsma_tables(do.call(obj$constructor,obj$inputs)))))
}
grDevices::dev.off()
tmp <- tempfile()
dsma_report(x,tmp,c("html","json","replay","pdf"))
unlink(tmp,recursive=TRUE)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(dsma_compare(sleep[-2,],"extra","group","paired","ID"))
reject(dsma_validation(mtcars,"mpg","mpg"))
reject(dsma_sensitivity(mtcars,"mpg","hp",list(a="wt")))
reject(dsma_conclusions(data.frame(label="bad",estimate=1,low=2,high=3)))
