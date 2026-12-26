library(DSMA)
set.seed(2020)
d <- expand.grid(person=1:18,item=1:12)
d$x <- rnorm(18)[d$person]+rnorm(12)[d$item]+rnorm(nrow(d))
d$z <- rnorm(nrow(d))
d$y <- 20+1.5*d$x+.3*d$z+rnorm(18)[d$person]+rnorm(12)[d$item]+rnorm(nrow(d))
d$y[c(1,38)] <- NA
spec <- list(simple="x",adjusted=c("x","z"))
fit20 <- dsma_decision(d,"y","x",spec,.1,"person","item",c(0,40),B=29)
t20 <- fit20$tables

stopifnot(nrow(t20$cases)==428,all(is.na(t20$candidates$first_share)),
  t20$assessment$status=="review few clusters",t20$dependence$units[3]==214,
  !any(t20$predictions$row%in%c(1,38)))
grDevices::pdf(tempfile(),width=9,height=7)
for(k in dsma_plots(fit20)) plot(fit20,type=k)
grDevices::dev.off()
tmp <- tempfile()
dsma_export(dsma_publication(fit20),tmp,c("xlsx","html","json"))
stopifnot(length(list.files(tmp))==3)
unlink(tmp,recursive=TRUE)
one <- dsma_decision(d,"y","x",spec,participant="person",B=9)
a <- dsma_decision(d,"y","x",spec,B=9)
stopifnot(a$tables$assessment$status=="unbounded missing outcomes",
          one$tables$assessment$covariance=="cluster HC1")
for(m in c(0,2,100)) {
  r <- dsma_decision(d,"y","x",spec,m,limits=c(-1000,1000),B=9)
  stopifnot(nrow(r$tables$bounds)==2)
}
threshold <- abs(a$tables$intervals$estimate[1])
ambiguous <- dsma_decision(d,"y","x",spec[1],threshold,limits=c(0,40),B=9)
stopifnot(ambiguous$tables$decision$conclusion=="uncertain",
          ambiguous$tables$assessment$status=="review missing outcomes")
wide <- dsma_decision(d,"y","x",spec,limits=c(-1e6,1e6),B=9)
stopifnot(wide$tables$assessment$status=="review missing outcomes",
          all(wide$tables$bounds$minimum<0),all(wide$tables$bounds$maximum>0))
d$y <- -d$y
r <- dsma_decision(d,"y","x",spec,limits=c(-40,0),B=9)
stopifnot(r$tables$decision$conclusion=="below")
r <- dsma_decision(mtcars,"mpg","wt",list(base="wt",full=c("wt","hp")),B=9)
stopifnot(r$tables$assessment$observed==32)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
reject(dsma_bounds(d,"y","x",spec,c(-1,0)))
reject(dsma_decision(d,"y","x",list(wrong="z")))
reject(dsma_dependence(d,"person","person"))
