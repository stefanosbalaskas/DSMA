library(DSMA)
x <- c(1,2,-1,-2,.5,.2,0)
a <- dsma_tost(mean(x),sd(x)/sqrt(length(x)),1.5,length(x)-1)
stopifnot(abs(a$p_lower-t.test(x,mu=-1.5,alternative="greater")$p.value)<1e-12,
 abs(a$p_upper-t.test(x,mu=1.5,alternative="less")$p.value)<1e-12,
 max(abs(c(a$eq_low,a$eq_high)-t.test(x,conf.level=.9)$conf.int))<1e-12)
r <- dsma_multiverse(mtcars,list(adj=c(FALSE,TRUE),term=c("wt","hp")),function(d,s) {
  fit <- lm(reformulate(c("wt",if(s$adj) "hp",if(s$term=="hp") "disp"),"mpg"),data=d)
  list(estimate=coef(fit)["wt"],se=sqrt(vcov(fit)["wt","wt"]),df=df.residual(fit),
       estimand="example",scale="mpg")
})
stopifnot(nrow(r)==4,all(r$error==""))
w <- 1:4
b <- dsma_robustness(r,1,weights=w)
stopifnot(abs(b$average-weighted.mean(r$estimate,w))<1e-12,
 abs(b$mixture_sd^2-(weighted.mean(r$se^2+r$estimate^2,w)-b$average^2))<1e-10)
r$estimate <- c(-2,0,2,1)
r$se <- c(.1,.1,.1,10)
b <- dsma_robustness(r,1)
stopifnot(identical(b$evidence$decision,c("negative","equivalent","positive","inconclusive")),
 b$conclusion=="assumption-sensitive")
r$scale[1] <- "log"
stopifnot(inherits(try(dsma_robustness(r,1),silent=TRUE),"try-error"))
err <- dsma_multiverse(mtcars,list(a=1:2),function(d,s) stop("failure"))
stopifnot(all(err$error=="failure"),inherits(try(dsma_robustness(err,1),silent=TRUE),"try-error"))
d <- mtcars
z <- dsma_influence(d,1:nrow(d),d$cyl,function(dat) coef(lm(mpg~wt,dat))[2])
stopifnot(max(abs(z$change[z$unit=="person"]+dfbeta(lm(mpg~wt,d))[,2]))<1e-10)
m <- dsma_influence(data.frame(y=1:4),1:4,1:4,function(d) mean(d$y),c(2,3,4,1))
stopifnot(all(m$removed[m$unit=="item"]==2))
