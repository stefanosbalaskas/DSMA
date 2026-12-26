library(DSMA)
set.seed(170)
d <- data.frame(x=rnorm(120),z=rnorm(120),g=rep(1:12,10))
d$y <- d$x+.5*d$z+rnorm(12)[d$g]+rnorm(120)
d$count <- rpois(120,exp(.3*d$x))
d$yes <- rbinom(120,1,plogis(d$x))
d$pos <- exp(.2*d$y)
a <- dsma_regression(d,"y",c("x","z"),ordered=TRUE)
b <- dsma_regression(d,"count","x","poisson",cluster="g")
c1 <- dsma_regression(d,"yes","x","binomial")
g <- dsma_regression(d,"pos","x","gamma")
ref <- lm(y~x+z,d)
stopifnot(max(abs(a$tables$cases$cook-cooks.distance(ref)))<1e-12,
  nrow(a$tables$tests)==6,is.finite(b$tables$fit$expected_zeros),
  abs(c1$tables$fit$expected_zeros-sum(d$yes==0))<1e-5,
  nrow(g$tables$coefficients)==2)
l <- dsma_assumptions(lme4::lmer(y~x+(1|g),d))
tmb <- dsma_assumptions(glmmTMB::glmmTMB(y~x+(1|g),data=d))
stopifnot(nrow(l$tables$random)==1,nrow(tmb$tables$random)==1)
d$y[seq(2,120,5)] <- NA
d$y[1] <- 15
o <- dsma_outliers(d,c("x","z","y"),trees=16)
stopifnot(nrow(o$tables$multivariate)==120,is.na(o$tables$multivariate$lof[2]),
  any(o$tables$univariate$grubbs,na.rm=TRUE))
internal <- getFromNamespace("isolation_scores","DSMA")
stopifnot(all(is.finite(internal(matrix(1,10,2),2))))
r <- dsma_relationships(d,c("x","y","z"))
completed <- lapply(1:4,function(i) ifelse(is.na(d$y),d$x+rnorm(120),d$y))
m <- dsma_missingness(d,c("y","x","z"),group="g",predictors=c("x","z"),
  bounds=c(-20,20),threshold=0,completed=completed,mcar=TRUE)
u <- dsma_missingness(d,c("y","x"),bounds=c(-20,20))
stopifnot(m$tables$little$df==2,nrow(m$tables$pooled)==1,
  abs(u$tables$means$mar-mean(d$y,na.rm=TRUE))<1e-9)
w <- dsma_regression(d,"y","x")
stopifnot(identical(w$tables$cases$row,which(!is.na(d$y))))
grDevices::pdf(tempfile(),width=9,height=8)
for(obj in list(a,r,m,o)) for(k in dsma_plots(obj)) plot(obj,type=k)
dsma_panel(a)
grDevices::dev.off()
tmp <- tempfile()
dsma_report(m,tmp,c("html","replay","json"))
stopifnot(identical(dsma_tables(m),dsma_tables(do.call(m$constructor,
  readRDS(file.path(tmp,"inputs.rds"))))))
unlink(tmp,recursive=TRUE)
stopifnot(inherits(try(dsma_regression(d,"y",c("x","x")),silent=TRUE),"try-error"))
