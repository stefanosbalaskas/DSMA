library(DSMA)
d <- lme4::sleepstudy
m <- dsma_hierarchical(d,"Reaction","Days","Subject",
  slopes=list(Subject="Days"),family="gaussian")
r <- lme4::lmer(Reaction~Days+(1+Days|Subject),d,REML=FALSE)
s <- dsma_standardize(m,"Days",0,5)
err <- c(s$baseline-lme4::fixef(r)[1],s$difference-5*lme4::fixef(r)[2],
  as.numeric(logLik(m$model))-as.numeric(logLik(r)))
cat("DSMA1 slope differences",err,"\n")
stopifnot(max(abs(err))<.002)
set.seed(62)
g <- data.frame(x=rep(0:1,each=300))
g$y <- rgamma(600,4,rate=exp(-g$x/3))*rbinom(600,1,.65)
z <- dsma_hierarchical(g,"y","x")
u <- dsma_standardize(z,"x",0,1)
e <- c(u$baseline,u$alternative)-as.numeric(tapply(g$y,g$x,mean))
cat("DSMA1 hurdle differences",e,"\n")
stopifnot(z$family=="two_part",max(abs(e))<.001)
g$y <- rpois(600,3+g$x)*rbinom(600,1,.7)
z <- dsma_hierarchical(g,"y","x",family="zip")
other <- pscl::zeroinfl(y~x|x,data=g)
delta <- max(abs(predict(other,type="response")-predict(z$model,type="response")))
cat("DSMA1 ZIP maximum difference",delta,"\n")
stopifnot(delta<.001)
g$y <- rnbinom(600,mu=6,size=2)*rbinom(600,1,.6)
stopifnot(is.finite(dsma_standardize(dsma_hierarchical(g,"y","x",
  family="zinb"),"x",0,1)$difference))
g$id <- rep(1:30,20)
g$y <- rpois(600,exp(1+.2*g$x+rnorm(30,0,.4)[g$id]))
pm <- dsma_hierarchical(g,"y","x","id",family="poisson")
aa <- dsma_standardize(pm,"x",0,1)
bb <- dsma_standardize(pm,"x",0,1,integrate=FALSE)
v <- pm$variance$cond[[1]][1,1]
target <- integrate(function(t) bb$baseline*exp(t*sqrt(v))*dnorm(t),-10,10)$value
cat("DSMA1 integration error",aa$baseline-target,"\n")
stopifnot(abs(aa$baseline-target)<1e-6,
  inherits(try(dsma_standardize(pm,"x",0,1,weights=0),silent=TRUE),"try-error"),
  inherits(try(dsma_hierarchical(g,"y","x",slopes=list(id="x")),silent=TRUE),"try-error"))
set.seed(94)
old <- .Random.seed
a <- dsma_calibrate(B=200,seed=10)
stopifnot(identical(old,.Random.seed),all(abs(a$type1+a$coverage-1)<1e-12))
set.seed(10)
x <- seq(-1,1,length.out=80)
ref <- replicate(200,{
  f <- lm(rnorm(80)~x)
  b <- coef(f)[2]
  se <- sqrt(sandwich::vcovHC(f,type="HC3")[2,2])
  c(b,abs(b)>qt(.975,78)*se,abs(b+.4)>qt(.975,78)*se)
})
dif <- rowMeans(ref)-unlist(a[2,c("bias","type1","power")])
cat("DSMA1 sandwich differences",dif,"\n")
stopifnot(max(abs(dif))<1e-10)
