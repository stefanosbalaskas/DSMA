library(DSMA)
stopifnot(dsma_measure(1:10)$type[1]=="count",
  dsma_measure(seq(.1,1,.1))$type=="fraction",
  !dsma_compatible(c("mean","median"),rep("ms",2),rep("all",2),rep("new",2)),
  inherits(try(dsma_measure(1:10,"binary"),silent=TRUE),"try-error"))
set.seed(99)
old <- .Random.seed
a <- dsma_qualify(mtcars,"mpg","wt",type="continuous",B=29)
stopifnot(identical(old,.Random.seed),a$table$status=="ok")
ref <- numeric(nrow(mtcars))
for(b in a$splits) ref[b$test] <- predict(lm(mpg~wt,mtcars[b$train,]),mtcars[b$test,])
d <- lme4::sleepstudy
m <- dsma_qualify(d,"Reaction","Days","Subject",type="continuous",B=19)
other <- nlme::lme(Reaction~Days,random=~1|Subject,data=d,method="ML")
err <- c(a$predictions$gaussian-ref,
  a$table$rmse-sqrt(mean((mtcars$mpg-ref)^2)),
  lme4::fixef(m$models$gaussian)-nlme::fixef(other),
  as.numeric(logLik(m$models$gaussian)-logLik(other)))
cat("DSMA9 max absolute difference",max(abs(err)),"n",length(err),"\n")
stopifnot(length(err)==36,max(abs(err))<1e-6,m$table$status=="ok")
g <- expand.grid(p=1:12,i=1:9)
g$x <- rnorm(nrow(g))
g$y <- g$x+rnorm(12)[g$p]+rnorm(9)[g$i]+rnorm(nrow(g))
q <- dsma_qualify(g,"y","x","p","i",B=19)
print(q$table)
stopifnot(is.finite(q$table$rmse),length(q$splits)==9,
  all(q$residuals$gaussian>0 & q$residuals$gaussian<1))
for(b in q$splits) for(j in c("p","i"))
  stopifnot(!length(intersect(g[[j]][b$train],g[[j]][b$test])))
g$copy <- g$x
bad <- dsma_qualify(g,"y",c("x","copy"),B=9)
stopifnot(!bad$table$identified,bad$table$status!="ok")
for(y in list(rbinom(108,1,.5),rnbinom(108,mu=4,size=2),rgamma(108,4))) {
  g$y <- y
  res <- dsma_qualify(g,"y","x",B=19)
  print(res$table)
  stopifnot(all(is.finite(res$table$rmse)))
}
set.seed(481)
sim <- replicate(100,{
  x <- runif(120,-1,1)
  e <- rnorm(120)
  y <- x+e
  z <- x+4*x^2+e
  f <- function(v) dsma_qualify(data.frame(x,v),"v","x",type="continuous",B=39)
  u <- f(y)
  w <- f(z)
  ci <- confint.default(u$models$gaussian)["x",]
  c(u$table$rmse,w$table$rmse,ci[1]<=1 && ci[2]>=1,
    u$table$pit_tail,w$table$pit_tail)
})
cat("DSMA9 RMSE correct and omitted quadratic, Wald coverage, tail rates",rowMeans(sim),"\n")
stopifnot(all(is.finite(sim)),mean(sim[2,])>mean(sim[1,]),mean(sim[3,])>.8)
