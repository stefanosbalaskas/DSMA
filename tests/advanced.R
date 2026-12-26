library(DSMA)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(235)
p <- rep(1:8,1:8+4)
n <- length(p)
a <- sample(1:9,n,TRUE)
b <- (a+sample(1:8,n,TRUE)-1)%%9+1
y <- rnorm(n)
P <- outer(p,p,"==")*1
A <- outer(a,1:9,"==")*1
B <- outer(b,1:9,"==")*1
K <- list(P,tcrossprod(A+B),tcrossprod(A-B),P*tcrossprod(A+B)/2,diag(n))
R <- diag(n)-1/n
M <- sapply(K,function(k) as.vector(R%*%k%*%R))
G <- crossprod(M)
q <- as.numeric(crossprod(M,as.vector(tcrossprod(y))))
X <- G/sqrt(diag(G))
z <- q/sqrt(diag(G))
best <- sum(z^2)
solution <- numeric(5)
for(j in 1:5) for(cols in combn(5,j,simplify=FALSE)) {
  fit <- lm.fit(X[,cols,drop=FALSE],z)
  loss <- sum(fit$residuals^2)
  if(all(fit$coefficients>=0)&&loss<best) {
    best <- loss
    solution[] <- 0
    solution[cols] <- fit$coefficients
  }
}
for(target in c("row","person")) {
  w <- if(target=="row") rep(1/n,n) else 1/(8*tabulate(p)[p])
  u <- dsma_components(y,p,a,b,target,shock=c(0,.3))
  err <- c(G-u$gram,q-u$moments,solve(G,q)-u$rows$raw,
    solution-u$rows$nonnegative,
    sapply(K,function(k) sum(w*(k%*%w)))-u$rows$load,
    diff(u$sensitivity$variance)-.09)
  cat("ADVANCED",target,"dense and subset reference",max(abs(err)),"\n")
  stopifnot(max(abs(err))<1e-8)
}
reject(dsma_components(y,p,a,a))
reject(dsma_components(y,p,a,b,shock=-1))
reject(dsma_components(y,p,rep(1,n),rep(2,n)))
s <- dsma_surface(c(25,15,12,30,18),list(flat=rep(1,5),strong=1:5),B=3000)
stopifnot(nrow(s)==50,all(abs(subset(s,d==0 & k==0)$mean-
  subset(s,d==0 & k==0)$reference)<.01))
reject(dsma_surface(1:5,list(1:5)))
r <- dsma_regret(cbind(c(0,0),c(-2,3)))
stopifnot(abs(r$rows$probability[2]-.6)<1e-8,abs(r$worst-1.2)<1e-8)
r <- dsma_regret(diag(3),c(0,1,1),.4)
stopifnot(abs(r$worst-.8)<1e-8,r$expected_cost<=.400001)
reject(dsma_regret(1))
reject(dsma_regret(diag(3),1:3,0))
calls <- 0
h <- dsma_stop(function(t) {calls <<- calls+1; 1},100,.5)
stopifnot(calls==h$audited,calls<100,h$decision=="above",
 identical(h$rows,dsma_stop(rep(1,100),100,.5)$rows),
 dsma_stop(c(0,1),2,.5)$decision=="equal",
 dsma_stop(0,20,.5)$decision=="continue",
 dsma_stop(function(t) 0,10,.8)$decision=="below")
for(j in 1:15) {
  draws <- sample(0:1,40,replace=TRUE)
  stopifnot(identical(dsma_stop(function(t) draws[t],40,.45),
                      dsma_stop(draws,40,.45)))
}
reject(dsma_stop(1,1,2))
reject(dsma_stop(function(t) 0,0,.4))
reject(dsma_stop(function(t) 0,3,.4,targets=0))
reject(dsma_stop(function(t) 2,3,.4))
prob <- cbind(a=c(.8,.5,.1),b=c(.2,.5,.9))
labels <- rbind(c(TRUE,FALSE),c(TRUE,TRUE),c(TRUE,FALSE))
colnames(labels) <- colnames(prob)
u <- dsma_partial(prob,labels,c(.4,.7))
stopifnot(all(u$rows$minimum_errors==1),all(u$rows$errors==c(2,1)),
 u$prediction[2]=="a")
d <- expand.grid(p=1:9,i=1:9)
d$x <- rnorm(81)
d$y <- 3*d$x
learn <- list(null=function(tr,te) rep(mean(tr$y),nrow(te)),
 linear=function(tr,te) {
   stopifnot(!"y" %in% names(te))
   predict(lm(y~x,tr),te)
 })
seed <- .Random.seed
u <- dsma_nested(d,"y",d$p,d$i,learn,"crossed")
stopifnot(identical(seed,.Random.seed),u$rmse<1e-10,sum(u$rows$selected)==9)
for(o in u$splits) for(f in o$inner) {
  stopifnot(all(c(f$train,f$test) %in% o$train))
  for(v in list(d$p,d$i)) stopifnot(!length(intersect(v[o$test],v[o$train])),
   !length(intersect(v[f$test],v[f$train])))
}
reject(dsma_nested(d,"y",d$p,d$i,list()))
reject(dsma_nested(d,"y",d$p,d$i,list(bad=function(a,b) rep(0,100))))
