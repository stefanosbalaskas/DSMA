library(DSMA)
d <- mtcars
d$am <- factor(d$am)
fit <- dsma_hierarchical(d,"mpg",c("am","wt"),family="gaussian")
a <- dsma_standardize(fit,"am","0","1")
m <- lm(mpg~am+wt,d)
em <- as.data.frame(emmeans::emmeans(m,~am))
me <- marginaleffects::avg_comparisons(m,variables="am",vcov=FALSE)
set.seed(89)
s <- matrix(rnorm(32*99),32)
y <- rnorm(32)
p <- DHARMa::getQuantile(simulations=s,observed=y,integerResponse=FALSE,method="PIT")
err <- c(emmeans=max(abs(c(a$baseline,a$alternative)-em$emmean)),
         marginaleffects=abs(a$difference-me$estimate),
         DHARMa=max(abs(dsma_ranks(y,s,"empirical")-p)))
print(err)
stopifnot(length(err)==3,all(err<c(1e-3,1e-3,1e-10)))
write.csv(data.frame(reference=names(err),error=unname(err)), "parity.csv",row.names=FALSE)
x <- dsma_crosscal(B=10000,seed=706)
print(x)
write.csv(x,"crossed.csv",row.names=FALSE)
print(sessionInfo())

set.seed(302)
p <- rep(1:12,each=8)
a <- sample(1:10,96,TRUE)
b <- (a+sample(1:9,96,TRUE)-1)%%10+1
A <- outer(a,1:10,"==")*1
B <- outer(b,1:10,"==")*1
P <- outer(p,p,"==")*1
K <- list(P,tcrossprod(A+B),tcrossprod(A-B),P*tcrossprod(A+B)/2,diag(96))
H <- diag(96)-1/96
D <- sapply(K,function(M) as.vector(H%*%M%*%H))
G <- crossprod(D)
X <- G/sqrt(diag(G))
out <- do.call(rbind,lapply(1:50,function(i) {
  y <- rnorm(96)+rnorm(12)[p]+as.vector((A+B)%*%rnorm(10))
  f <- dsma_components(y,p,a,b)
  q <- as.vector(crossprod(D,as.vector(tcrossprod(y))))
  ref <- lm.fit(G,q)$coefficients
  z <- q/sqrt(diag(G))
  loss <- sum(z^2)
  coef <- numeric(5)
  for(j in 1:5) for(cols in combn(5,j,simplify=FALSE)) {
    m <- lm.fit(X[,cols,drop=FALSE],z)
    if(all(m$coefficients>=0)&&sum(m$residuals^2)<loss) {
      loss <- sum(m$residuals^2)
      coef[] <- 0
      coef[cols] <- m$coefficients
    }
  }
  data.frame(draw=i,raw=max(abs(ref-f$rows$raw)),
    constrained=max(abs(coef-f$rows$nonnegative)),boundary=f$boundary)
}))
print(summary(out))
stopifnot(max(out$raw,out$constrained)<1e-8)
write.csv(out,"membership.csv",row.names=FALSE)

# Dense random-intercept fits versus independent mean-square calculations.
set.seed(124)
inference <- do.call(rbind,lapply(1:12,function(j){
  d <- expand.grid(p=factor(1:12),i=factor(1:9))
  y <- matrix(rnorm(108),12)+rnorm(12,sd=2)+rep(rnorm(9,sd=2),each=12)
  d$y <- c(y)
  mod <- lme4::lmer(y~1+(1|p)+(1|i),data=d,
    control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-10)))
  ref <- as.data.frame(lme4::VarCorr(mod))
  vc <- dsma_vc(y,B=100)$rows
  data.frame(draw=j,variance=max(abs(vc$estimate-ref$vcov[match(c("p","i","Residual"),ref$grp)])),
    mean_variance=abs(dsma_small(y)$variance-as.numeric(stats::vcov(mod)[1,1])))
}))
print(summary(inference))
stopifnot(max(inference$variance,inference$mean_variance)<.001)
write.csv(inference,"inference.csv",row.names=FALSE)
study <- replicate(2000,{
  y <- matrix(rnorm(48),8)+rnorm(8)+rep(rnorm(6),each=8)
  a <- dsma_small(y)
  c(valid=a$variance>0,normal=abs(mean(y))<=qnorm(.975)*sqrt(max(a$variance,0)),
    adjusted=isTRUE(a$low<=0 && a$high>=0))
})
print(rowMeans(study))
