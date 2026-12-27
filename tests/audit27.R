library(DSMA)
fit <- lm(mpg~wt+hp,mtcars)
a <- dsma_check(fit,"wt")
stopifnot(nrow(a$influence$rows)==32,summary(a)$failed_deletions==0,
 abs(a$influence$rows$estimate[1]-coef(lm(mpg~wt+hp,mtcars[-1,]))["wt"])<1e-8)
plot(a)
dsma_visual_audit(fit)
bad <- dsma_check(lm(mpg~wt+I(2*wt),mtcars))
stopifnot(bad$health$review)
f <- glm(breaks~wool+tension,poisson(),warpbreaks)
stopifnot(dsma_check(f,"woolB")$influence$failed==0)
u <- lm(breaks~wool,warpbreaks)
stopifnot(dsma_check(u,"woolB",warpbreaks$wool)$influence$failed==2)
tiny <- data.frame(x=1:5,y=c(1,2,3,4,-10))
stopifnot(any(dsma_check(lm(y~x,tiny),"x")$influence$rows$reversed))
sleep <- lme4::sleepstudy
refit <- function(i) lme4::lmer(Reaction~Days+(1|Subject),sleep[i,])
m <- refit(1:nrow(sleep))
r <- dsma_check(m,"Days",sleep$Subject,refit)
stopifnot(r$influence$failed==0,nrow(r$influence$rows)==18)
d <- data.frame(method=letters[1:5],estimate=c(1,-1,.1,.4,NA),low=c(.7,-2,-.1,.1,NA),high=c(2,-.9,.2,.9,NA))
z <- dsma_conclusion_map(d,"Change",.3,TRUE)
stopifnot(identical(z$rows$decision,c("above","below","inside","uncertain","unavailable")),
   length(dsma_check(fit,conclusion=z)$actions$action)>1)
g <- glmmTMB::glmmTMB(breaks~wool+tension,data=warpbreaks,family=poisson())
stopifnot(dsma_check(g)$health$converged)
s <- survival::coxph(survival::Surv(time,status)~age, data=survival::lung)
stopifnot(dsma_check(s)$residual$type=="martingale")
sem <- lavaan::cfa("visual =~ x1 + x2 + x3",data=lavaan::HolzingerSwineford1939)
stopifnot(nrow(dsma_check(sem)$residual$rows)==6)
if(requireNamespace("nlme",quietly=TRUE)) {
  f <- nlme::lme(Reaction~Days,random=~1|Subject,data=sleep)
  stopifnot(nrow(dsma_check(f)$residual$rows)==180)
}
if(requireNamespace("mgcv",quietly=TRUE)) {
  f <- mgcv::gam(mpg~wt+hp,data=mtcars)
  stopifnot(dsma_check(f)$health$converged)
}
f <- lme4::glmer(cbind(incidence,size-incidence)~period+(1|herd),lme4::cbpp,family=binomial())
stopifnot(nrow(dsma_check(f)$residual$rows)==56)

missing <- mtcars
missing$wt[4] <- NA
for(action in list(stats::na.omit,stats::na.exclude)) {
  z <- dsma_check(lm(mpg~wt,missing,na.action=action))
  stopifnot(z$residual$omitted==1,nrow(z$residual$rows)==31,
    any(grepl("Reconcile",z$actions$action)))
}
