library(DSMA)
library(survival)
for (omit in c(FALSE,TRUE)) {
  d <- survival::lung
  if (omit) d$age[c(2,7,10)] <- NA
  m <- coxph(Surv(time,status)~age+sex,d,na.action=na.omit)
  rows <- d[!is.na(d$age),]
  ids <- rep(1:4,length.out=nrow(rows))
  refit <- function(i) coxph(Surv(time,status)~age+sex,rows[i,])
  out <- dsma_influence_audit(m,"age",ids,refit)
  direct <- vapply(1:4,function(j) unname(coef(refit(which(ids!=j)))["age"]),0)
  stopifnot(nobs(m)<nrow(rows),out$failed==0,sum(out$rows$removed)==nrow(rows),
            max(abs(out$rows$estimate-direct))<1e-10,
            inherits(try(dsma_influence_audit(m,"age",ids[seq_len(nobs(m))],refit),
                         silent=TRUE),"try-error"))
}
set.seed(301)
id <- rep(1:50,each=20)
g <- factor(rep(c("A","B"),500),levels=c("B","A"))
y <- rpois(1000,exp(1+.4*(g=="A")+rnorm(50,0,.4)[id]))*
  rbinom(1000,1,plogis(.5-.6*(g=="A")+rnorm(50)[id]))
fit <- dsma_hierarchical(data.frame(y,g,id),"y","g","id",family="zip")
cf <- glmmTMB::fixef(fit$model)
for (avg in c(TRUE,FALSE)) {
  res <- dsma_standardize(fit,"g","B","A",integrate=avg)
  expected <- vapply(0:1,function(i) {
    u <- sum(cf$zi*c(1,i))
    v <- sum(cf$cond*c(1,i))
    p <- integrate(function(t) dnorm(t)*plogis(-u-avg*t*sqrt(fit$variance$zi$id[1])),
                   -10,10,rel.tol=1e-10)$value
    p*exp(v+avg*fit$variance$cond$id[1]/2)
  },0)
  stopifnot(max(abs(expected-c(res$baseline,res$alternative)))<1e-7)
}
