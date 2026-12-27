library(DSMA)
set.seed(220)
f <- expand.grid(subject=1:36,trial=1:10)
f$x <- rnorm(nrow(f))
f$y <- plogis(-.3+.6*f$x+rnorm(36)[f$subject]+rnorm(nrow(f)))
frac <- dsma_fractional(f,"y","x","subject")
cv <- dsma_auto(f,"y",list(base="x"),"fraction","subject",grouped_fraction=TRUE,B=19)
eta <- c(-3,-.4,0,.7,2)
var22 <- c(0,.1,.7,1.8,4)

stopifnot(nrow(frac)==2,all(frac$se>0),cv$tables$qualification$status=="review",
  nrow(cv$tables$predictions)==nrow(f),all(is.na(cv$tables$qualification$rank)))
stopifnot(identical(eta,dsma_marginal(eta,var22,"identity")),
  max(abs(dsma_marginal(eta,0)-plogis(eta)))<1e-10,
  all(dsma_marginal(eta,var22,"log")>=exp(eta)))
s <- dsma_auto(lme4::sleepstudy,"Reaction",list(days="Days"),"continuous","Subject",
  slopes=list(Subject="Days"),marginal=TRUE,B=9)
stopifnot(nrow(s$tables$predictions)==180,all(is.finite(s$tables$predictions$predicted)))
for(scenario in c("normal","interaction","heavy_tail","heterogeneous")) {
  sim <- dsma_misspecification(reps=9,scenario=scenario)
  stopifnot(all(sim$scenario==scenario),all(is.finite(sim$difference)))
}
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
bad(dsma_marginal(1,-1))
bad(dsma_auto(f,"y",list(a="x"),"fraction","subject",slopes=list(subject="x")))
bad(dsma_fractional(f,"y","x"))
