library(DSMA)
set.seed(210)
d <- expand.grid(person=1:16,item=1:12)
d$x <- rnorm(nrow(d))
d$z <- rnorm(nrow(d))
d$y <- 3+.6*d$x+.4*d$z+rnorm(16)[d$person]+rnorm(12)[d$item]+rnorm(nrow(d),sd=.4)
d$hit <- rbinom(nrow(d),1,plogis(.1+.5*d$x))
d$amp <- d$hit*rgamma(nrow(d),shape=3,scale=exp(.2+.3*d$x)/3)
spec <- list(base="x",adjusted=c("x","z"))
fit <- dsma_auto(d,"y",spec,"continuous",B=29)
binary <- dsma_auto(d,"hit",spec[1],B=29)
scr <- dsma_auto(d,"amp",spec[1],"nonnegative",B=29)
cross <- dsma_auto(d,"y",spec[1],"continuous","person","item",folds=2,B=29)

stopifnot(all(fit$tables$qualification$eligible),all(scr$tables$qualification$eligible),
          nrow(cross$tables$folds)==4,all(cross$tables$folds$excluded>0),
          binary$tables$measurement$type=="binary")
targets <- fit$tables$targets[c("estimand","scale","population","conditioning")]
targets$population[1] <- "other"
m <- dsma_auto(d,"y",spec,"continuous",targets=targets,B=9)
stopifnot(all(is.na(m$tables$qualification$rank)))
bad <- dsma_auto(d,"hit",spec[1],"fraction","person",B=9)
stopifnot(bad$tables$qualification$status=="failed")
d$rare <- as.numeric(d$x>0)*(d$x^2+.1)
suspect <- dsma_auto(d,"rare",spec[1],"nonnegative",B=9)
stopifnot(!suspect$tables$qualification$eligible)
d$copy <- d$x
sing <- dsma_auto(d,"amp",list(both=c("x","copy")),"nonnegative",B=9)
stopifnot(!sing$tables$qualification$eligible)
grouped <- dsma_auto(d,"amp",spec[1],"nonnegative","person",folds=2,B=9)
stopifnot(grouped$tables$measurement$type=="nonnegative")
grDevices::pdf(tempfile(),width=9,height=7)
for(k in dsma_plots(fit)) plot(fit,type=k)
plot(bad)
grDevices::dev.off()
tmp <- tempfile()
dsma_export(dsma_publication(fit),tmp,c("xlsx","json","html"))
unlink(tmp,recursive=TRUE)
state <- .Random.seed
s <- dsma_misspecification(reps=20)
stopifnot(identical(state,.Random.seed),s$difference[2]>0,all(s$mcse>=0))
stopifnot(inherits(try(dsma_auto(d,"y",list("x")),silent=TRUE),"try-error"))

set.seed(211)
grid <- expand.grid(person=1:12,item=1:10,trial=1:6)
grid$x <- rnorm(nrow(grid))
u <- scale(1:12)[grid$person]
v <- scale(1:10)[grid$item]
grid$amp <- rbinom(nrow(grid),1,plogis(.4+.3*grid$x+u+v))*
  rgamma(nrow(grid),shape=5,scale=exp(.2*grid$x+.4*u-.3*v)/5)
for(person in list(NULL,"person")) {
  result <- dsma_auto(grid,"amp",spec[1],"nonnegative",person,"item",folds=2,B=9,seed=211,marginal=is.null(person))
  mode <- if(is.null(person)) "item" else "crossed"
  blocks <- dsma_design(grid$person,grid$item,mode,2,211)$splits
  stopifnot(result$tables$qualification$holdout==mode,
            nrow(result$tables$predictions)==nrow(grid))
  for(j in seq_along(blocks)) {
    block <- blocks[[j]]
    rows <- which(result$tables$predictions$fold==j)
    stopifnot(identical(rows,block$test))
    for(key in c(person,"item"))
      stopifnot(!any(grid[[key]][rows]%in%grid[[key]][block$train]))
  }
}
