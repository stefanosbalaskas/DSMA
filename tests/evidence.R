library(DSMA)
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(345)
old <- .Random.seed
a <- dsma_allocation(c(25,15,12,30,18),d=-1:1,k=-1:1,B=5000)
stopifnot(identical(old,.Random.seed),abs(a$rows$mean[5]-a$reference_mean)<5*a$rows$mcse[5],
  all(diff(a$rows$mean[1:3])>0),all(diff(a$rows$mean[c(1,4,7)])>0),
  all(a$empirical_bounds==c(.25,.55)))
reject(dsma_allocation(1:5,prior=0:4))
for(k in 0:8) {
  paths <- combn(8,k)
  misses <- apply(paths,2,function(idx){
    z <- dsma_sequence(as.numeric(1:8 %in% idx),8,alpha=.2)
    any(is.na(z$lower)|z$lower>k|z$upper<k)
  })
  stopifnot(mean(misses)<=.2+1e-10)
}
reject(dsma_sequence(c(0,2),1))
reject(dsma_sequence(1,1,alpha=1))
p <- rep(1:10,each=2)
i <- rep(1:2,10)
y <- 1:20
r <- dsma_record(y,p,.2,"complete")
stopifnot(r$cutoff==18,dsma_record(y,p,.2)$cutoff==18,
  is.infinite(dsma_record(y,p,.01)$cutoff))
b <- dsma_bound(y/20,p,i,i+1)
stopifnot(length(unique(b$colors))==20,abs(b$proxy-1)<1e-10,
  abs(dsma_bound(y/20,y,y)$proxy-.05)<1e-10)
reject(dsma_bound(y,p,i))
reject(dsma_ranks(y,matrix(1)))
stopifnot(all(dsma_ranks(y,cbind(y-1,y+1),"empirical")==.5))
z <- dsma_crosscal(B=300)
stopifnot(z$type1[1]>z$type1[2],abs(z$coverage[3]-.95)<.06)
reject(dsma_crosscal(persons=1))
reject(dsma_crosscal(sd=rep(0,3)))
m <- dsma_hierarchical(mtcars,"mpg","wt",family="gaussian")
for(k in c("parametric","cases")) {
  u <- dsma_uncertainty(m,"wt",2,3,k,B=5)
  print(u$rows)
  stopifnot(u$valid==5,u$lower<=u$upper)
}
reject(dsma_uncertainty(m,"wt",2,3,B=1))
d <- lme4::sleepstudy
m <- dsma_hierarchical(d,"Reaction","Days","Subject",family="gaussian")
stopifnot(dsma_uncertainty(m,"Days",0,5,"cases",B=3)$valid>0)
g <- expand.grid(p=1:12,i=1:10)
g$x <- rnorm(120)
g$y <- g$x+rnorm(12)[g$p]+rnorm(10)[g$i]+rnorm(120)
m <- dsma_hierarchical(g,"y","x","p","i",family="gaussian")
reject(dsma_uncertainty(m,"x",0,1,"cases",B=2))
stopifnot(nrow(dsma_uncertainty(m,"x",0,1,B=2)$rows)==2)
g$y <- rgamma(120,shape=4)*rbinom(120,1,plogis(rnorm(12)[g$p]))
m <- dsma_hierarchical(g,"y","x","p",family="two_part")
stopifnot(is.finite(dsma_standardize(m,"x",0,1)$difference))
