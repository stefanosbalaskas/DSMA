library(DSMA)
set.seed(7301)
m <- 80
d <- data.frame(id=rep(seq_len(m),each=24),x=rep(c(0,1),12*m))
n <- nrow(d)
eta <- 1+.25*d$x+rnorm(m,0,.4)[d$id]
zi <- -.8+.3*d$x+rnorm(m,0,.85)[d$id]
active <- rbinom(n,1,plogis(-zi))
Y <- list(gaussian=eta+rnorm(n),poisson=rpois(n,exp(eta)),
  gamma=rgamma(n,shape=4,scale=exp(eta)/4),
  two_part=active*rgamma(n,shape=4,scale=exp(eta)/4),
  zip=active*rpois(n,exp(eta)),zinb=active*rnbinom(n,mu=exp(eta),size=3))
tab <- do.call(rbind,lapply(names(Y),function(f){
  d$y <- Y[[f]]
  fit <- dsma_hierarchical(d,"y","x",person="id",family=f)
  print(fit$table)
  z <- dsma_standardize(fit,"x",0,1)
  cf <- glmmTMB::fixef(fit$model)
  # Independent fixed-only calculation for this random-intercept fixture.
  inspect <- function(x) {
    new <- d; new$x <- x
    eta <- predict(fit$model,newdata=new,type="link",re.form=NA)
    eta0 <- sum(cf$cond*c(1,x))
    stopifnot(max(abs(eta-eta0))<1e-7)
    mu <- if(f=="gaussian") eta0 else exp(eta0+as.numeric(fit$variance$cond[[1]])/2)
    if(!fit$zero) return(c(value=mu,spread=0,reconstructed=mu))
    zero <- predict(fit$model,newdata=new,type="zlink",re.form=NA)
    zero0 <- sum(cf$zi*c(1,x))
    sigma <- sqrt(as.numeric(fit$variance$zi[[1]]))
    active_prob <- function(b) integrate(function(t)
       plogis(-b-sigma*t)*dnorm(t),-Inf,Inf,rel.tol=1e-10)$value
    c(value=mu*active_prob(zero0),spread=diff(range(zero)),
      reconstructed=mu*mean(vapply(zero,active_prob,numeric(1))))
  }
  l <- inspect(0)
  h <- inspect(1)
  j <- 1
  stopifnot(abs(l[j]-z$baseline)<1e-7,abs(h[j]-z$alternative)<1e-7)
  data.frame(family=f,status=z$status,base=z$baseline,other=z$alternative,
    fixedbase=l[1],fixedother=h[1],fixeddifference=h[1]-l[1],spread0=l[2],spread1=h[2],
    difference=z$difference,b0=cf$cond[1],b1=cf$cond[2],
    v=as.numeric(fit$variance$cond[[1]]),
    a0=if(fit$zero) cf$zi[1] else NA_real_,a1=if(fit$zero) cf$zi[2] else NA_real_,
    u=if(fit$zero) as.numeric(fit$variance$zi[[1]]) else 0)
}))
write.csv(tab,"families.csv",row.names=FALSE)
stopifnot(all(tab$status=="ok"))
print(sessionInfo())

