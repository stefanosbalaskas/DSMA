library(DSMA)
set.seed(160)
d <- expand.grid(p=1:10,i=1:8)[-c(3,6,9,13,22,44,65),]
d$y <- rnorm(10)[d$p]+rnorm(8)[d$i]+rnorm(nrow(d))
write.csv(d,"fixture.csv",row.names=FALSE)
s <- dsma_sparse(d,"y","p","i")
stopifnot(s$converged)
test <- with(d,dsma_boundary_test(y,p,i))
n <- dsma_normality(d,"y",bootstrap=49)$tables$normality
m <- dsma_selection(c(1,2,4,NA),c(-.5,0,.5))
p <- dsma_power(12,9,.8,B=50000,seed=160)$rows
r <- c(Fstat=test$Fstat,pvalue=test$p,mean=unname(s$coefficients$cond[1]),
  person=as.numeric(s$variance$cond$p),item=as.numeric(s$variance$cond$i),
  residual=stats::sigma(s$model)^2,AD=n$statistic[1],CvM=n$statistic[2],
  KS=n$statistic[3],JB=n$statistic[4],SW=n$statistic[5],tilt=m$rows$estimate[3],
  power=p$power,null_rate=p$null_rate)
write.csv(data.frame(metric=names(r),R=r),"native.csv",row.names=FALSE)

set.seed(166)
large <- expand.grid(p=factor(seq_len(500)),i=factor(seq_len(100)))
large$y <- rnorm(500)[large$p]+rnorm(100)[large$i]+rnorm(nrow(large))
big <- dsma_sparse(large,"y","p","i")
stopifnot(big$converged)
cat("SPARSE",nrow(large),big$status,stats::sigma(big$model),"\n")

set.seed(170)
d <- data.frame(x=rnorm(160),z=rnorm(160))
d$y <- 1+.8*d$x-.5*d$z+rnorm(160,sd=exp(.3*d$x))
d$missing <- d$y
d$missing[seq(3,160,4)] <- NA
write.csv(d,"diagnostic-fixture.csv",row.names=FALSE)
a <- dsma_regression(d,"y",c("x","z"),ordered=TRUE)$tables
m <- dsma_missingness(d,c("missing","x","z"),predictors=c("x","z"),
  bounds=c(-15,15),delta=c(-1,1),mcar=TRUE)$tables
o <- dsma_outliers(d,c("x","z","y"),trees=16)$tables
r <- dsma_relationships(d,c("x","y"))$tables
v <- c(beta=a$coefficients$estimate[2],hc3=a$coefficients$robust_se[2],
  vif=a$collinearity$vif[1],hat=max(a$cases$hat),cook=max(a$cases$cook),
  student=max(abs(a$cases$studentized)),dfbeta=max(a$cases$max_dfbeta),
  BP=a$tests$statistic[1],DW=a$tests$statistic[3],White=a$tests$statistic[6],
  distance=max(o$multivariate$distance),rho=r$associations$estimate,
  ipw=m$means$ipw,lower=m$means$lower,upper=m$means$upper,
  shift=m$shift$estimate[3],little=m$little$statistic)
write.csv(data.frame(metric=names(v),R=unname(v)),"diagnostic-native.csv",row.names=FALSE)

set.seed(180)
d <- data.frame(x=rnorm(120),z=rnorm(120),g=rep(0:1,60),id=rep(1:60,each=2))
d$y <- 1+.8*d$x-.5*d$z+.3*d$g+rnorm(120)
d$b <- d$x+rnorm(120)
d$c <- d$x+rnorm(120)
w <- dsma_compare(d,"y","g",margin=.5)$tables$intervals
pair <- dsma_effects(d,"y","g","paired","id")$tables$intervals
v <- dsma_validation(d,"y",c("x","z"),folds=5,seed=180)$tables
d$fold <- v$predictions$fold
write.csv(d,"workflow-fixture.csv",row.names=FALSE)
r <- dsma_reliability(d,c("x","b","c"),B=199)$tables
s <- dsma_sensitivity(d,"y","x",list(base=c("x","z")))$tables$intervals
p <- dsma_sample_size(20,12,.8,B=1000)$tables$designs
v1 <- v$scores
values <- c(welch=w$p,welch_low=w$low,hedges=w$standardized,tost=w$equivalence_p,
  paired=pair$p,dz=pair$standardized,alpha=r$scale$alpha,std_alpha=r$scale$standardized,
  corrected=r$items$corrected[1],deleted=r$items$deleted[1],rmse=v1$RMSE,mae=v1$MAE,
  coverage=v1$coverage,intercept=v1$intercept,slope=v1$slope,
  pred_low=v$predictions$low[1],pred_high=v$predictions$high[1],
  ols_low=s$low[1],hc3_low=s$low[2],wilson=p$lower)
write.csv(data.frame(metric=names(values),R=unname(values)),"workflow-native.csv",row.names=FALSE)
cat("PLANNING",p$power,"\n")
writeLines(as.character(p$power),"planning-rate.txt")

y <- c(.1,.45,-.5,.9,.55,.3)
se <- c(.14,.16,.13,.21,.17,.12)
a <- dsma_meta(y,se)
f <- dsma_meta(y,se,method="fixed")$tables$summary
r <- a$tables$summary
b <- dsma_bayesian(.3,.2,prior_sd=.5,margin=.1)$tables$intervals
set.seed(190)
u <- rnorm(400)
w <- .4*u+rnorm(400)
d <- data.frame(x1=u+rnorm(400),x2=.8*u+rnorm(400),x3=1.2*u+rnorm(400),
  x4=w+rnorm(400),x5=w+rnorm(400),x6=w+rnorm(400),g=rep(0:1,200))
write.csv(d,"synthesis-fixture.csv",row.names=FALSE)
o <- dsma_omega(d,names(d)[1:3])$tables$scale
v <- dsma_validity(d,list(F1=names(d)[1:3],F2=names(d)[4:6]))
eq <- dsma_equivalence(d,"x1","g",.3)$tables$test
m <- dsma_multiverse_analysis(d,"x1","x2",c("x3","x4"))$tables$intervals
result <- c(fixed=f$estimate,meta=r$estimate,meta_se=r$se,tau2=r$tau2,Q=r$Q,I2=r$I2,
 posterior=b$estimate,post_sd=b$sd,posterior_above=b$above,inside=b$inside,
 log_bf=b$log_BF10,pred_low19=b$predictive_low,omega=o$omega,composite=o$composite,
 ave=o$AVE,htmt=v$tables$pairs$HTMT,left=eq$left,right=eq$right,equiv=eq$p,
 universe_min=min(m$estimate),universe_max=max(m$estimate))
write.csv(data.frame(metric=names(result),R=unname(result)),"synthesis-native.csv",row.names=FALSE)
dsma_export(dsma_publication(a,"Illustrative synthesis"),"example19")

set.seed(2020)
d <- expand.grid(person=1:18,item=1:12)
d$x <- rnorm(18)[d$person]+rnorm(12)[d$item]+rnorm(nrow(d))
d$z <- rnorm(nrow(d))
d$y <- 20+1.5*d$x+.3*d$z+rnorm(18)[d$person]+rnorm(12)[d$item]+rnorm(nrow(d))
d$y[c(1,38)] <- NA
spec <- list(simple="x",adjusted=c("x","z"))
fit20 <- dsma_decision(d,"y","x",spec,.1,"person","item",c(0,40),B=29)
t20 <- fit20$tables

write.csv(d,"decision-fixture.csv",row.names=FALSE)
write.csv(t20$predictions,"decision-folds.csv",row.names=FALSE)
a20 <- dsma_decision(d,"y","x",spec,B=19)$tables
g20 <- dsma_decision(d,"y","x",spec,participant="person",B=19)$tables
vals <- c(estimate=t20$intervals$estimate[2],two_way=t20$intervals$se[2],
  one_way=g20$intervals$se[2],hc3=a20$intervals$se[2],low=t20$intervals$low[2],
  bound_min=t20$bounds$minimum[2],bound_max=t20$bounds$maximum[2],
  cross_rmse=t20$scores$RMSE[2],cross_mae=t20$scores$MAE[2],
  effective=t20$dependence$effective_units[1],max_share=t20$dependence$largest_share[2],
  max_cook=max(t20$cases$cook[t20$cases$model=="adjusted"]),
  skew=t20$shape[[1]],kurtosis=t20$shape[[2]],bowley=t20$shape[[3]])
write.csv(data.frame(metric=names(vals),R=unname(vals)),"decision-native.csv",row.names=FALSE)
dsma_export(dsma_publication(fit20,"Crossed evidence"),"decision20")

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

write.csv(d,"auto-fixture.csv",row.names=FALSE)
write.csv(fit$tables$predictions,"auto-folds.csv",row.names=FALSE)
write.csv(cross$tables$predictions,"auto-cross.csv",row.names=FALSE)
out <- do.call(rbind,lapply(list(fit,binary,scr,cross),function(x) x$tables$scores))
write.csv(data.frame(metric=paste0("auto",1:15),R=as.vector(t(as.matrix(out[,2:4])))),
  "auto-native.csv",row.names=FALSE)
write.csv(dsma_misspecification(n=200,reps=500,seed=210),"misspecification.csv",row.names=FALSE)
dsma_export(dsma_publication(fit,"Qualification example"),"auto21")

set.seed(220)
f <- expand.grid(subject=1:36,trial=1:10)
f$x <- rnorm(nrow(f))
f$y <- plogis(-.3+.6*f$x+rnorm(36)[f$subject]+rnorm(nrow(f)))
frac <- dsma_fractional(f,"y","x","subject")
cv <- dsma_auto(f,"y",list(base="x"),"fraction","subject",grouped_fraction=TRUE,B=19)
eta <- c(-3,-.4,0,.7,2)
var22 <- c(0,.1,.7,1.8,4)

f$fold <- cv$tables$predictions$fold
write.csv(f,"population-fixture.csv",row.names=FALSE)
r22 <- c(dsma_marginal(eta,var22),dsma_marginal(eta,var22,"log"),
  dsma_marginal(eta,var22,"identity"),frac$estimate,frac$se,
  cv$tables$scores$RMSE,cv$tables$scores$MAE,cv$tables$scores$bias)
write.csv(data.frame(metric=paste0("population",seq_along(r22)),R=r22),"population-native.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(c("normal","heavy_tail","heterogeneous","interaction"),
  function(s) {
    tab <- dsma_misspecification(n=200,reps=500,seed=220,scenario=s)
    names(tab)[c(5,8)] <- c("expanded","expanded_wins")
    tab
  })),"stress22.csv",row.names=FALSE)
