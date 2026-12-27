library(DSMA)
checks <- list()
compare <- function(package,dataset,metric,estimate,reference,tolerance=1e-8) {
  stopifnot(length(estimate)==length(metric),length(reference)==length(metric))
  a <- dsma_agreement(setNames(as.numeric(estimate),metric),
    setNames(as.numeric(reference),metric),atol=tolerance,rtol=0)
  checks[[length(checks)+1]] <<- data.frame(package,version=as.character(packageVersion(package)),
    dataset,a)
}
for (nm in c("faithful","airquality","ChickWeight","CO2")) {
  x <- switch(nm,faithful=faithful$waiting,airquality=na.omit(airquality$Ozone),
    ChickWeight=ChickWeight$weight,CO2=CO2$uptake)
  x <- as.numeric(x)
  z <- dsma_shape(x)
  compare("e1071",nm,c("skewness","Pearson kurtosis"),c(z$skew,z$kurtosis),
    c(e1071::skewness(x,type=1),3+e1071::kurtosis(x,type=1)))
}
d <- lavaan::HolzingerSwineford1939
for(j in 1:3) {
  items <- paste0("x",(1:3)+3*(j-1))
  a <- dsma_reliability(d,items,B=99,seed=230)$tables
  ref <- psych::alpha(d[items],check.keys=FALSE,discrete=FALSE,warnings=FALSE)
  compare("psych",paste0("HolzingerSwineford1939 block ",j),
    c("raw alpha","standardized alpha",paste("item-rest",items),paste("deleted",items)),
    c(a$scale$alpha,a$scale$standardized,a$items$corrected,a$items$deleted),
    c(ref$total$raw_alpha,ref$total$std.alpha,ref$item.stats$r.drop,ref$alpha.drop$raw_alpha))
}
bcg <- metadat::dat.bcg
effects <- metafor::escalc(measure="RR",ai=tpos,bi=tneg,ci=cpos,di=cneg,data=bcg)
for(method in c("fixed","REML")) {
  res <- dsma_meta(as.numeric(effects$yi),sqrt(as.numeric(effects$vi)),method=method)$tables$summary
  ref <- metafor::rma.uni(yi,vi,data=effects,method=if(method=="fixed") "FE" else "REML",
    control=list(threshold=1e-10))
  compare("metafor",paste("BCG",method),c("pooled log RR","SE","tau squared","Q"),
    c(res$estimate,res$se,res$tau2,res$Q),c(ref$b,ref$se,ref$tau2,ref$QE),1e-6)
}
for(nm in c("Orthodont","sleepstudy")) {
  d <- if(nm=="Orthodont") data.frame(y=nlme::Orthodont$distance,x=nlme::Orthodont$age,id=nlme::Orthodont$Subject) else
    data.frame(y=lme4::sleepstudy$Reaction,x=lme4::sleepstudy$Days,id=lme4::sleepstudy$Subject)
  q <- dsma_qualify(d,"y","x",person="id",type="continuous",folds=3,B=19,seed=230)
  p <- rep(NA_real_,nrow(d))
  for(s in q$splits) {
    stopifnot(!any(d$id[s$test]%in%d$id[s$train]))
    fit <- nlme::lme(y~x,random=~1|id,data=d[s$train,],method="ML")
    p[s$test] <- predict(fit,d[s$test,],level=0)
  }
  compare("nlme",nm,c("max prediction discrepancy","RMSE"),
    c(max(abs(q$predictions$gaussian-p)),q$table$rmse),c(0,sqrt(mean((p-d$y)^2))),1e-5)
}
d <- as.data.frame(ChickWeight)
d$time2 <- d$Time^2
q <- dsma_model_compare(d,"weight",list(linear="Time",curve=c("Time","time2"),
  diet=c("Time","time2","Diet")),participant="Chick",folds=5,seed=230)$tables
wide <- as.data.frame(lapply(split(q$predictions,q$predictions$model),function(v) v$predicted))
wide <- wide[c("linear","curve","diet")]
fixture <- data.frame(id=as.integer(d$Chick),day=d$Time,diet=as.integer(d$Diet),y=d$weight,
  fold=q$predictions$fold[q$predictions$model=="linear"],wide,check.names=FALSE)
names(fixture)[3] <- "treatment"
write.csv(fixture,"empirical-fixture.csv",row.names=FALSE)
both <- list()
for(mode in c("row","group")) {
  a <- dsma_benchmark(d$weight,wide,"linear",d$Chick,mode)
  s <- a$tables$scores
  both[[mode]] <- data.frame(weighting=mode,s)
  if(mode=="row") for(j in seq_along(wide)) {
    compare("yardstick",paste("ChickWeight",names(wide)[j]),c("RMSE","MAE"),
      c(s$RMSE[j],s$MAE[j]),c(yardstick::rmse_vec(d$weight,wide[[j]]),
      yardstick::mae_vec(d$weight,wide[[j]])))
  }
}
write.csv(do.call(rbind,both),"empirical-native.csv",row.names=FALSE)
dsma_export(dsma_publication(a,"Growth predictions for unseen chicks"),"benchmark23")
allchecks <- do.call(rbind,checks)
print(aggregate(pass~package,allchecks,sum))
print(allchecks[!allchecks$pass,])
write.csv(allchecks,"r-benchmarks.csv",row.names=FALSE)
stopifnot(nrow(allchecks)==50,all(allchecks$pass))
cat("BENCHMARK",nrow(allchecks),"external checks passed across",length(unique(allchecks$package)),"packages\n")
print(sessionInfo())
