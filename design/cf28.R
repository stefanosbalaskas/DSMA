library(DSMA)
dir.create("cf28",showWarnings=FALSE)
setwd("cf28")
write28 <- function(x,nm) write.csv(x,paste0(nm,".csv"),row.names=FALSE)
x <- c(.25,.5,.75,1,1.5,2,4,8,11)
y <- c(.25,.3,.3,1,3,7,8)
write28(data.frame(x),"x")
write28(data.frame(y),"y")
write28(dsma_lmoments(x),"lmom")
write28(dsma_quantile_compare(x,y),"quantiles")
write28(dsma_distribution_distance(x,y),"distance")
write28(dsma_tail_audit(x),"tails")
write28(dsma_conditional_shape(x),"shape")
cases <- list(faithful=data.frame(y=faithful$eruptions),
   sleep=data.frame(y=lme4::sleepstudy$Reaction,day=lme4::sleepstudy$Days,
                    person=as.integer(lme4::sleepstudy$Subject)),
   pen=data.frame(y=lme4::Penicillin$diameter,person=as.integer(lme4::Penicillin$plate),
     item=as.integer(lme4::Penicillin$sample)),
   counts=data.frame(y=warpbreaks$breaks))
for(nm in names(cases)) {
  d <- cases[[nm]]
  a <- dsma_beyond_cf(d,"y",participant=if("person"%in%names(d)) "person",
     stimulus=if(nm=="pen") "item",effect=if(nm=="sleep") "day",
     from=if(nm=="sleep") 0,to=if(nm=="sleep") 5,
     type=if(nm=="counts") "count" else "continuous",B=499,seed=2801)
  cat("CF28",nm,a$register$decision,paste(a$tables$evidence$family[a$tables$evidence$retained],collapse=","),"\n")
  write28(d,nm)
  for(k in names(a$tables)) write28(a$tables[[k]],paste0(nm,"-",k))
  write28(as.data.frame(a$cloud$draws),paste0(nm,"-cloud"))
  sets <- a$results$evidence$splits
  fold <- do.call(rbind,lapply(seq_along(sets),function(k) {
    s <- sets[[k]]
    data.frame(fold=k,row=seq_len(nrow(d)),train=seq_len(nrow(d))%in%s$train,test=seq_len(nrow(d))%in%s$test)
  }))
  write28(fold,paste0(nm,"-split"))
  if(nm=="sleep") {
    print(a$tables$effects)
    dsma_distribution_report(a,"report",formats=c("html","pdf","json"))
    write28(do.call(cbind,lapply(a$results$effects$models,function(z) z$p)),"predictions")
    write28(do.call(cbind,lapply(a$results$effects$models,function(z) z$draws)),"effects")
  }
}
print(sessionInfo())
