library(DSMA)
fs <- c("norm","lnorm","gamma")
# A reproducible nearest-locus rule in raw squared skewness and Pearson kurtosis.
u <- seq(0,2,length.out=1001)
loci <- list(norm=matrix(c(0,3),1),lnorm=cbind((u+3)^2*u,(u+1)^4+2*(u+1)^3+3*(u+1)^2-3),
             gamma=cbind((u+3)^2*u,3+1.5*(u+3)^2*u))
cf <- function(x) {
  z <- (x-mean(x))/sqrt(mean((x-mean(x))^2))
  a <- c(mean(z^3)^2,mean(z^4))
  which.min(vapply(loci,function(m) min((m[,1]-a[1])^2+(m[,2]-a[2])^2),numeric(1)))
}

examples <- list(faithful=list(x=faithful$eruptions),
  sleep=list(x=lme4::sleepstudy$Reaction,participant=lme4::sleepstudy$Subject),
  penicillin=list(x=lme4::Penicillin$diameter,participant=lme4::Penicillin$plate,stimulus=lme4::Penicillin$sample))
result <- lapply(names(examples),function(id) {
  input <- examples[[id]]
  x <- input$x
  e <- do.call(dsma_distribution_evidence,c(input,list(families=fs,seed=2801,B=499)))
  a <- dsma_distribution_decision(e)
  out <- data.frame(id,n=length(x),CF=fs[cf(x)],AIC=fs[which.max(a$table$logLik)],
    CV=fs[which.min(a$table$logloss)],DSMA=a$state,kept=paste(a$retained,collapse="/"))
  cat("RESULT29 data",unlist(out),"\n")
  cbind(out,a$table)
})
write.csv(do.call(rbind,result),"examples29.csv",row.names=FALSE)
d <- lme4::sleepstudy
timing <- lapply(c(39,199,499),function(B) {
  times <- vapply(0:5,function(k) {
    gc()
    system.time(a <- dsma_beyond_cf(d,"Reaction","Days","Subject",from=0,to=5,
      B=B,families=fs,seed=2801))[["elapsed"]]
  },numeric(1))[-1]
  cat("RESULT29 elapsed",B,median(times),range(times),"\n")
  data.frame(B,run=1:5,elapsed=times)
})
write.csv(do.call(rbind,timing),"timing29.csv",row.names=FALSE)
print(sessionInfo())
