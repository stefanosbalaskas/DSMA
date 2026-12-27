library(DSMA)
dir.create("audit27")
setwd("audit27")
cars <- data.frame(y=mtcars$mpg,x=mtcars$wt,z=mtcars$hp,group=mtcars$cyl)
po <- data.frame(y=warpbreaks$breaks,x=as.numeric(warpbreaks$wool=="B"),
  z=as.numeric(warpbreaks$tension=="M"),w=as.numeric(warpbreaks$tension=="H"),group=seq_len(nrow(warpbreaks)))
for(nm in c("cars","counts")) {
  d <- if(nm=="cars") cars else po
  f <- if(nm=="cars") lm(y~x+z,d) else glm(y~x+z+w,poisson(),d)
  a <- dsma_check(f,"x")
  g <- dsma_influence_audit(f,"x",d$group)
  stopifnot(a$influence$failed==0,g$failed==0)
  write.csv(d,paste0(nm,".csv"),row.names=FALSE)
  write.csv(a$residual$rows,paste0(nm,"-res.csv"),row.names=FALSE)
  write.csv(a$influence$rows,paste0(nm,"-rows.csv"),row.names=FALSE)
  write.csv(g$rows,paste0(nm,"-groups.csv"),row.names=FALSE)
  cat("REFIT27",nm,a$influence$original,range(a$influence$rows$estimate),range(g$rows$estimate),"\n")
}
sleep <- lme4::sleepstudy
refit <- function(i) lme4::lmer(Reaction~Days+(1|Subject),sleep[i,])
a <- dsma_check(refit(1:nrow(sleep)),"Days",sleep$Subject,refit)
stopifnot(a$influence$failed==0)
write.csv(a$influence$rows,"people.csv",row.names=FALSE)
write.csv(sleep,"sleep.csv",row.names=FALSE)
cat("REFIT27 people",a$influence$original,range(a$influence$rows$estimate),"\n")
print(sessionInfo())
