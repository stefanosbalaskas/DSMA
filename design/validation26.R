library(DSMA)
library(lme4)
dir.create("study26",showWarnings=FALSE)
setwd("study26")
set.seed(2601)
B <- 1000L
draw <- function(n,law) switch(law,normal=rnorm(n),heavy=rt(n,5)*sqrt(.6),skew=rexp(n)-1)
pattern26 <- function(n,m,kind) {
  grid <- matrix(TRUE,n,m)
  trap <- matrix(c(1,0,1,1,0,1,1,0,1,1,0,0,1,0,0,0),4,byrow=TRUE)
  i <- row(grid)
  j <- col(grid)
  switch(kind,balanced=grid,uneven=(i+2*j)%%5!=0,
    sparse=((i-1)%/%4)%%ceiling(m/4)==(j-1)%/%4 &
      matrix(trap[cbind((as.vector(i)-1)%%4+1,(as.vector(j)-1)%%4+1)]>0,n,m),
    severe=i<=2 | j==1 | (i+j*3)%%17==0)
}
gr <- expand.grid(n=c(8,12,24,48,96),m=c(4,6,12,24),
  pattern=c("balanced","uneven","sparse","severe"),stringsAsFactors=FALSE)
rows <- edges <- list()
k <- 0L
for(g in seq_len(nrow(gr))) {
  n <- gr$n[g]
  m <- gr$m[g]
  mask <- pattern26(n,m,gr$pattern[g])
  pick <- lapply(c("greedy","maximum"),function(method) dsma_matching(mask,method))
  edges[[g]] <- data.frame(id=g,n,m,pattern=gr$pattern[g],i=row(mask)[mask],j=col(mask)[mask],
    greedy=nrow(pick[[1]]),maximum=nrow(pick[[2]]))
  if(gr$pattern[g]=="sparse" && n==m)
    stopifnot(nrow(pick[[2]])==n,nrow(pick[[1]])==3*n/4)
  stopifnot(nrow(pick[[2]])>=nrow(pick[[1]]),nrow(pick[[1]])>1)
  for(s in c(0,.1,.5,1)) for(law in c("normal","heavy","skew"))
    for(slope in c(FALSE,TRUE)) {
      # Marginal mean at x=1. The slope contributes separately to this mean.
      u <- s*matrix(draw(n*B,law),n)
      if(slope) u <- u+.4*matrix(draw(n*B,law),n)
      w <- s*matrix(draw(m*B,law),m)
      pool <- unique(rbind(pick[[1]],pick[[2]]))
      e <- matrix(draw(nrow(pool)*B,law),nrow(pool))
      key <- function(z) z$person+n*z$item
      for(select in c(FALSE,TRUE)) {
        # Assign high latent responses to people with the most observations.
        a <- u
        if(select && length(unique(rowSums(mask)))>1)
          a[order(rowSums(mask)),] <- apply(u,2,sort.int)
        for(h in 1:2) {
          z <- pick[[h]]
          l <- nrow(z)
          y <- a[z$person,]+w[z$item,]+e[match(key(z),key(pool)),]
          est <- colMeans(y)
          half <- qt(.975,l-1)*sqrt(colSums(sweep(y,2,est)^2)/(l*(l-1)))
          good <- half>0
          cover <- mean(abs(est[good])<=half[good])
          power <- mean(abs(est[good]+.5)>half[good])
          k <- k+1L
          rows[[k]] <- data.frame(id=g,n,m,pattern=gr$pattern[g],s,law,slope,select,
            method=c("greedy","maximum")[h],used=l,B,invalid=sum(!good),bias=mean(est),
            rmse=sqrt(mean(est^2)),coverage=cover,type1=1-cover,power,
            mcse=sqrt(cover*(1-cover)/sum(good)),power_se=sqrt(power*(1-power)/sum(good)),
            width=mean(2*half[good]))
        }
      }
    }
}
grid <- do.call(rbind,rows)
stopifnot(nrow(grid)==7680L)
write.csv(grid,"grid.csv",row.names=FALSE)
write.csv(do.call(rbind,edges),"edges.csv",row.names=FALSE)
cat("GRID26",nrow(grid)/2,"paired scenarios",sum(grid$B)/2,"assignments including paired selection policies\n")
print(aggregate(cbind(used,coverage,power,bias)~method+pattern+select,grid,mean))
set.seed(2602)
fits <- list()
ctrl <- lmerControl(check.conv.singular="ignore")
for(k in 1:120) {
  pattern <- gr$pattern[1+20*((k-1)%%4)]
  slope <- ((k-1)%/%4)%%2==1
  law <- c("normal","heavy","skew")[1+((k-1)%/%8)%%3]
  s <- c(.5,0,.1,1,.5)[1+(k-1)%/%24]
  n <- 24
  m <- 12
  mask <- pattern26(n,m,pattern)
  if(pattern=="sparse") mask <- mask | (row(mask)+col(mask))%%m==0
  d <- data.frame(person=factor(row(mask)[mask]),item=factor(col(mask)[mask]))
  d$x <- sample(rep(c(-.5,.5),length.out=nrow(d)))
  d$y <- s*draw(n,law)[as.integer(d$person)]+s*draw(m,law)[as.integer(d$item)]+
    slope*.4*draw(n,law)[as.integer(d$person)]*d$x+draw(nrow(d),law)
  form <- if(slope) y~x+(1+x|person)+(1|item) else y~x+(1|person)+(1|item)
  fits[[k]] <- tryCatch({
    f <- lmer(form,d,control=ctrl)
    a <- dsma_fixed_tests(f,"x")
    ref <- lmerTest::as_lmerModLmerTest(f)
    for(j in 2:3) {
      check <- lmerTest::contest1D(ref,c(0,1),ddf=a$method[j])
      stopifnot(abs(a$df[j]-check[["df"]])<1e-5*max(1,a$df[j]),
                abs(a$se[j]-check[["Std. Error"]])<1e-6)
    }
    data.frame(k,pattern,slope,law,s,singular=isSingular(f),
      convergence=dsma_failure_audit(f)$nonconverged,a,error="")
  },error=function(e) data.frame(k,pattern,slope,law,s,singular=NA,convergence=NA,
    method=NA,estimate=NA,se=NA,df=NA,statistic=NA,p=NA,low=NA,high=NA,error=conditionMessage(e)))
}
out <- do.call(rbind,fits)
write.csv(out,"fits.csv",row.names=FALSE)
print(table(out$error))
cat("FITSTATUS26",sum(out$singular[out$method=="Wald"],na.rm=TRUE),
    sum(out$convergence[out$method=="Wald"],na.rm=TRUE),"\n")
cat("FITS26",sum(out$method=="Wald",na.rm=TRUE),"of 120\n")
stopifnot(sum(out$method=="Wald",na.rm=TRUE)>=108,!any(grepl("not TRUE",out$error)))
# The two empirical fixtures have different covariance structures.
emp <- list(sleep=lmer(Reaction~Days+(1|Subject),sleepstudy),
            pen=lmer(diameter~1+(1|plate)+(1|sample),Penicillin))
for(nm in names(emp)) {
  fit <- emp[[nm]]
  term <- if(nm=="sleep") "Days" else "(Intercept)"
  data <- if(nm=="sleep") data.frame(y=sleepstudy$Reaction,x=sleepstudy$Days,
    i=as.integer(sleepstudy$Subject),j=0) else data.frame(y=Penicillin$diameter,
    x=0,i=as.integer(Penicillin$plate),j=as.integer(Penicillin$sample))
  write.csv(data,paste0(nm,".csv"),row.names=FALSE)
  r <- dsma_fixed_tests(fit,term)
  print(r)
  write.csv(r,paste0(nm,"-tests.csv"),row.names=FALSE)
}
print(sessionInfo())
