library(DSMA)
set.seed(66)
for(n in c(4,9,29,100)) for(alpha in c(.05,.1,.25)) {
 z <- rnorm(n)
 a <- dsma_conformal(z,rep(0,n),1:3,alpha)
 ref <- quantile(c(abs(z),Inf),1-alpha,type=1,names=FALSE)
 stopifnot(a$cutoff==ref)
}
for(n in c(9,19,49)) {
 hits <- sapply(seq_len(n+1),function(i) {
   a <- dsma_conformal((1:(n+1))[-i],rep(0,n),0)
   dsma_evaluate(a,i)$coverage[1]
 })
 stopifnot(abs(mean(hits)-.9)<1e-12)
}
p <- cbind(A=c(.9,.6,.4,.2),B=c(.1,.4,.6,.8))
y <- c("A","A","B","A")
a <- dsma_conformal(y,p,p,.4)
stopifnot(all(rowSums(a$prediction)==1))
e <- dsma_evaluate(a,y)
stopifnot(e$coverage[1]==.75,e$selective_error[1]==.25)
z <- dsma_calibration(y,p,2)
stopifnot(abs(z$brier-2*mean((p[,1]-(y=="A"))^2))<1e-12,
 abs(z$logloss+mean(log(c(.9,.6,.6,.2))))<1e-12,
 abs(z$ece-.025)<1e-12)
amb <- p>0
b <- dsma_conformal(amb,p,p,.4)
stopifnot(b$lower_cutoff<=a$cutoff,b$cutoff>=a$cutoff,
 all(a$prediction<=b$prediction))
s <- dsma_shift(e,rep("test",4),1:4)
stopifnot(abs(s$lower-weighted.mean(c(1,1,1,0),1:4))<1e-12)
cl <- rep(1:10,1:10)
x <- rnorm(length(cl))
m <- dsma_conformal(x,x*0,c(0,0),.2,cl)
ref <- sort(sapply(split(abs(x),cl),max))[9]
stopifnot(m$cutoff==ref,dsma_evaluate(m,c(0,100),c(1,1))$simultaneous[1]==0)
f <- dsma_conformal(1:3,rep(0,3),0)
stopifnot(is.infinite(f$cutoff),dsma_evaluate(f,1)$acceptance==0)
d <- datasets::iris
i <- unlist(lapply(split(1:150,d$Species),sample),use.names=FALSE)
tr <- i[rep(1:50,3)<=25]
ca <- i[rep(1:50,3)>25 & rep(1:50,3)<=40]
te <- setdiff(i,c(tr,ca))
fit <- MASS::lda(Species~.,data=d[tr,])
pr <- predict(fit,d)$posterior
a <- dsma_conformal(d$Species[ca],pr[ca,],pr[te,])
e <- dsma_evaluate(a,d$Species[te])
stopifnot(e$n==30,all(is.finite(e$coverage)),e$mean_size<=3)
print(e[1:7])
