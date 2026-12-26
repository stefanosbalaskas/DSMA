dsma_calibrate <- function(n=80L,B=5000L,effect=0.4,seed=1L) {
  restore <- design_seed(seed,B)
  on.exit(restore())
  if(length(n)!=1||!is.numeric(n)||!is.finite(n)||n<8||n!=floor(n)||
     length(effect)!=1||!is.numeric(effect)||!is.finite(effect)||effect==0||B<2)
    stop("Choose n >= 8, B >= 2 and a finite nonzero effect")
  x <- seq(-1,1,length.out=n)
  ss <- sum(x^2)
  h <- 1/n+x^2/ss
  crit <- stats::qt(.975,n-2)
  ans <- list()
  for(law in c("normal","heterogeneous","heavy_tails")) {
    z <- replicate(B,{
      e <- switch(law,normal=stats::rnorm(n),
        heterogeneous=stats::rnorm(n,sd=.2+1.6*abs(x)),
        heavy_tails=stats::rt(n,4)/sqrt(2))
      b <- sum(x*e)/ss
      r <- e-mean(e)-b*x
      c(b,sqrt(sum(r^2)/(n-2)/ss),sqrt(sum((x*r/(1-h))^2))/ss)
    })
    for(j in 2:3) {
      radius <- crit*z[j,]
      reject <- abs(z[1,])>radius
      power <- abs(z[1,]+effect)>radius
      ans[[length(ans)+1]] <- data.frame(law=law,method=c("OLS","HC3")[j-1],
        n=n,B=B,effect=effect,bias=mean(z[1,]),bias_mcse=stats::sd(z[1,])/sqrt(B),
        type1=mean(reject),power=mean(power),coverage=mean(!reject),
        type1_mcse=stats::sd(reject)/sqrt(B),power_mcse=stats::sd(power)/sqrt(B))
    }
  }
  do.call(rbind,ans)
}
