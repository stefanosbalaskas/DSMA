dsma_theme <- function(theme="journal") {
  colors <- c(journal="#00665f",minimal="#334455",publication="#233b75",
    colorblind="#0072B2",grayscale="#444444",presentation="#912F58")
  stopifnot(length(theme)==1,theme%in%names(colors))
  unname(colors[theme])
}

dsma_panel <- function(x,plots=utils::head(x$plots,4),layout=c(2,2),theme="journal",
                       variable=names(x$values)[1]) {
  stopifnot(all(plots%in%x$plots),length(plots)>0,length(layout)==2,
    all(layout>=1),prod(layout)>=length(plots))
  old <- graphics::par(mfrow=layout,mar=c(4,4,3,1))
  on.exit(graphics::par(old))
  for(k in plots) plot.dsma_flow(x,k,variable=variable,theme=theme)
  invisible(x)
}

plot.dsma_flow <- function(x,type=x$plots[1],variable=names(x$values)[1],
                           theme="journal",family=names(x$fit$details)[1],...) {
  col <- dsma_theme(theme)
  stopifnot(length(type)==1,type%in%x$plots)
  if(isTRUE(x$diagnostic)) return(diagnostic_plot(x,type,col))
  if(type=="missing") return(graphics::barplot(x$tables$overview$missing,
    names.arg=x$tables$overview$variable,col=col,main="Missing records"))
  stopifnot(variable%in%names(x$values))
  y <- sort(x$values[[variable]])
  n <- length(y)
  p <- stats::ppoints(n)
  q <- stats::qnorm(p,mean(y),stats::sd(y))
  fit <- x$fit
  if(!is.null(fit)) {
    stopifnot(family%in%names(fit$details))
    f <- fit$details[[family]]
    q <- f$theoretical
    cdf <- function(v) do.call(getExportedValue("stats",paste0("p",family)),c(list(v),f$parameters))
  }
  draw <- function(a,b,xlab,ylab,kind="p") graphics::plot(a,b,type=kind,
    xlab=xlab,ylab=ylab,col=col,pch=16,cex=.65)
  density <- stats::density(y)
  violin <- function() {
    w <- density$y/max(density$y)
    draw(c(-1,1),range(density$x),"Relative width",variable,"n")
    graphics::polygon(c(-w,rev(w)),c(density$x,rev(density$x)),col=col)
  }
  switch(type,
    histogram={
      graphics::hist(y,freq=FALSE,col=col,main="",xlab=variable)
      if(!is.null(fit)&&fit$type=="continuous")
        graphics::lines(y,exp(fit_one(y,family)$logp(y)),lwd=2)
    },
    density=draw(density$x,density$y,variable,"Density","l"),
    boxplot=graphics::boxplot(y,col=col,ylab=variable),
    violin=violin(),
    raincloud={violin();graphics::points(.75+.2*p,y,pch=16,cex=.4)},
    ecdf=draw(y,seq_len(n)/n,variable,"Cumulative probability","s"),
    qq={draw(q,y,"Model quantile","Observed");graphics::abline(0,1)},
    detrended={draw(q,y-q,"Normal quantile","Difference");graphics::abline(h=0)},
    pp={draw(cdf(y),p,"Fitted CDF","Empirical midpoint");graphics::abline(0,1)},
    cullen_frey={z <- dsma_shape(y);draw(c(0,4,z$skew^2),c(3,9,z$kurtosis),
      "Squared skewness","Pearson kurtosis");graphics::points(z$skew^2,z$kurtosis,pch=4)},
    robust_shape={z <- dsma_robust(y);draw(z$medcouple,z$trimmed[6],"Medcouple","Trimmed L-kurtosis")},
    bootstrap={z <- dsma_shape(y);draw(c(x$cloud[,1],z$skew^2),c(x$cloud[,2],z$kurtosis),
      "Squared skewness","Kurtosis")},
    lmoment={z <- dsma_robust(y);draw(c(z$ordinary[5],z$trimmed[5]),
      c(z$ordinary[6],z$trimmed[6]),"L-skewness","L-kurtosis")},
    mean_excess={t <- unique(y)[-length(unique(y))];draw(t,vapply(t,function(u)
      mean(y[y>u]-u),numeric(1)),"Threshold","Mean excess","l")},
    survival=draw(y,1-seq_len(n)/n,variable,"Survival","s"),
    ranking=graphics::barplot(fit$table$AIC,names.arg=fit$table$family,col=col,ylab="AIC"),
    quantile=draw(p,y-q,"Probability","Observed minus fitted","l"),
    rootogram={h <- graphics::hist(y,plot=FALSE)
      cuts <- c(-Inf,h$breaks[-c(1,length(h$breaks))],Inf)
      graphics::barplot(sqrt(h$counts)-sqrt(n*diff(cdf(cuts))),names.arg=h$mids,col=col,
        ylab="Root frequency difference")},
    stability=draw(seq_len(nrow(x$cloud)),x$cloud[,3],"Resample","Mean"),
    sensitivity={k <- 0:floor(n/4);draw(k,vapply(k,function(i)
      mean(y[(i+1):(n-i)]),numeric(1)),"Removed per tail","Mean","l")})
  graphics::title(main=paste(type,variable,"n =",n))
  invisible(x)
}
