diagnostic_plot <- function(x,type,col) {
  t <- x$tables
  d <- t$cases
  a <- t$univariate
  m <- t$multivariate
  scatter <- function(u,v,h,l) graphics::plot(u,v,xlab=h,ylab=l,col=col,pch=16,cex=.75)
  index <- function(v,label) scatter(seq_along(v),v,"Row",label)
  switch(type,
    residuals={scatter(d$fitted,d$residual,"Fitted","Pearson residual");graphics::abline(h=0)},
    residual_qq={stats::qqnorm(d$residual,col=col,main="");stats::qqline(d$residual)},
    scale_location=scatter(d$fitted,sqrt(abs(scale(d$residual))),"Fitted","Root absolute scaled residual"),
    residual_hist=graphics::hist(d$residual,col=col,main="",xlab="Pearson residual"),
    observed={scatter(d$fitted,d$observed,"Fitted","Observed");graphics::abline(0,1)},
    leverage=scatter(d$hat,d$studentized,"Leverage","Studentized residual"),
    cook=index(d$cook,"Cook distance"),
    dfbetas=index(d$max_dfbeta,"Largest absolute DFBETAS"),
    studentized=index(d$studentized,"Studentized residual"),
    partial=scatter(t$design[[1]],t$partial[[1]],names(t$partial)[1],"Partial residual"),
    correlations=graphics::barplot(t$associations$estimate,col=col,ylim=c(-1,1),
      names.arg=paste(t$associations$first,t$associations$second,sep="/")),
    pairs=graphics::pairs(x$inputs$data[x$inputs$variables],col=col,pch=16),
    outlier_values=graphics::plot(a$row,a$modified_z,ylim=range(c(-3.5,3.5,a$modified_z),na.rm=TRUE),col=col,xlab="Source row",ylab="Modified z"),
    outlier_box=graphics::boxplot(value~variable,data=a,col=col),
    distance=scatter(m$distance,m$robust,"Classical squared distance","Robust squared distance"),
    local=index(m$lof,"Local outlier factor"),
    isolation=index(m$isolation,"Isolation score"),
    projection=index(m$projection,"Maximum projection score"),
    rates=graphics::barplot(t$missing$rate,names.arg=t$missing$variable,col=col,ylim=c(0,1)),
    patterns=graphics::image(base::t(is.na(x$inputs$data[x$inputs$variables])*1),
      col=c("#eeeeee",col),axes=FALSE,xlab="Variable",ylab="Row",zlim=c(0,1)),
    groups=graphics::barplot(t$by_group[[4]],names.arg=paste(t$by_group$axis,t$by_group$level),
      col=col,ylim=c(0,1),ylab="Response missing fraction"),
    imputations=index(t$draws$mean,"Completed mean"),
    missing_correlation=graphics::image(as.matrix(t$association[,-ncol(t$association),drop=FALSE]),
      col=grDevices::hcl.colors(51,"Blue-Red 3"),zlim=c(-1,1),xlab="Variable",ylab="Variable"),
    overlap=graphics::boxplot(probability~observed,data=t$overlap,col=col,
      xlab="Response observed",ylab="Fitted observation probability"),
    weights=index(t$weights$weight,"Inverse response probability"),
    shift=graphics::plot(t$shift,type="b",col=col))
  if(type!="pairs") graphics::title(main=gsub("_"," ",type))
  invisible(x)
}
