diagnostic_plot <- function(x,type,col) {
  t <- x$tables
  d <- t$cases
  a <- t$univariate
  m <- t$multivariate
  scatter <- function(u,v,h,l) graphics::plot(u,v,xlab=h,ylab=l,col=col,pch=16,cex=.75)
  index <- function(v,label) scatter(seq_along(v),v,"Row",label)
  intervals <- function() {
    z <- t$intervals
    j <- rev(seq_len(nrow(z)))
    graphics::plot(z$estimate,j,xlim=range(c(0,z$low,z$high),finite=TRUE),ylim=c(.5,nrow(z)+.5),
      yaxt="n",xlab="Estimate",ylab="",type="n")
    graphics::axis(2,j,labels=z$label,las=1,cex.axis=.6)
    graphics::abline(v=0,lty=3)
    if(!is.null(t[["test"]])) graphics::abline(v=c(-1,1)*t$test$margin,lty=2,col="#B35722")
    if(!is.null(t$decision)) graphics::abline(v=c(-1,1)*t$decision$margin,lty=2,col="#B35722")
    graphics::segments(z$low,j,z$high,j,col=col,lwd=2)
    graphics::points(z$estimate,j,pch=19,col=col)
  }
  switch(type,
    benchmark_gain={
      z <- t$scores
      j <- seq_len(nrow(z))
      graphics::plot(z$gain,j,xlim=range(0,z$lowest,z$highest,z$gain),yaxt="n",
        xlab="RMSE gain relative to baseline",ylab="",type="n")
      graphics::axis(2,j,labels=z$model,las=1,cex.axis=.75)
      graphics::abline(v=0,lty=2)
      graphics::segments(z$lowest,j,z$highest,j,col=col,lwd=2)
      graphics::points(z$gain,j,pch=19,col="#A9481A")
    },
    benchmark_deletion={
      z <- t$influence
      v <- matrix(z$gain_without,nrow=t$design$units)
      colors <- grDevices::hcl.colors(ncol(v),"Dark 3")
      graphics::matplot(seq_len(nrow(v)),v,type="b",lty=1,pch=16,cex=.5,col=colors,
        xlab="Omitted unit",ylab="RMSE gain")
      graphics::legend("topright",t$scores$model,col=colors,lty=1,cex=.7,bty="n")
    },
    qualification={
      v <- t$qualification
      j <- rev(seq_len(nrow(v)))
      graphics::plot(rep(1,length(j)),j,xlim=c(0,1),ylim=c(.5,length(j)+.5),
        type="n",axes=FALSE,xlab="",ylab="")
      graphics::text(0,j,v$model,adj=0,cex=.75)
      graphics::text(1,j,ifelse(v$eligible,"eligible",ifelse(v$status=="ok","incompatible",v$status)),
        adj=1,col=ifelse(v$eligible,col,"#AD491A"),cex=.8)
    },
    heldout_errors={
      v <- t$predictions
      scatter(v$predicted,v$error,"Held-out prediction","Observed minus predicted")
      graphics::abline(h=0,lty=2)
    },
    rank_check={
      r <- split(t$ranks$rank,t$ranks$model)
      colors <- grDevices::hcl.colors(length(r),"Dark 3")
      graphics::plot(0:1,0:1,type="n",xlab="Uniform quantile",ylab="Simulation rank")
      graphics::abline(0,1,lty=2)
      for(i in seq_along(r)) graphics::lines(stats::ppoints(length(r[[i]])),sort(r[[i]]),col=colors[i],lwd=2)
      graphics::legend("topleft",names(r),col=colors,lty=1,bty="n",cex=.6)
    },
    influence_map={
      u <- t$cases
      graphics::plot(u$hat,u$cook,pch=19,col=ifelse(u$flag,"#B35722",col),
        xlab="Leverage",ylab="Cook distance")
    },
    candidate_distance={
      u <- t$candidates[t$candidates$eligible,]
      graphics::barplot(u$distance,names.arg=u$family,col=col,ylab="Scaled quantile distance")
    },
    membership_load=graphics::barplot(t$dependence$largest_share,names.arg=t$dependence$axis,
      col=col,ylab="Largest share of rows",ylim=c(0,1)),
    funnel={
      z <- t$intervals[-nrow(t$intervals),]
      mu <- t$summary$estimate
      graphics::plot(z$estimate,z$se,ylim=c(max(z$se)*1.1,0),pch=19,col=col,
        xlab="Study estimate",ylab="Standard error")
      graphics::abline(v=mu,lty=2)
    },
    posterior_probability=graphics::barplot(t$intervals$above,names.arg=t$intervals$prior_sd,
      col=col,ylim=c(0,1),xlab="Prior SD",ylab="Probability above margin"),
    specification_curve={
      z <- t$intervals[order(t$intervals$estimate),]
      j <- seq_len(nrow(z))
      graphics::plot(j,z$estimate,ylim=range(z$low,z$high,0),col=col,pch=19,
        xlab="Ordered specification",ylab="Coefficient")
      graphics::segments(j,z$low,j,z$high,col=col)
      graphics::abline(h=c(-1,1)*t$decision$margin,lty=2)
    },
    loadings=graphics::barplot(t$loadings$standardized,names.arg=t$loadings$item,
      col=col,ylim=c(-1,1),las=2,ylab="Standardized loading"),
    reliability=graphics::barplot(t$scale$omega,names.arg=t$scale$factor,col=col,ylim=c(0,1),ylab="Omega"),
    validity=graphics::barplot(t$pairs$HTMT,names.arg=t$pairs$label,col=col,ylab="HTMT"),
    forest=intervals(),
    coefficients=intervals(),
    standardized=graphics::barplot(t$intervals$standardized,names.arg=t$intervals$label,
      ylab=t$intervals$measure[1],col=col),
    group_means=graphics::barplot(t$groups$mean,names.arg=t$groups$label,col=col,ylab="Mean"),
    decisions=graphics::barplot(table(t$intervals$decision),col=col,ylab="Specifications"),
    item_rest=graphics::barplot(t$items$corrected,names.arg=t$items$item,ylim=c(-1,1),col=col),
    alpha_deleted={graphics::barplot(t$items$deleted,names.arg=t$items$item,col=col,
      ylim=range(c(0,t$items$deleted,t$scale$alpha),finite=TRUE));graphics::abline(h=t$scale$alpha,lty=2)},
    power_cost={scatter(t$designs$cost,t$designs$power,"Cost","Power")
      graphics::segments(t$designs$cost,t$designs$lower,t$designs$cost,t$designs$power,col=col)
      graphics::abline(h=x$inputs$target,lty=2)},
    null_size={scatter(t$designs$cells,t$designs$null_rate,"Cells","Null rejection rate")
      graphics::abline(h=x$inputs$alpha,lty=2)},
    model_rmse=graphics::barplot(t$scores$RMSE,names.arg=t$scores$model,col=col,ylab="RMSE"),
    model_mae=graphics::barplot(t$scores$MAE,names.arg=t$scores$model,col=col,ylab="MAE"),
    calibration={
      v <- t$predictions
      nm <- unique(v$model)
      colors <- grDevices::hcl.colors(length(nm),"Dark 3")
      graphics::plot(v$predicted,v$observed,col=colors[match(v$model,nm)],pch=16,cex=.55,
        xlab="Out-of-fold prediction",ylab="Observed")
      graphics::abline(0,1,lty=3)
      for(j in seq_along(nm)) {
        z <- v[v$model==nm[j],]
        bins <- cut(rank(z$predicted,ties.method="first"),min(nrow(z),8))
        graphics::lines(base::tapply(z$predicted,bins,mean),base::tapply(z$observed,bins,mean),
          col=colors[j],lwd=2,type="b")
      }
      graphics::legend("topleft",nm,col=colors,lty=1,bty="n",cex=.65)
    },
    prediction_intervals={
      v <- t$predictions
      v <- v[order(v$model,v$predicted),]
      j <- seq_len(nrow(v))
      graphics::plot(j,v$observed,type="n",ylim=range(v$observed,v$low,v$high),
        xlab="Sorted within model",ylab="Response")
      graphics::segments(j,v$low,j,v$high,col=grDevices::adjustcolor(col,.35))
      graphics::points(j,v$predicted,pch=16,col=col,cex=.55)
      graphics::points(j,v$observed,pch=1,cex=.6,col=ifelse(v$observed<v$low|v$observed>v$high,"#BE4814","black"))
      graphics::abline(v=cumsum(as.numeric(table(v$model)))+.5,lty=3)
    },
    prediction_error={scatter(t$predictions$predicted,t$predictions$error,"Predicted","Error")
      graphics::abline(h=0,lty=3)},
    random_effects={
      z <- t$random
      group <- interaction(z$group,z$term,drop=TRUE)
      graphics::stripchart(z$estimate~group,vertical=TRUE,method="stack",pch=16,
        col=col,cex=.6,cex.axis=.6,ylab="Conditional mode")
      graphics::abline(h=0,lty=3)
    },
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
