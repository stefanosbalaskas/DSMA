# The multiplier on sum(x) adds the same amount to every spectral price.
.front_plan <- function(mask, level) {
  fit <- dsma_optimal_matrix(mask, level)
  b <- .opt_basis(mask)
  list(b = b, s = b$cosine, p = 2/(1+b$cosine), n = sum(mask),
       t2 = stats::qt((1-level)/2, nrow(mask)-1)^2, level = level,
       alpha = 1-level, free = fit$weights, d = sum(mask[1, ]))
}

.front_allocate <- function(z, beta) {
  stopifnot(is.numeric(beta), length(beta) == 1, beta >= 1)
  x <- z$free
  bound <- beta * z$t2
  eta <- 0
  if (beta == 1 || diff(range(z$p)) < 1e-12) {
    x <- rep(z$t2/length(x), length(x))
    lower <- sum(x*z$p)
  } else {
    if (sum(x) > bound) {
      # Search on a compact scale u = 1/(1+eta), retaining the feasible side.
      lo <- 0
      hi <- 1
      for (i in seq_len(24)) {
        u <- (lo + hi)/2
        trial <- .opt_weights(2/(1 + u*(z$p-1))-1, z$alpha)
        # Remove the unconstrained solver safety offset before testing the cap.
        trial <- trial * stats::uniroot(function(v) .opt_tail(trial*v)-z$alpha,
                                     c(.99,1.01),tol=1e-14)$root
        if (sum(trial) <= bound) {
          lo <- u
          x <- trial
        } else {
          hi <- u
        }
      }
      stopifnot("Cap indistinguishable from unit cap at solver precision" = lo > 0)
      eta <- (1-lo)/lo
      # Polish the active KKT equations. Large multipliers near the unit
      # cap amplify tiny errors in the angular gradient. The midpoint rule
      # here only builds the Hessian. Final checks use adaptive integration.
      active <- which(x > 0)
      k <- length(active)
      a <- x[active]
      price <- z$p[active]
      for (iteration in 1:6) {
        g <- -vapply(seq_len(k), function(j) .opt_tail(a,j), numeric(1))
        lambda <- mean((price+eta)/g)
        t <- sin(pi*((1:256)-.5)/512)^2
        V <- 1/outer(t,a,"+")
        h <- exp(-.5*rowSums(log1p(outer(1/t,a))))/1024
        H <- crossprod(V,h*V)
        diag(H) <- 3*diag(H)
        J <- rbind(cbind(lambda*H,-g,1),c(-g,0,0),c(rep(1,k),0,0))
        rhs <- c(lambda*g-price-eta,z$alpha-min(1e-13,(beta-1)*z$alpha*.001)-.opt_tail(a),
                 bound*(1-1e-14)-sum(a))
        step <- solve(J,rhs,tol=0)
        a <- a + step[seq_len(k)]
        eta <- eta + step[k+2]
        stopifnot(all(a>0),eta>=0)
      }
      x[active] <- a
    }
    # Support of the tail set, with the cap dualized. Avoid 0 * Inf.
    g <- -vapply(seq_along(x), function(j) .opt_tail(x,j), numeric(1))
    lower <- min((z$p+eta)/g) * (.opt_tail(x)-z$alpha+sum(g*x)) -
      eta * min(bound, .Machine$double.xmax)
  }
  cost <- sum(z$p*x)
  gap <- 1-lower/cost
  tail <- .opt_tail(x)
  stopifnot(tail <= z$alpha + 1e-9, sum(x) <= bound + 1e-9, "Unresolved numerical duality gap" = abs(gap) <= 1e-5)
  list(x=x, risk=data.frame(beta=beta, factor_ratio=sum(x)/z$t2,
       residual_ratio=cost/(z$d*z$t2), trace=cost/z$n,
       reduction=1-cost/(2*z$t2), tail=tail, lower=lower/z$n, gap=gap))
}

dsma_risk_frontier <- function(mask, beta = c(1, 1.01, 1.02, Inf), level = 0.95) {
  stopifnot(is.numeric(beta), length(beta) > 0)
  z <- .front_plan(mask, level)
  do.call(rbind, lapply(beta, function(a) .front_allocate(z,a)$risk))
}

.front_interval <- function(m, z, Q, method) {
  y <- m[z$b$edges]
  mu <- mean(y)
  r <- y-mu
  h <- sqrt(max(0,drop(crossprod(r,Q %*% r))))
  data.frame(method=method, used=z$n, estimate=mu, low=mu-h, high=mu+h, level=z$level)
}

dsma_capped_interval <- function(data, beta = 1.01, outcome = NULL,
                                 participant = NULL, stimulus = NULL, level = 0.95) {
  m <- .opt_data(data,outcome,participant,stimulus)
  z <- .front_plan(!is.na(m),level)
  a <- .front_allocate(z,beta)
  Q <- .opt_q(z$b,a$x)
  list(interval=.front_interval(m,z,Q,"Capped"), risk=a$risk,
       weights=a$x, cosine=z$s, Q=Q, edges=z$b$edges)
}

dsma_equal_allocation <- function(data, outcome = NULL, participant = NULL,
                                  stimulus = NULL, level = 0.95) {
  ans <- dsma_capped_interval(data,1,outcome,participant,stimulus,level)
  ans$interval$method <- "Equal"
  ans
}

dsma_selection_risk <- function(level = 0.95) {
  stopifnot(is.numeric(level), length(level)>0, all(level>=0.5 & level<=0.999))
  h <- sqrt(2)*stats::qt((1+level)/2,1)
  fixed <- 2*atan(1/h)/pi
  selected <- 2*fixed-2*asin(1/(1+h*h))/pi
  data.frame(level=level, nominal=1-level, fixed=fixed, selected=selected,
             excess=selected-(1-level))
}

dsma_cv1_compare <- function(data, outcome = NULL, participant = NULL,
                             stimulus = NULL, level = 0.95) {
  m <- .opt_data(data,outcome,participant,stimulus)
  z <- .front_plan(!is.na(m),level)
  b <- z$b
  k <- length(z$s)
  P <- (tcrossprod(b$a)+tcrossprod(b$b))/(k*z$n)
  f <- (1+z$s^2)/k
  a <- stats::uniroot(function(v) .opt_tail(v*f)-z$alpha,
                      c(0,z$t2*1.01),tol=1e-12)$root
  matrices <- list("CV1 sum"=z$t2*P, "Recalibrated"=a*P,
                   "Same factor risks"=.opt_q(b,a*f),
                   "Residual optimum"=.opt_q(b,z$free))
  do.call(rbind,lapply(names(matrices),function(name) {
    Q <- matrices[[name]]
    H <- z$n*crossprod(b$a,Q %*% b$a)
    cbind(.front_interval(m,z,Q,name),trace=sum(diag(Q)),
          factor_ratio=sum(diag(H))/z$t2)
  }))
}

# The component covariance shares refer to the variance of the mean.
.front_triangle <- function(fit, grid) {
  stopifnot(is.numeric(grid), length(grid)==1, grid>=2, grid<=50, grid==floor(grid))
  v <- expand.grid(row=0:grid, column=0:grid)
  v <- v[v$row+v$column<=grid, ,drop=FALSE]/grid
  v$residual <- pmax(0,1-v$row-v$column)
  x <- fit$weights
  s <- fit$cosine
  v$coverage <- vapply(seq_len(nrow(v)),function(i) {
    # Positive cosines use one bisector. At zero the two projections separate.
    q <- v$residual[i]
    zero <- s < 1e-10
    eig <- c(x[!zero]*(1-q+q*2/(1+s[!zero])),
             x[zero]*(q+v$row[i]),x[zero]*(q+v$column[i]))
    1-.opt_tail(eig)
  },numeric(1))
  v
}

dsma_optimal_workflow <- function(data, outcome = NULL, participant = NULL,
                                  stimulus = NULL, level = 0.95, beta = 1.01,
                                  grid = 10) {
  m <- .opt_data(data,outcome,participant,stimulus)
  mask <- !is.na(m)
  capped <- dsma_capped_interval(m,beta,level=level)
  equal <- dsma_equal_allocation(m,level=level)
  cv <- dsma_cv1_compare(m,level=level)
  structure(list(mask=mask, angles=dsma_principal_angles(mask), capped=capped,
    equal=equal, cv1=cv, intervals=rbind(equal$interval,capped$interval,cv[,1:6]),
    frontier=dsma_risk_frontier(mask,sort(unique(c(1,beta,1.005,1.01,1.02,1.03,Inf))),level),
    triangle=.front_triangle(capped,grid),
    selection=dsma_selection_risk(seq(.8,.999,length.out=101))),
    class="dsma_optimal_workflow")
}

plot.dsma_optimal_workflow <- function(x, which = 1:6, ...) {
  stopifnot(length(which)>0, all(which %in% 1:6))
  teal <- "#00766F"
  ink <- "#12344B"
  gold <- "#B54A22"
  for (i in which) {
    if (i==1) {
      ij <- x$capped$edges
      m <- nrow(x$mask)
      graphics::plot(c(0,1),c(1,m),type="n",axes=FALSE,xlab="",ylab="",
                     xlim=c(-.18,1.18),main="Planned assignment",...)
      graphics::segments(0,ij[,1],1,ij[,2],col="#69AAA6",lwd=2)
      for (j in 0:1) {
        graphics::points(rep(j,m),seq_len(m),pch=19,col=ink)
        graphics::text(rep(j,m),seq_len(m),paste0(c("P","A")[j+1],seq_len(m)),
                       pos=2+2*j,cex=.8)
      }
    }
    if (i==2) dsma_plot_geometry(x$mask)
    if (i==3) {
      v <- x$triangle
      col <- grDevices::colorRampPalette(c("#D67831",teal,ink))(101)
      id <- 1+round(100*(v$coverage-min(v$coverage))/max(1e-12,diff(range(v$coverage))))
      graphics::plot(v$column+v$residual/2,v$residual*sqrt(3)/2,
          xlim=c(-.12,1.12),ylim=c(-.12,1.02),asp=1,axes=FALSE,xlab="",ylab="",
          pch=19,cex=1.6,col=col[id],main="Capped interval coverage",
          sub=sprintf("Orange %.3f  to  navy %.3f",min(v$coverage),max(v$coverage)),...)
      graphics::text(c(0,1,.5),c(-.07,-.07,.95),c("Row","Column","Residual"))
    }
    if (i==4) {
      a <- x$intervals
      y <- rev(seq_len(nrow(a)))
      graphics::plot(a$estimate,y,xlim=range(a$low,a$high),ylim=c(.7,max(y)+.55),
                     yaxt="n",ylab="",xlab="Population mean",main="Same data, fixed rules",
                     col=ink,pch=19,...)
      graphics::segments(a$low,y,a$high,y,lwd=2,col=teal)
      graphics::text(a$estimate,y,a$method,pos=3,cex=.78)
    }
    if (i==5) {
      a <- x$frontier
      graphics::plot(100*(a$factor_ratio-1),100*a$reduction,type="b",pch=19,col=teal,
         xlab="Factor cost over matching (%)",ylab="Residual reduction vs additive (%)",
         main="Precision frontier",...)
      graphics::points(100*(x$capped$risk$factor_ratio-1),100*x$capped$risk$reduction,
                       pch=19,col=gold,cex=1.5)
    }
    if (i==6) {
      a <- x$selection
      graphics::matplot(100*a$nominal,100*a[,c("nominal","fixed","selected")],
        type="l",lty=c(2,1,1),lwd=2,col=c(ink,teal,gold),xlab="Nominal error (%)",
        ylab="Noncoverage (%)",main="Choosing the shorter interval",...)
      graphics::legend("topleft",c("Nominal","Fixed","Selected"),lty=c(2,1,1),
                       col=c(ink,teal,gold),bty="n",cex=.8)
    }
  }
  invisible(x)
}
