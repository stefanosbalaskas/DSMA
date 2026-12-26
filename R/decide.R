dsma_surface <- function(counts,priors,d=-2:2,k=-2:2,B=2000L,seed=1L) {
  if(!is.list(priors)||!length(priors)||is.null(names(priors))||
     anyNA(names(priors))||any(!nzchar(names(priors)))||anyDuplicated(names(priors)))
    stop("Supply named prior vectors")
  do.call(rbind,lapply(names(priors),function(nm) {
    fit <- dsma_allocation(counts,priors[[nm]],d,k,B,seed)
    data.frame(prior=nm,fit$rows,reference=fit$reference_mean,row.names=NULL)
  }))
}

dsma_regret <- function(payoff,cost=NULL,budget=NULL) {
  if(!is.matrix(payoff)||!is.numeric(payoff)||!nrow(payoff)||ncol(payoff)<2||
     any(!is.finite(payoff))) stop("Supply finite state by action payoffs")
  m <- ncol(payoff)
  regret <- apply(payoff,1,max)-payoff
  A <- rbind(c(rep(1,m),0),cbind(regret,-1))
  dir <- c("=",rep("<=",nrow(payoff)))
  rhs <- c(1,rep(0,nrow(payoff)))
  if(!is.null(cost)||!is.null(budget)) {
    check_numeric(cost,m)
    check_numeric(budget,1)
    if(length(cost)!=m||length(budget)!=1||budget<min(cost)) stop("Infeasible budget")
    A <- rbind(A,c(cost,0))
    dir <- c(dir,"<=")
    rhs <- c(rhs,budget)
  }
  z <- lpSolve::lp("min",c(rep(0,m),1),A,dir,rhs)
  regret_solution(z,payoff,regret,cost,budget)
}

regret_solution <- function(z,payoff,regret,cost,budget) {
  m <- ncol(payoff)
  if(!isTRUE(z$status==0)||length(z$solution)!=m+1||any(!is.finite(z$solution))||
     length(z$objval)!=1||!is.finite(z$objval)) stop("Regret optimization failed")
  prob <- z$solution[seq_len(m)]
  risk <- as.vector(regret%*%prob)
  if(abs(sum(prob)-1)>1e-6||any(prob< -1e-7)||max(risk)>z$objval+1e-6||
    (!is.null(cost)&&sum(cost*prob)>budget+1e-6)) stop("Unstable policy")
  action <- colnames(payoff)
  if(is.null(action)) action <- seq_len(m)
  list(rows=data.frame(action=action,probability=prob),worst=max(risk),
       by_state=risk,expected_cost=if(!is.null(cost)) sum(cost*prob) else NULL)
}

dsma_stop <- function(observed,N,threshold,alpha=.05,targets=1L) {
  check_numeric(threshold,1)
  if(length(threshold)!=1||threshold<0||threshold>1) stop("Use a proportion")
  if(is.function(observed)) {
    check_numeric(N,1)
    if(length(N)!=1||N<1||N>1e6||N!=floor(N)) stop("Invalid population size")
    risk_alpha(alpha)
    check_numeric(targets,1)
    if(length(targets)!=1||targets<1||targets!=floor(targets)) stop("Invalid multiplicity")
    kept <- 0:N
    hits <- 0
    history <- list()
    for(t in seq_len(N)) {
      next_value <- observed(t)
      check_numeric(next_value,1)
      if(length(next_value)!=1||!next_value %in% 0:1) stop("Reveal one binary value")
      hits <- hits+next_value
      ll <- stats::dhyper(hits,kept,N-kept,t,log=TRUE)
      kept <- kept[ll>log(alpha)-log(targets)-log(t+1)]
      limits <- if(length(kept)) range(kept) else c(NA_real_,NA_real_)
      history[[t]] <- data.frame(t=t,successes=hits,lower=limits[1],upper=limits[2])
      if(!length(kept)||limits[1]/N>threshold||limits[2]/N<threshold) break
    }
    z <- do.call(rbind,history)
  } else z <- dsma_sequence(observed,N,alpha,targets)
  z$lower <- as.numeric(z$lower)
  z$upper <- as.numeric(z$upper)
  z$successes <- as.numeric(z$successes)
  rownames(z) <- NULL
  z$decision <- ifelse(is.na(z$lower),"empty",ifelse(z$lower/N>threshold,
    "above",ifelse(z$upper/N<threshold,"below","continue")))
  j <- which(z$decision!="continue")
  end <- if(length(j)) j[1] else nrow(z)
  if(end==N&&z$decision[end]=="continue") z$decision[end] <- "equal"
  list(rows=z[seq_len(end),,drop=FALSE],audited=end,
       decision=z$decision[end],threshold=threshold)
}

dsma_partial <- function(prob,possible,thresholds,risk=.1,delta=.05) {
  prob_check(prob)
  labels <- possible_labels(possible,prob)
  pick <- max.col(prob,ties.method="first")
  index <- cbind(seq_len(nrow(prob)),pick)
  confidence <- prob[index]
  certain <- !labels[index]
  adverse <- certain|rowSums(labels)>1
  fit <- dsma_selective(confidence,as.numeric(adverse),thresholds,risk,delta)
  fit$rows$minimum_errors <- vapply(fit$rows$threshold,function(t)
    sum(certain&confidence>=t),numeric(1))
  fit$prediction <- colnames(prob)[pick]
  fit
}
