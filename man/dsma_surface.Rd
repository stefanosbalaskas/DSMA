\name{dsma_surface}
\alias{dsma_surface}
\alias{dsma_regret}
\alias{dsma_partial}
\alias{dsma_stop}
\title{Assess decisions under missing information}
\description{Explore Dirichlet sensitivity, minimize regret, stop an audit or certify a predictor with partially observed classes.}
\usage{
dsma_surface(counts, priors, d = -2:2, k = -2:2, B = 2000L, seed = 1L)
dsma_regret(payoff, cost = NULL, budget = NULL)
dsma_partial(prob, possible, thresholds, risk = .1, delta = .05)
dsma_stop(observed, N, threshold, alpha = .05, targets = 1L)
}
\arguments{
\item{counts,priors}{Five counts as in \code{\link{dsma_allocation}} and a named list of positive Dirichlet shape vectors.}
\item{d,k}{Log odds shifts for unknown causes and lost status.}
\item{B,seed}{Posterior sample size and random seed reused across priors.}
\item{payoff}{Finite matrix with states in rows and actions in columns. Larger is better.}
\item{cost,budget}{Optional action costs and upper limit on expected cost. Supply both together.}
\item{prob}{Numeric probability matrix with named classes.}
\item{possible}{Logical matrix of admissible labels with matching dimensions and class names, or exact labels.}
\item{thresholds,risk,delta}{Predeclared cutoffs, maximum selective error and simultaneous failure probability.}
\item{observed}{Binary observations in concealed uniform order without replacement or a callback returning the next binary observation at index t.}
\item{N,threshold}{Finite population size and decision threshold for its success proportion.}
\item{alpha,targets}{Noncoverage level and simultaneous target count.}
}
\details{The surface holds prior and missingness choices fixed in each cell. The linear program compares randomized policies against the best pure action in each state even if the mixture is budget constrained. Partial classification counts any ambiguous outcome as a possible error. It assumes the true label is included and calibration units are independent. Ties use the first probability column. The stopping rule uses strict separation of the running limits in \code{\link{dsma_sequence}}. Stop on empty intersection without a substantive decision.}
\value{Surface returns a data frame of posterior summaries. Regret returns probabilities, worst and state regrets and optional expected cost. Partial returns the selective register with error bounds and predictions. Stop returns the observed path through the first decision, number audited and decision.}
\examples{
dsma_surface(c(10,8,2,7,3), list(flat=rep(1,5)), d=0, k=0, B=100)
dsma_regret(cbind(control=c(0,0), treat=c(-2,3)))
dsma_stop(c(1,1,1,1), 10, .3)
}
