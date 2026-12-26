\name{dsma_simultaneous}
\alias{dsma_simultaneous}
\alias{dsma_tipping}
\alias{dsma_history}
\alias{dsma_chains}
\title{Simultaneous means, sensitivity, event histories and chain diagnostics}
\description{Calculate clustered intervals, find threshold crossings, summarize first events and assess simulation precision.}
\usage{
dsma_simultaneous(x, cluster = NULL, B = 4999L, level = .95, seed = 1L)
dsma_tipping(grid, estimate, threshold = 0)
dsma_history(time, cause, entry = rep(0, length(time)), tau = max(time))
dsma_chains(draws, rhat_limit = 1.01, ess_min = 400)
}
\arguments{
\item{x}{Complete numeric matrix with one outcome per column.}
\item{cluster}{Independent group labels. By default each row is independent.}
\item{B}{Number of Gaussian multiplier draws, at least two.}
\item{level}{Nominal simultaneous coverage between zero and one.}
\item{seed}{Nonnegative integer random seed.}
\item{grid, estimate}{Increasing sensitivity parameter values and aligned estimates.}
\item{threshold}{Scalar decision boundary.}
\item{time, cause}{Positive exit times and integer event codes, zero for censoring.}
\item{entry}{Nonnegative entry times strictly before exit, starting at zero.}
\item{tau}{Positive integration horizon within follow-up.}
\item{draws}{Finite numeric array with at least eight post-warmup iterations, two chains and one parameter, in that order.}
\item{rhat_limit, ess_min}{Strict upper limit for rank-normalized split R-hat and minimum bulk and tail effective sizes.}
}
\details{
Row-weighted means use centered cluster sums with a finite cluster count correction. The maximum absolute standardized multiplier statistic gives approximate familywise intervals and adjusted two-sided tests against zero. Use many independent groups. Shared items across clusters violate this assumption.

Tipping points assume straight lines between grid nodes. No extrapolation is performed. Event histories use risk sets open at entry and closed at exit, Aalen-Johansen incidence and Nelson-Aalen cause-specific cumulative hazards. Assume independent censoring and truncation and one row per subject. Restricted mean event-free time integrates the step curve from zero. Chain diagnostics use \pkg{posterior} and cannot establish model adequacy.
}
\value{Simultaneous inference returns rows with means, standard errors, intervals and adjusted p-values plus critical value and controls. Tipping returns a data frame of start and end points. History returns time-indexed rows, horizon and restricted mean. Chain diagnostics return a data frame with one row per parameter including Monte Carlo standard error and review status.}
\examples{
dsma_simultaneous(as.matrix(attitude[, 1:3]), B = 199)$rows
dsma_tipping(1:4, c(-1, 0, 0, 1))
dsma_history(1:4, c(1, 0, 2, 1))
set.seed(10)
dsma_chains(array(rnorm(2000), c(500, 4, 1)))
}
