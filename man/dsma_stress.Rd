\name{dsma_stress}
\alias{dsma_stress}
\alias{dsma_cross_interval}
\title{Check calibration of mean intervals for complete crossed designs}
\description{Estimate three intervals on a complete matrix or repeat a balanced random intercept experiment under different sampling laws.}
\usage{
dsma_cross_interval(x, level = .95)
dsma_stress(persons = 20L, items = 12L, sd = c(1,1,1), effect = .5,
  law = c("normal","heavy_tail","skewed","heterogeneous"),
  B = 1000L, level = .95, seed = 1L, keep = FALSE)
}
\arguments{
\item{x}{Finite numeric matrix with at least two people and two items and one value per cell.}
\item{level}{Nominal two-sided confidence level strictly between zero and one.}
\item{persons, items}{Numbers of people and items, integers of at least two.}
\item{sd}{Three nonnegative standard deviations for person, item and independent residual. At least one must be positive.}
\item{effect}{Mean shift for power, in outcome units.}
\item{law}{Independent normal, standardized t with five degrees of freedom, centered exponential, or normal with unequal residual scales by person.}
\item{B, seed}{At least two simulations and a nonnegative integer seed.}
\item{keep}{Include each simulated mean and three variance estimates.}
}
\details{The iid reference uses the sample variance divided by the cell count. The additive variance is the sum of the sample variances of the person and item means divided by their respective counts. The crossed method subtracts the residual mean square divided by the cell count from this sum. The first two methods use normal quantiles. The additive method uses a t reference with the smaller count minus one degrees of freedom. This last rule is a heuristic. Nonpositive variances have no endpoints. Sampling laws apply to all independent terms except in the heterogeneous scenario, where only residual standard deviations vary linearly from 0.25 to 1.75 before root mean square normalization.

Rejection rates, coverage and mean width condition on valid variance estimates. Power uses the same simulated values shifted by effect. Monte Carlo standard errors use the binomial plug-in formula. Bias and empirical standard deviation use all null means. Do not treat repeated observations as independent or extrapolate these results to incomplete designs.}
\value{A table of means, variances, validity indicators and endpoints, or a list containing a simulation summary and optional draws.}
\examples{
dsma_cross_interval(matrix(1:24,6,4))
dsma_stress(8,6,law="skewed",B=30,seed=240)$summary
}
\seealso{\code{\link{dsma_crosscal}}, \code{\link{dsma_unbalanced}}}
