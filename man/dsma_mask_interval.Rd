\name{dsma_mask_interval}
\alias{dsma_mask_interval}
\alias{dsma_mask_stress}
\title{Compare population mean intervals on a fixed crossed design}
\usage{
dsma_mask_interval(x, level = .95)

dsma_mask_stress(mask, sd = c(1, 1, 1), effect = .5,
  law = c("normal", "heavy_tail", "skewed"),
  B = 1000L, level = .95, seed = 1L, keep = FALSE)
}
\arguments{
\item{x}{Numeric person by item matrix with NA for unobserved cells.}
\item{mask}{Logical matrix with TRUE for observed pairs.}
\item{level}{Confidence level between zero and one.}
\item{sd}{Person, item and error standard deviations.}
\item{effect}{Mean shift for two-sided power.}
\item{law}{Independent normal, standardized t with five degrees of freedom or centered unit exponential effects.}
\item{B}{Number of replications, at least two. At most twenty million observed scores across draws.}
\item{seed}{Simulation seed.}
\item{keep}{Retain replicate means and estimated variances.}
}
\description{Compare normal moment intervals, a nonnegative component sensitivity analysis and a matched subset t interval.}
\details{
Assume a common mean, mutually independent exchangeable person and item intercepts and independent identically distributed errors. The observation pattern must be fixed independently of these effects. Outcome-dependent selection is outside the model.
The dense calculation accepts at most 1000 observed cells, two or more active levels per factor, positive residual degrees of freedom and a greedy matching of at least two pairs.
Residual variance is the additive residual sum of squares divided by residual degrees of freedom. Within-item and within-person pooled variances minus this estimate give person and item components. The variance of the observed mean weights each component by the sum of squared relative frequencies of its levels and adds residual variance divided by sample size.
The projected rule replaces negative intercept components with zero before weighting. Both full-data rules use normal critical values and may be miscalibrated. A nonpositive final variance returns missing endpoints.
The matching processes observed cells by increasing sum of marginal counts, breaking ties by row and column number, retaining pairs sharing neither identity with earlier selections. It need not maximize size. Its usual t interval is exact for nondegenerate independent normal matched scores under the model. Reordering levels can change the subset.
}
\value{For interval estimation a list with intervals, raw components and matched matrix indices. For simulation a summary with conditional coverage, rejection, power, Monte Carlo standard errors, width and failure counts, and optionally draws. Rates exclude invalid intervals.}
\examples{
x <- matrix(c(1, NA, 3, 5, 6, 8, 2, 1, 4), 3)
dsma_mask_interval(x)
dsma_mask_stress(!is.na(x), B = 100)$summary
}
\seealso{\code{\link{dsma_cross_interval}}}
