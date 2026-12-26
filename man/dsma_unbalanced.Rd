\name{dsma_unbalanced}
\alias{dsma_unbalanced}
\alias{dsma_boundary}
\title{Incomplete crossed Gaussian designs and simultaneous variance limits}
\description{Estimate a population mean with two crossed random intercepts or obtain conservative joint confidence intervals for their variances and the error variance.}
\usage{
dsma_unbalanced(y, person, item)
dsma_boundary(y, person, item, level = .95)
}
\arguments{
\item{y}{Finite numeric response, one value per observed row.}
\item{person, item}{Aligned identity vectors. Both factors require at least two levels.}
\item{level}{Joint confidence level strictly between zero and one.}
}
\details{
Assume a common intercept and independent Gaussian person, item and residual effects with constant variances. Condition on a fixed, connected observation pattern with residual degrees of freedom. Repeated cells require independent errors conditional on both effects. Informative selection is outside this model.

The first function profiles out the intercept and residual variance, optimizes the restricted likelihood over two nonnegative variance ratios from two starts, and reports a plug-in standard error. Inspect convergence and boundary flags. The dense implementation requires quadratic memory and cubic time per likelihood evaluation.

The second function projects away each nuisance factor. In the remaining singular directions, projected coordinates have variance equal to error variance plus the squared singular value times the target variance. The sum of squared coordinates divided by their respective variances has a chi-square law. Invert this pivot at opposite endpoints of the residual interval, truncating at zero. Bonferroni allocation across three pivots gives at least the nominal joint coverage under the assumptions, including zero random-effect variances. Limits may be wide. A zero upper bound can indicate extreme lack of fit. These intervals do not apply to the mean.
}
\value{A list with component rows, residual degrees of freedom and status. The fit includes the generalized least squares estimate, standard error, selected optimizer convergence code, both start codes and boundary flag. The interval result includes the confidence level and indicators of zero inclusion.}
\examples{
d <- expand.grid(person = 1:6, item = 1:4)[-c(3, 10), ]
set.seed(51)
d$y <- rnorm(nrow(d)) + rnorm(6)[d$person] + rnorm(4)[d$item]
with(d, dsma_unbalanced(y, person, item))
with(d, dsma_boundary(y, person, item))
}
