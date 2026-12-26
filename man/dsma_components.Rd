\name{dsma_components}
\alias{dsma_components}
\alias{dsma_nested}
\title{Separate sources of shared variation and validate model selection}
\description{Estimate covariance components for paired items or refit prediction rules inside grouped training sets.}
\usage{
dsma_components(gain, person, left, right, target = c("row", "person"),
                shock = 0)
dsma_nested(data, outcome, person, item, learners,
            mode = c("person", "item", "crossed"), outer = 3L,
            inner = 3L, seed = 1L)
}
\arguments{
\item{gain}{Finite numeric paired score differences with a common expected value.}
\item{person,item}{Vectors of participant and stimulus identifiers.}
\item{left,right}{Two distinct item identifiers per observation in one shared namespace.}
\item{target}{Equal row weights or equal total weight per person.}
\item{shock}{Nonnegative standard deviations of a hypothetical independent common additive effect.}
\item{data,outcome}{Complete analysis data frame and numeric response column name.}
\item{learners}{Named list of functions taking training rows and test predictors and returning one numeric prediction per test row.}
\item{mode}{Hold out participants, items, or both.}
\item{outer,inner}{Fold counts per held-out dimension, at least two.}
\item{seed}{Nonnegative random seed.}
}
\details{The five covariance kernels are person coincidence, shared item count, signed item overlap, half the shared count within person and the identity. Centered quadratic forms give moment equations. Nonnegative least squares divides each equation by the square root of the corresponding Gram diagonal. Rank deficiency stops estimation. Negative unconstrained estimates remain visible. Inspect conditioning and boundary fits. Centering removes any common shock so its magnitude must be supplied externally.
Nested validation chooses the smallest inner row-weighted RMSE, breaking ties in list order. It refits the selected learner on the entire outer training set. Fit preprocessing inside the learner. Avoid identifiers and response proxies in the predictor set. Crossed splitting handles a single item per row, not pairs. Errors abort the comparison.}
\value{Components returns rows, centered Gram matrix and moments, rank, condition number, mean, raw and constrained mean variance, boundary indicator and shock sensitivity. Nested validation returns the selection register, predictions, overall RMSE and global row indices for all splits.}
\examples{
d <- expand.grid(p = 1:6, i = 1:6)
d$y <- d$p + d$i
f <- function(train, test) rep(mean(train$y), nrow(test))
dsma_nested(d, "y", d$p, d$i, list(mean = f), outer = 2, inner = 2)$rmse
}
