\name{dsma_small}
\alias{dsma_small}
\alias{dsma_vc}
\alias{dsma_identify}
\title{Precision and identification in crossed designs}
\description{Estimate uncertainty for a balanced crossed mean and its variance components or diagnose the geometry of a membership fit.}
\usage{
dsma_small(y, level = .95)
dsma_vc(y, B = 999L, level = .95, seed = 1L)
dsma_identify(x, tolerance = 1e-6)
}
\arguments{
\item{y}{Complete numeric matrix with people in rows and items in columns. One measurement per cell and at least two levels per axis.}
\item{level}{Nominal confidence level between zero and one.}
\item{B}{Number of parametric replicates, at least two.}
\item{seed}{Nonnegative integer random seed.}
\item{x}{Result of \code{dsma_components} with a positive-diagonal Gram matrix.}
\item{tolerance}{Relative eigenvalue cutoff between zero and one.}
}
\details{
Assume independent Gaussian person, item and error terms with constant variances and a common intercept. The mean variance is the sum of person and item mean squares minus the residual mean square, divided by the cell count. Satterthwaite degrees of freedom divide the squared signed sum by the sum of squared mean squares divided by their respective degrees of freedom. This t approximation can be poor near cancellation. Nonpositive estimates have no interval.

Restricted likelihood pools strata subject to nonnegative variance components. Profile endpoints use a one-degree chi-square cutoff. Percentile intervals use independent scaled chi-square mean squares under the constrained fit. Both are nominal, especially at zero. Check boundary frequencies. Identification uses the spectrum after diagonal normalization. A weak direction concerns the design, independent of the observed effect size.
}
\value{A one-row data frame of mean, variance, degrees of freedom, interval and status for \code{dsma_small}. The other functions return lists with rows and status, plus bootstrap controls and mean squares or the relative spectrum and effective rank.}
\examples{
set.seed(12)
y <- matrix(rnorm(80), 10) + rnorm(10)
dsma_small(y)
dsma_vc(y, B = 49)$rows
dsma_identify(list(gram = diag(3)))
}
