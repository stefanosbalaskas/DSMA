\name{dsma_optimal_interval}
\alias{dsma_design_check}
\alias{dsma_principal_angles}
\alias{dsma_optimal_matrix}
\alias{dsma_optimality_check}
\alias{dsma_optimal_interval}
\alias{dsma_interval_compare}
\alias{dsma_plot_geometry}
\title{Minimum residual risk intervals for regular crossed assignments}
\description{Construct the Proposition 3 quadratic interval for a population mean with independent Gaussian person, stimulus and residual effects.}
\usage{
dsma_design_check(mask)
dsma_principal_angles(mask)
dsma_optimal_matrix(mask, level = 0.95)
dsma_optimality_check(fit, tolerance = 1e-5)
dsma_optimal_interval(data, outcome = NULL, participant = NULL,
                      stimulus = NULL, level = 0.95)
dsma_interval_compare(data, outcome = NULL, participant = NULL,
                      stimulus = NULL, level = 0.95)
dsma_plot_geometry(mask)
}
\arguments{
\item{mask}{Logical assignment matrix. TRUE marks a planned observed pair.}
\item{data}{Numeric person by stimulus matrix with NA for unassigned pairs, or a data frame with one finite score per assigned pair.}
\item{outcome, participant, stimulus}{Column names for long data.}
\item{level}{Confidence level from 0.5 to 0.999.}
\item{fit}{Output of \code{dsma_optimal_matrix}.}
\item{tolerance}{Positive tolerance for the relative trace gap.}
}
\details{
Require a fixed, connected square design with equal degree at least two on both sides.
Assume a common mean, mutually independent Gaussian random intercepts and independent
Gaussian errors, each source having constant variance. Selection based on outcomes
is outside this model. Eligibility checks the assignment only.

The half-width is the square root of the quadratic form in Q, using scores
ordered by the returned edges. The matrix already includes critical-value scaling.
For principal cosines c the solver minimizes the weighted sum of nonnegative
allocations with prices 2/(1+c), divided by the observation count, subject
to the Gaussian angular tail constraint. It uses a tangent lower bound and
stops on a failed numerical certificate. This minimizes expected squared
half-width under unit residual noise among uniformly valid deterministic
quadratic radii around the grand average. Realized widths may be larger than
other methods. Dense storage grows quadratically with observed pairs.
Comparison inherits the 1000-pair limit of \code{\link{dsma_mask_interval}}.
}
\value{
Design checks return a list of flags and counts. Angles return a data frame
of cosines, radians and prices, invisibly for the bar plot. Matrix construction
returns Q, mask, row-major edges, level, weights, cosines and a certificate.
Verification returns a data frame of tail, trace, lower bound, relative gap,
matrix error and pass flag. Interval functions return a data frame with
method, observation count, estimate, endpoints and level.
}
\examples{
mask <- outer(1:4, 1:4, function(i,j) (j-i) \%\% 4 < 2)
dsma_design_check(mask)
fit <- dsma_optimal_matrix(mask)
dsma_optimality_check(fit)
y <- matrix(1:16, 4)
y[!mask] <- NA
dsma_optimal_interval(y)
}
