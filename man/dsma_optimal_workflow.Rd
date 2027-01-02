\name{dsma_optimal_workflow}
\alias{dsma_optimal_workflow}
\alias{plot.dsma_optimal_workflow}
\alias{dsma_risk_frontier}
\alias{dsma_selection_risk}
\alias{dsma_capped_interval}
\alias{dsma_equal_allocation}
\alias{dsma_cv1_compare}
\title{Plan quadratic mean intervals under a matching risk constraint}
\description{Compare expected squared half-widths for a fixed connected regular
square assignment with independent Gaussian row, column and residual effects.}
\usage{
dsma_capped_interval(data, beta = 1.01, outcome = NULL,
                     participant = NULL, stimulus = NULL, level = 0.95)
dsma_equal_allocation(data, outcome = NULL, participant = NULL,
                      stimulus = NULL, level = 0.95)
dsma_risk_frontier(mask, beta = c(1, 1.01, 1.02, Inf), level = 0.95)
dsma_selection_risk(level = 0.95)
dsma_cv1_compare(data, outcome = NULL, participant = NULL,
                 stimulus = NULL, level = 0.95)
dsma_optimal_workflow(data, outcome = NULL, participant = NULL,
                      stimulus = NULL, level = 0.95, beta = 1.01, grid = 10)
\method{plot}{dsma_optimal_workflow}(x, which = 1:6, ...)
}
\arguments{
\item{data}{Numeric matrix with NA only for unassigned pairs, or a data
frame with one complete record per assigned pair.}
\item{outcome, participant, stimulus}{Names of the measurement and two ID columns.}
\item{mask}{Logical assignment matrix, equal degree of at least two on each side.}
\item{beta}{Prespecified maximum ratio of expected squared half-width to
a fixed perfect matching, at least one. Inf removes the cap. A vector is
accepted by the frontier function.}
\item{level}{Confidence level from 0.5 to 0.999. Selection risk accepts a vector.}
\item{grid}{Number of subdivisions of each side of the triangle, 2 to 50.}
\item{x}{Workflow result.}
\item{which}{Panel indices for assignment, angles, coverage, intervals,
frontier and selection respectively.}
\item{...}{Additional graphical arguments where supported.}
}
\details{
Fix the rule before inspecting measurements. The ratio compares expectations,
not realized lengths. At beta one, the factor traces force equal allocation.
Otherwise we add a common price to the principal directions until the constraint
is satisfied. The numerical lower bound subtracts that price times the allowed
sum from the supporting bound. Near a binding cap, Newton iterations refine the active equations. At one the bound is analytic. Quadrature and
floating point tolerances are not a proof. The routine stops on an unresolved
gap or infeasibility. Dense storage is quadratic in the number of assigned pairs.
The CV1 comparison uses the sum of two one-way terms without intersection
subtraction, followed by Gaussian recalibration and a factor-preserving alternative.
Selection probabilities apply only to the two endpoint rules on a complete
two-by-two square with pure Gaussian residual noise.
}
\value{
Capped and equal allocation return interval, risk, weights, cosine, Q and
row-major edges. Frontier rows report beta, factor and residual ratios,
unit residual trace, proportional reduction against the additive projection,
factor tail, lower bound and relative gap. CV1 returns intervals and risks.
Selection returns nominal, fixed and selected noncoverage with excess over nominal.
The workflow includes the mask, angles, both fits, CV1, intervals, frontier,
triangle of variance shares of the mean and selection curve. Plot returns x invisibly.
}
\seealso{\code{\link{dsma_optimal_interval}}}
\examples{
y <- matrix(1:9, 3)
w <- dsma_optimal_workflow(y, grid = 3)
w$frontier
plot(w, which = 4)
dsma_selection_risk()
}
