\name{dsma_sparse}
\alias{dsma_sparse}
\alias{dsma_selection}
\alias{dsma_boundary_test}
\alias{dsma_power}
\title{Sparse crossed models, selection and study planning}
\description{Fit two grouping factors, assess informative missingness or plan Gaussian crossed experiments.}
\usage{
dsma_sparse(data, outcome, participant, stimulus, predictors = character(),
  slopes = list(), dispersion = NULL, family = "gaussian", df = 5)
dsma_selection(y, grid = seq(-2, 2, .25), stratum = rep(1, length(y)),
  threshold = 0)
dsma_boundary_test(y, person, item, component = c("person", "item"), value = 0)
dsma_power(people, items, effect, variance = c(1, 1, 1), B = 2000L,
  alpha = .05, target = .8, seed = 1L)
}
\arguments{
\item{data}{Complete data frame for model columns.}
\item{outcome, participant, stimulus, predictors}{Response, grouping and fixed predictor column names.}
\item{slopes}{List named by grouping column containing random slope predictor names.}
\item{dispersion}{Optional dispersion predictor column names.}
\item{family}{One of gaussian, student, gamma, poisson, nbinom2 or binomial.}
\item{df}{Fixed Student degrees of freedom above two.}
\item{y}{Numeric outcomes. Only selection permits missing values.}
\item{grid, stratum, threshold}{Ordered log tilt values, strata with observed responses and decision cutoff.}
\item{person, item, component, value}{Identity vectors, component tested and null variance (zero only).}
\item{people, items}{Candidate independent level counts per axis.}
\item{effect, variance}{Population mean relative to zero and three variances in person, item and residual order.}
\item{B, alpha, target, seed}{Simulation count, test size, desired power and integer seed.}
}
\details{The sparse fit uses glmmTMB with sparse conditional design and Gaussian REML or maximum likelihood otherwise. Dispersion uses the backend family convention. Inspect variance estimates and warnings separately from optimizer convergence.

Selection weights observed values within each stratum proportionally to exp(grid times outcome) to describe missing outcomes. The tilt is assumed and cannot identify effects outside observed support.

The upper-tail F test compares the nuisance-only and both-factor additive projections. Under a zero target variance, independent homogeneous Gaussian errors and fixed connected crossing, the nuisance factor cancels. No random slopes are allowed.

Power simulates independent Gaussian grand means and scaled chi-square mean squares for complete balanced designs. The two-sided test uses the approximate degrees of freedom of \code{dsma_small}. Nonpositive variance or degrees of freedom below two count as no rejection. Check null rejection rates and Monte Carlo uncertainty.}
\value{A list of model and diagnostics, a sensitivity curve with crossings, an F test data frame, or power rows with the smallest qualifying design by cell count.}
\examples{
dsma_selection(c(1,2,4,NA), threshold=2)
dsma_power(c(10,30), c(8,20), .5, B=100)
d <- expand.grid(p=1:8,i=1:6)
set.seed(5)
d$y <- rnorm(48)+rnorm(8)[d$p]+rnorm(6)[d$i]
with(d,dsma_boundary_test(y,p,i))
dsma_sparse(d,"y","p","i")
}
