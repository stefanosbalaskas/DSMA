\name{dsma_uncertainty}
\alias{dsma_uncertainty}
\alias{dsma_crosscal}
\title{Refit standardized contrasts and assess crossed mean inference}
\description{Generate percentile intervals by simulating outcomes or resampling observational units. Evaluate a balanced crossed Gaussian design separately.}
\usage{
dsma_uncertainty(x, variable, from, to, method = c("parametric", "cases"),
                 B = 499L, level = .95, seed = 1L)
dsma_crosscal(persons = 30L, items = 20L, sd = c(1, 1, 1), effect = .5,
              B = 2000L, seed = 1L)
}
\arguments{
\item{x}{A hierarchy fitted with DSMA 1.1 or later.}
\item{variable,from,to}{Predictor and two settings passed to dsma_standardize.}
\item{method}{Parametric response simulation at fixed design or case bootstrap.}
\item{B,seed}{At least two replicates and a nonnegative random seed.}
\item{level}{Nominal percentile interval probability.}
\item{persons,items}{Number of rows and columns of a complete crossed design.}
\item{sd}{Participant, item and independent residual standard deviations.}
\item{effect}{Mean shift under the alternative.}
}
\details{Cases resample independent rows or whole groups with fresh labels. Both model fitting and standardization use the resampled population. For two crossed groups only parametric simulation is supported. A failed or flagged fit suppresses interval endpoints. The calibration experiment generates independent Gaussian random intercepts and residuals. The crossed mean variance estimate adds the sample variance of row means divided by row count to the corresponding column term and subtracts the two-way residual mean square divided by cell count. Normal critical values are used. Rejection, coverage and power are conditional on positive variance estimates. This experiment does not validate bootstrap intervals for nonlinear models.}
\value{Uncertainty returns the difference, percentile endpoints, settings and a draw register. Calibration returns a method table with invalid counts, bias, variance bias, rejection, coverage, power and Monte Carlo error.}
\examples{
dsma_crosscal(B = 100)
}
