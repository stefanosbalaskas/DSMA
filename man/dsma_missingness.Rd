\name{dsma_missingness}
\alias{dsma_missingness}
\title{Investigate missing records and sensitivity of a response mean}
\description{Describe missingness by variable, pattern and identity. Compare alternative assumptions about the first variable.}
\usage{
dsma_missingness(data, variables = names(data), group = NULL,
  participant = NULL, stimulus = NULL, predictors = NULL, bounds = NULL,
  delta = -2:2, threshold = NULL, completed = NULL, mcar = FALSE,
  imputations = 0L, seed = 1L)
}
\arguments{
\item{data}{Data frame.}
\item{variables}{Columns in assumed observation order, response first.}
\item{group, participant, stimulus}{Optional complete grouping column names. Group also defines strata for shifts.}
\item{predictors}{Complete covariate names for a logistic model of response observation.}
\item{bounds}{Two known limits of the numeric outcome. Supply to compute bounded scenarios and weighted means.}
\item{delta, threshold}{Within-stratum shifts and optional mean threshold.}
\item{completed}{List of at least two aligned completed numeric response vectors retaining every observed value.}
\item{imputations, seed}{Zero disables generation. At least two draws enable Gaussian posterior predictive imputation with complete predictors and an integer seed. Do not combine with supplied completions.}
\item{mcar}{Run Little's approximate chi-square test on numeric variables under a nonsingular multivariate Gaussian model. Requires sufficient complete cases.}
}
\details{One denotes missing in pattern codes. Intermittency depends on column order. Little's test fits the joint mean and covariance by expectation maximization, excluding fully blank rows. Numerical failure stops the test. Non-rejection does not establish missing completely at random. Response weighting assumes positivity and correct modeling. Shifts are clipped at outcome bounds. For a continuous unbounded response, the imputation model draws residual variance from a scaled inverse chi-square, slopes conditionally from a normal distribution and independent predictive errors. Bounds apply to sensitivity scenarios only. Inspect draw ranges. Generated or supplied imputations use Rubin pooling with independent-row mean variances. Identity summaries do not adjust inference for clustering.}
\value{A dsma_flow audit with tables, named plots and replay inputs.}
\examples{
a <- dsma_missingness(airquality,c("Ozone","Temp"),group="Month",
  predictors="Temp",bounds=c(0,200),threshold=45)
a$tables$means
plot(a,type="shift")
}
