\name{dsma_validation}
\alias{dsma_validation}
\alias{dsma_model_compare}
\alias{dsma_multilevel}
\title{Compare predictions and inspect crossed mixed models}
\description{Evaluate Gaussian linear models on shared held-out observations or visualize a separate sparse mixed model.}
\usage{
dsma_validation(data, outcome, predictors, folds = 5L, participant = NULL,
  stimulus = NULL, level = .95, seed = 1L)
dsma_model_compare(data, outcome, models, folds = 5L, participant = NULL,
  stimulus = NULL, level = .95, seed = 1L)
dsma_multilevel(data, outcome, participant, stimulus, predictors = character(),
  slopes = list(), dispersion = NULL, family = "gaussian", df = 5, level = .95)
}
\arguments{
\item{data}{Data frame with complete analysis rows.}
\item{outcome, predictors}{Response and additive predictor names.}
\item{models}{Named list of predictor vectors.}
\item{folds, seed}{Folds per held-out axis and integer random seed.}
\item{participant, stimulus}{Identity column names. Both are required for mixed models.}
\item{level}{Pointwise interval confidence level.}
\item{slopes, dispersion, family, df}{Random slopes by group, dispersion predictors, response family and Student degrees of freedom as in \code{dsma_sparse}.}
}
\details{Without grouping, rows are partitioned. With two identities, test blocks are intersections and training excludes either held-out identity. Training sets must have full rank. The comparison uses full-data AIC and BIC, out-of-fold errors, Gaussian prediction interval coverage and calibration by regressing observed on predicted values. Binned means illustrate calibration. Grouped splitting does not adjust interval formulas for residual dependence. Evaluate selection with fresh data or nested validation.

The mixed workflow reports conditional fixed terms with Wald limits and conditional random modes. Inspect optimizer status before interpreting intervals.}
\value{A dsma_flow object with scores, predictions and split sizes or fixed intervals, random modes and diagnostics.}
\examples{
m <- dsma_model_compare(mtcars,"mpg",list(base="wt",full=c("wt","hp")))
dsma_panel(m)
dsma_validation(mtcars,"mpg","wt")$tables$scores
}
