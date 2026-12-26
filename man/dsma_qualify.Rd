\name{dsma_qualify}
\alias{dsma_qualify}
\alias{dsma_measure}
\alias{dsma_compatible}
\alias{plot.dsma_qualification}
\title{Qualify candidate models under a specified prediction design}
\description{Screen observed support, fit regression models and audit predictions on common held-out rows.}
\usage{
dsma_measure(y, type = "auto")
dsma_compatible(estimand, scale, population, conditioning)
dsma_qualify(data, outcome, predictors = character(), person = NULL,
             item = NULL, type = "auto", holdout = NULL, folds = 3L,
             B = 99L, seed = 1L)
\method{plot}{dsma_qualification}(x, ...)
}
\arguments{
\item{y}{Finite numeric vector with variation and at least eight observations.}
\item{type}{auto, continuous, positive, count, binary, fraction or nonnegative. Override inferred support using measurement knowledge.}
\item{estimand,scale,population,conditioning}{Equal-length character vectors, one entry per specification.}
\item{data}{Data frame with complete analysis columns and syntactic names.}
\item{outcome}{Numeric response column name.}
\item{predictors}{Fixed main effect names.}
\item{person,item}{Optional random intercept identifier column names.}
\item{holdout}{row for ungrouped data, person, item or crossed. Defaults to holding out all supplied grouping dimensions.}
\item{folds}{Number of folds per held-out dimension.}
\item{B}{Positive simulation count.}
\item{seed}{Nonnegative random seed.}
\item{x}{Qualification result.}
\item{...}{Additional graphical arguments.}
}
\details{Integer support suggests counts even for rounded durations. Binary precedes count and fraction precedes positive. Models include Gaussian, Poisson, negative binomial, binomial, Gamma and inverse Gaussian. Fractional logit uses quasi likelihood without simulations and requires ungrouped data. Two-part responses require a separate analysis. Mixed fits use lme4. Predictions set unseen random effects to zero and retain available fitted effects. With nonlinear links these are not integrated marginal means. RMSE weights rows equally. Randomized simulation ranks condition on estimated random effects and parameters. The tail fraction counts ranks outside the central 95 percent. These descriptive checks are not calibrated tests. Rank, boundary and mixed Hessian screens cannot establish global identification. Label equality is necessary but cannot verify scientific equivalence.}
\value{Measurement returns a candidate table. Compatibility returns a logical scalar. Qualification returns a list with table, plan, compatible, models, residuals, predictions, splits and simulation controls. Plot draws quantile panels and returns NULL invisibly.}
\examples{
dsma_measure(mtcars$mpg)
q <- dsma_qualify(mtcars, "mpg", "wt", type = "continuous", B = 19)
q$table
plot(q)
}
