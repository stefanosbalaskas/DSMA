\name{dsma_decision}
\alias{dsma_decision}
\alias{dsma_candidates}
\alias{dsma_diagnostics}
\alias{dsma_dependence}
\alias{dsma_bounds}
\title{Audit a common linear coefficient across specifications}
\description{Combine marginal screening, residual diagnostics, identity-separated prediction, robust intervals and bounded outcome sensitivity.}
\usage{
dsma_decision(data, outcome, term, models, margin = 0, participant = NULL,
  stimulus = NULL, limits = NULL, level = .95, folds = 3L, B = 199L, seed = 1L)
dsma_candidates(x, cluster = NULL, B = 199L, seed = 1L)
dsma_diagnostics(data, outcome, models)
dsma_dependence(data, participant = NULL, stimulus = NULL)
dsma_bounds(data, outcome, term, models, limits)
}
\arguments{
\item{data}{Data frame with complete predictors and identifiers. Only the decision and bounds functions allow missing responses.}
\item{outcome, term}{Names of numeric response and focal numeric predictor.}
\item{models}{Named list of numeric predictor name vectors. Include the focal term in every specification. Use full rank designs in every training set.}
\item{margin}{Nonnegative practical threshold in coefficient units.}
\item{participant, stimulus}{Optional names of membership columns.}
\item{limits}{Two finite increasing support limits covering every observed response.}
\item{level}{Pointwise interval confidence level strictly between zero and one.}
\item{folds}{Number of folds per identity axis.}
\item{x, cluster}{Finite numeric outcomes and optional independent cluster IDs for marginal screening.}
\item{B, seed}{Positive number of resamples and nonnegative integer seed.}
}
\details{The target is a row-weighted linear projection slope. Confirm scientific comparability before pooling interpretations. Fits use observed responses. With no identity columns the method uses HC3 and residual degrees of freedom. Otherwise it uses HC1 cluster covariance with cluster adjustment, subtracting the intersection for two axes, and a t reference with the smallest group count minus one degrees of freedom. Nonpositive target variance stops the audit. Fewer than 30 units flags review as a heuristic, with priority over the missingness flag. Check both tables. Diagnostic tests and prediction limits assume independent errors. Crossed bootstrap shares are omitted. Effective units are the reciprocal sum of squared row shares.

For each full design the bounds use the focal row of its pseudoinverse. Missing outcomes take the lower or upper limit according to each weight's sign. The extrema are sharp for independent box constraints. These are sample coefficient bounds without sampling error. Bounds need not be jointly attainable across specifications.}
\value{Decision returns a dsma_flow with assessment, intervals, scores, folds and supporting tables. Candidates and diagnostics return named lists of tables. Dependence and bounds return data frames.}
\examples{
spec <- list(base="wt", adjusted=c("wt","hp"))
a <- dsma_decision(mtcars,"mpg","wt",spec,margin=1,B=19)
a$tables$assessment
plot(a,type="forest")
}
\seealso{\code{\link{dsma_model_compare}}, \code{\link{dsma_export}}}
