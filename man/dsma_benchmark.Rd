\name{dsma_benchmark}
\alias{dsma_benchmark}
\alias{dsma_agreement}
\title{Compare held-out predictions and check numerical agreement}
\description{Score aligned predictions, assess sensitivity to each scoring unit and compare named results against an external reference.}
\usage{
dsma_benchmark(observed, predictions, baseline, group = NULL,
  weighting = c("row","group"))
dsma_agreement(estimate, reference, atol = 1e-8, rtol = 1e-6)
}
\arguments{
\item{observed}{Finite numeric outcomes, at least three.}
\item{predictions}{Data frame of at least two uniquely named numeric columns of held-out predictions aligned to the observed rows.}
\item{baseline}{Name of the reference prediction column.}
\item{group}{Optional group identifiers, with at least two distinct values.}
\item{weighting}{Equal mass per row or per group, shared equally within group.}
\item{estimate, reference}{Finite numeric vectors with identical sets of unique nonempty names.}
\item{atol, rtol}{Nonnegative absolute and relative tolerance scalars.}
}
\details{All models must predict the same target on the same held-out observations. Verify row alignment and split integrity before use. The group score takes the square root after averaging within-group mean squared losses. Bias is observed minus predicted. Positive gain means lower RMSE than the baseline. Each deletion removes a row or, if group is supplied, all rows of one group. Unit indices follow first appearance. Remaining weights are renormalized without refitting. Stability requires strictly positive gain after every deletion. The extrema are descriptive. Grouping by one axis cannot address crossed sampling uncertainty.

Agreement matches names and passes when absolute error is at most atol plus rtol times the absolute reference. Prespecify tolerances on the relevant scale.}
\value{Benchmark returns a dsma_flow with scores, influence and design tables. Agreement returns a data frame of matched values, absolute discrepancies, tolerances and logical pass indicators.}
\examples{
v <- dsma_model_compare(mtcars,"mpg",list(base="wt",full=c("wt","hp")))
p <- v$tables$predictions
wide <- as.data.frame(lapply(split(p,p$model),function(x) x$predicted))
b <- dsma_benchmark(mtcars$mpg,wide,"base")
b$tables$scores
plot(b)
dsma_agreement(c(a=1,b=2),c(b=2,a=1))
}
