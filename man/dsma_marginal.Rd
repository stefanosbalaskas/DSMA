\name{dsma_marginal}
\alias{dsma_marginal}
\alias{dsma_fractional}
\title{Predict across new groups and estimate fractional means}
\description{Average inverse links over Gaussian heterogeneity or estimate a fractional logit model with clustered uncertainty.}
\usage{
dsma_marginal(eta, variance, link = c("logit","log","identity"))
dsma_fractional(data, outcome, predictors, participant = NULL,
  stimulus = NULL, level = .95)
}
\arguments{
\item{eta}{Numeric vector of fixed linear predictors.}
\item{variance}{Nonnegative random contribution variance, scalar or one value per predictor row.}
\item{link}{Inverse link to average.}
\item{data, outcome, predictors}{Complete data frame, fractional response column name and fixed predictor names.}
\item{participant, stimulus}{At least one grouping variable name.}
\item{level}{Pointwise confidence level strictly between zero and one.}
}
\details{For random slopes use the row-specific quadratic form of the random design and covariance matrix. The identity mean equals eta. The log mean is exp(eta + variance/2). Logit uses adaptive normal integration. Results condition on fitted parameters. The fractional regression uses equally weighted quasibinomial scores, HC1 cluster covariance with cluster adjustment and a t reference using the smallest cluster count minus one. Two-way clustering subtracts the intersection. Inspect cluster counts and use caution with few clusters. Zero and one are allowed.}
\value{A vector of response means or a coefficient table on the logit scale with robust standard errors and pointwise limits.}
\examples{
dsma_marginal(c(-1,0,1),1)
d <- data.frame(p=plogis(mtcars$mpg/10),x=mtcars$wt,id=rep(1:16,2))
dsma_fractional(d,"p","x","id")
}
