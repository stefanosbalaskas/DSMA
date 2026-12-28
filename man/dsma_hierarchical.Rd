\name{dsma_hierarchical}
\alias{dsma_hierarchical}
\alias{dsma_standardize}
\title{Fit hierarchical models and standardize response contrasts}
\description{Estimate a model with optional crossed Gaussian effects and compare two predictor settings over the same observed covariates.}
\usage{
dsma_hierarchical(data, outcome, predictors = character(), person = NULL,
                  item = NULL, slopes = list(), family = "auto")
dsma_standardize(x, variable, from, to, weights = NULL, integrate = TRUE)
}
\arguments{
\item{data}{Complete data frame with syntactic variable names.}
\item{outcome}{Numeric response column name.}
\item{predictors}{Fixed main effect names.}
\item{person,item}{Optional grouping column names.}
\item{slopes}{List named by grouping columns, containing numeric predictor names for correlated random slopes.}
\item{family}{auto, gaussian, gamma, poisson, two_part, zip or zinb.}
\item{x}{Fitted DSMA hierarchy.}
\item{variable}{One fixed predictor name.}
\item{from,to}{Scalar numeric settings or observed factor or character levels.}
\item{weights}{Nonnegative row weights with positive sum.}
\item{integrate}{Average over fitted random effects for new groups. FALSE sets them to zero.}
}
\details{Automatic routing proposes a zero-inflated Poisson model for counts containing zeros, and a Gamma hurdle for nonnegative noninteger responses with zeros outside the fractional range. Inspect the measurement process before using either. Choose a Gaussian model explicitly for signed measurements observed only at positive values. Zero models use the same design for each component with independent random effects across components. The count alternative zinb uses quadratic overdispersion. Log means use the Gaussian exponential moment and zero probabilities use numerical integration. Each component starts from its fixed predictor. Group modes are excluded even when the input rows belong to known groups. Review optimizer status, Hessian and covariance boundaries. No selection adjustment or uncertainty intervals are implied.}
\value{A dsma_hierarchy list includes the glmmTMB model, diagnostic table, analysis data and covariance blocks. Standardization returns a one-row table with response means, difference and ratio where interpretable.}
\examples{
m <- dsma_hierarchical(mtcars, "mpg", "wt", family = "gaussian")
dsma_standardize(m, "wt", 2, 3)
}
