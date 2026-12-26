\name{dsma_assumptions}
\alias{dsma_assumptions}
\alias{dsma_regression}
\alias{dsma_outliers}
\alias{dsma_relationships}
\title{Regression assumptions, case influence and unusual observations}
\description{Fit a model or inspect an existing fit. Explore association and unusual values without deleting flagged rows.}
\usage{
dsma_regression(data, outcome, predictors, family = "gaussian",
  ordered = FALSE, cluster = NULL)
dsma_assumptions(model, ordered = FALSE, cluster = NULL)
dsma_outliers(data, variables, method = "all", alpha = .05, trees = 64L,
  seed = 1L)
dsma_relationships(data, variables, method = "spearman")
}
\arguments{
\item{data}{Data frame. Regression uses complete model and cluster rows and records source positions.}
\item{outcome, predictors}{Numeric response and predictor column names.}
\item{family}{Gaussian, binomial, poisson or gamma in lowercase. Gamma uses a log link.}
\item{ordered}{For linear models, run Durbin-Watson, Breusch-Godfrey and Goldfeld-Quandt tests in supplied order.}
\item{cluster}{One grouping column name in regression or aligned vector in assumptions for a one-way HC1 sandwich covariance.}
\item{model}{Unweighted full-rank lm or glm with intercept, no offset or omissions, or a merMod or glmmTMB fit with numeric response.}
\item{variables}{Distinct numeric columns with at least eight observed values and positive variation.}
\item{method}{For outliers use all or univariate. For relationships use pearson, spearman or kendall.}
\item{alpha}{Screening level for normal-theory tests and robust distances.}
\item{trees, seed}{Isolation tree and projection count, and random seed.}
}
\details{Ordinary regression includes studentized Breusch-Pagan, RESET and a White auxiliary regression when estimable. VIFs apply to design columns. Design-based generalized VIFs use determinant ratios for term blocks with adjustment by the reciprocal of twice the block dimension. HC3 is used without clusters. Flags use Cook distance above 4/n, hat above twice average or absolute studentized residual above three. GLM deletion diagnostics use approximations. Mixed fits provide conditional residuals and random covariance diagnostics only. Q-Q plots are descriptive. Ordered tests require meaningful row order.

Outlier screens include adjusted boxplots, MAD, Grubbs and generalized ESD up to ten percent. Multivariate analysis requires 10 to 3000 complete rows, at least three per dimension and full rank. It uses minimum covariance determinant distances, standardized Euclidean local outlier factors with floor square root of n neighbors (minimum three, ties in row order), isolation paths with subsamples up to 256 and maximum standardized projected deviations. High scores deserve inspection. No cases are removed. Relationships use pairwise complete observations and Holm correction.}
\value{A dsma_flow audit with named tables, plot keys and replay inputs. Use \code{dsma_tables}, \code{dsma_plots} and \code{dsma_panel}.}
\examples{
a <- dsma_regression(mtcars, "mpg", c("wt","hp"))
a$tables$tests
dsma_panel(a)
dsma_relationships(mtcars,c("mpg","wt","hp"))$tables
dsma_outliers(mtcars,c("mpg","wt"),trees=10)$tables$multivariate
}
