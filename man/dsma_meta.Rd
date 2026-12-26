\name{dsma_meta}
\alias{dsma_meta}
\alias{dsma_bayesian}
\alias{dsma_equivalence}
\alias{dsma_multiverse_analysis}
\title{Synthesis, Bayesian sensitivity and threshold decisions}
\description{Combine independent estimates, update normal priors, compare two groups against margins or enumerate linear model specifications.}
\usage{
dsma_meta(estimate, se, labels = seq_along(estimate),
  method = c("REML","fixed"), level = .95)
dsma_bayesian(estimate, se, prior_mean = 0, prior_sd = 1, margin = 0,
  level = .95)
dsma_equivalence(data, outcome, group, margin, design = "independent",
  id = NULL, alternative = c("equivalent","higher","lower"), alpha = .05)
dsma_multiverse_analysis(data, outcome, term, optional,
  required = character(), margin = 0, level = .95)
}
\arguments{
\item{estimate, se}{At least three independent study estimates with positive standard errors for synthesis. One estimate with known standard error for Bayesian updating.}
\item{labels, method}{Unique labels and restricted likelihood or common-effect weighting.}
\item{level}{Interval probability.}
\item{prior_mean, prior_sd}{Common scalar prior mean and positive prior standard deviations.}
\item{margin}{Positive symmetric equivalence bound or nonnegative practical threshold in outcome or coefficient units.}
\item{data, outcome, group}{Complete analysis data and names of outcome and grouping columns.}
\item{design, id}{Independent groups or paired data with an identity column.}
\item{alternative, alpha}{Two one-sided tests or noninferiority with higher or lower values preferable, and one-sided size.}
\item{term, optional, required}{Numeric target predictor and optional or mandatory adjustment names. One to ten optional predictors.}
}
\details{Meta-analysis uses inverse variance weights, normal intervals and Cochran Q. I-squared is reported as a percentage. Estimated heterogeneity is treated as known in the interval. Bayesian updating uses a normal likelihood and normal priors. Log BF10 is the log marginal likelihood ratio versus zero. Prediction assumes a new estimate of equal precision.

Equivalence uses second minus first factor level and a central interval with coverage one minus twice alpha. Higher tests the lower bound and lower tests the upper bound. Inspect the test table. The multiverse includes all optional subsets with both ordinary and HC3 standard errors. Specifications are dependent and may change the estimand.}
\value{A dsma_flow with interval rows and method-specific tables.}
\examples{
dsma_meta(c(.1,.4,.6),c(.1,.12,.15))$tables
dsma_bayesian(.3,.2,prior_sd=c(.2,.5,1))$tables
dsma_equivalence(sleep,"extra","group",1,"paired","ID")$tables$test
dsma_multiverse_analysis(mtcars,"mpg","wt",c("hp","disp"))$tables$decision
}
