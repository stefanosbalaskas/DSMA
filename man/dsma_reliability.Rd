\name{dsma_reliability}
\alias{dsma_reliability}
\alias{dsma_sample_size}
\title{Internal consistency and cost-based design planning}
\description{Assess a scale or rank candidate balanced crossed designs.}
\usage{
dsma_reliability(data, items, reverse = character(), bounds = NULL,
  B = 999L, level = .95, seed = 1L)
dsma_sample_size(people, items, effect, variance = c(1,1,1), B = 5000L,
  alpha = .05, target = .8, seed = 1L, cost = c(1,1,1))
}
\arguments{
\item{data}{Data frame containing numeric items.}
\item{items}{At least three item columns for reliability or candidate item counts for planning.}
\item{reverse, bounds}{Reverse-keyed columns and common scale limits.}
\item{B, seed}{Resampling or simulation count and random seed.}
\item{level}{Confidence level for raw alpha.}
\item{people, effect, variance}{Person counts, mean difference from zero and person, item and error variances.}
\item{alpha, target}{Test size and target power.}
\item{cost}{Costs per person, item and observed cell.}
}
\details{Reliability uses complete rows, raw and standardized Cronbach alpha, item-rest correlations, alpha on deletion and percentile intervals from independent row resampling. Any invalid replicate withholds limits. Inspect item content separately.

Planning uses \code{dsma_power} for a two-sided balanced Gaussian grand mean test. A candidate qualifies if its one-sided 95 percent Wilson lower bound reaches the target. Cost ranks qualifying designs. Empty choice means none qualified. The bound covers simulation uncertainty for a single design. Check null errors and replicate the chosen design independently.}
\value{A dsma_flow with scale and item statistics or all candidate designs and the cheapest qualifying row.}
\examples{
dsma_reliability(attitude,c("rating","learning","raises"),B=49)$tables
dsma_sample_size(c(10,30),c(8,20),1,B=199)$tables
}
