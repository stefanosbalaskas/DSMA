\name{dsma_decisions}
\alias{dsma_risk_bounds}
\alias{dsma_cumulative}
\alias{dsma_selective}
\alias{dsma_loads}
\title{Identify risk differences and assess decision uncertainty}
\description{Calculate empirical event-risk bounds, time-uniform ordinal limits, selective error certificates and bounded-difference intervals.}
\usage{
dsma_risk_bounds(control, treated, d = c(-2, 2), k = c(-2, 2))
dsma_cumulative(observed, N, categories, alpha = .05, strata = 1L)
dsma_selective(confidence, error, thresholds, risk = .1, delta = .05)
dsma_loads(loss, person, item, item2 = NULL, weights = NULL, alpha = .05)
}
\arguments{
\item{control,treated}{Count vectors in order target event, competing event, unclassified event, no event and lost status.}
\item{d,k}{Two ordered log odds shift limits for unclassified causes and losses. Each arm can vary independently.}
\item{observed}{Integer categories from one through categories in concealed random order without replacement.}
\item{N,categories,strata}{Population size in this stratum, number of ordered categories and total number of strata protected simultaneously.}
\item{alpha}{Noncoverage probability.}
\item{confidence,error}{Unit interval scores and numeric zero or one error indicators, one pair per independent calibration unit.}
\item{thresholds}{Distinct prespecified acceptance thresholds in the unit interval.}
\item{risk,delta}{Maximum conditional error and familywise probability of a false certificate.}
\item{loss,weights}{Unit interval losses and optional fixed nonnegative row weights.}
\item{person,item,item2}{Identity vectors with a common item namespace.}
}
\details{Risk bounds are empirical identification limits without sampling uncertainty. If neither cause is observed, shifted allocations are undefined. Cumulative confidence sequences use a uniform mixture over population counts, a union bound over cuts and strata, and ordered remaining counts. An empty intersection returns missing limits. Selective prediction uses one-sided exact binomial limits with Bonferroni correction. Deployment and calibration must be identically distributed and the predictor must be frozen independently. Load intervals apply McDiarmid's inequality to independent primitive person, item and row innovations. A shared shock outside this structure invalidates the interval.}
\value{Risk bounds and cumulative limits are data frames. Selective results include rows, the most permissive certified threshold or NA, and minimum zero-error sample size. Load results include the weighted estimate, limits, proxy and a table of load contributions.}
\examples{
dsma_risk_bounds(c(20,30,10,35,5), c(25,15,12,30,18))
dsma_cumulative(c(2,1,3), 10, 3)
dsma_selective(rep(.9, 40), rep(0, 40), c(.7,.8))
dsma_loads(c(.1,.3,.2), 1:3, c(1,1,2))
}
