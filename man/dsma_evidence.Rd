\name{dsma_evidence}
\alias{dsma_allocation}
\alias{dsma_sequence}
\alias{dsma_record}
\alias{dsma_bound}
\alias{dsma_ranks}
\title{Sensitivity, sequential validation and dependent prediction risk}
\description{Assess unresolved events, finite population audits, participant-level risk and bounded losses with shared identifiers.}
\usage{
dsma_allocation(counts, prior = rep(1, 5), d = 0, k = 0, B = 2000L, seed = 1L)
dsma_sequence(observed, N, alpha = .05, targets = 1L)
dsma_record(score, person, alpha = .1, target = c("average", "complete"))
dsma_bound(loss, person, item, item2 = NULL, weights = NULL, alpha = .05)
dsma_ranks(observed, simulations, method = c("randomized", "empirical"))
}
\arguments{
\item{counts,prior}{Five counts and positive Dirichlet shapes in order target event, competing event, unclassified event, no event and lost status.}
\item{d,k}{Log odds shifts for unclassified causes and lost status respectively.}
\item{B,seed}{Number of posterior draws and random seed.}
\item{observed}{Binary observations in concealed random order without replacement for sequential inference, or numeric responses for ranks.}
\item{N,targets}{Population size up to one million and multiplicity divisor.}
\item{alpha}{Error or risk level in the open unit interval.}
\item{score}{Fixed nonconformity scores, larger for worse predictions.}
\item{person,item,item2}{Identity vectors. The two item columns share a namespace.}
\item{target}{Mean within-person miss fraction or any miss in a person.}
\item{loss,weights}{Unit interval losses and optional fixed nonnegative row weights.}
\item{simulations}{Finite numeric matrix with one row per response and one column per draw.}
\item{method}{Randomized ranks including the observation, or empirical midranks excluding it. Randomization consumes the current RNG stream.}
}
\details{Allocation reports equal-tail 95 percent posterior intervals for each shift pair and a closed-form posterior mean at zero shifts. Sequential inference inverts a uniform mixture over population success totals against hypergeometric probabilities and intersects accepted sets. Empty paths return missing limits. Complexity can be proportional to population size times sample size. Record calibration requires exchangeable whole records and independent training. It charges one full loss for the new participant and returns infinity if necessary. The graph interval uses greedy independent color classes and a weighted Hoeffding bound. It requires joint independence within each color, fixed weights and complete dependence identifiers. A common unrecorded shock invalidates this argument.}
\value{Allocation returns rows, reference mean and empirical bounds. Sequence returns running integer limits. Record returns the target, participant count, cutoff and empirical loss. Bound returns estimate, interval, proxy and color assignments. Ranks returns a numeric vector.}
\examples{
dsma_allocation(c(12, 8, 4, 9, 3), B = 100)
dsma_sequence(c(1, 0, 0, 1), 12)
dsma_record(1:20, rep(1:10, each = 2))
dsma_bound(c(.2, .5, .4), 1:3, c(1, 1, 2))
dsma_ranks(1:3, cbind(0:2, 2:4), "empirical")
}
