\name{dsma_robustness}
\alias{dsma_robustness}
\alias{dsma_tost}
\alias{dsma_multiverse}
\alias{dsma_influence}
\alias{plot.dsma_robustness}
\title{Compare conclusions across aligned specifications}
\description{Enumerate analytical choices, test equivalence, summarize effect stability and refit after deleting identities.}
\usage{
dsma_multiverse(data, choices, analyse)
dsma_tost(estimate, se, margin, df = Inf, alpha = .05)
dsma_robustness(results, margin, alpha = .05, weights = NULL)
\method{plot}{dsma_robustness}(x, ...)
dsma_influence(data, person, item, estimate, item2 = NULL)
}
\arguments{
\item{data}{Analysis data frame.}
\item{choices}{Named list of distinct decision vectors for a Cartesian grid.}
\item{analyse}{Function of data and one decision row. Return a named list with estimate, positive se, positive df (Inf for normal), and explicit character estimand and scale.}
\item{estimate}{Numeric estimates for TOST, or a scalar estimation function of a data frame for deletion analysis.}
\item{se,df}{Standard errors and scalar or per-estimate degrees of freedom.}
\item{margin}{Positive symmetric equivalence and practical margin, in effect units.}
\item{alpha}{One-sided equivalence test size between zero and one half.}
\item{results}{Multiverse table or aligned data frame with the five required analysis fields.}
\item{weights}{Nonnegative averaging weights in table order. Equal by default.}
\item{x,...}{Robustness summary and additional plotting arguments.}
\item{person,item,item2}{Aligned identities. An optional second item shares the item namespace.}
}
\details{TOST takes the larger one-sided p-value against the two margins. Equivalence requires both tests below alpha. Positive or negative decisions require the two-sided 1-alpha interval wholly beyond the corresponding practical margin. The remaining cases are inconclusive. The specification curve orders point estimates and displays pointwise intervals. No multiplicity or selection adjustment is applied. Target labels must agree and warnings and failures require review. Users must verify scientific comparability themselves. Shares and decisions count every row equally. Weights affect the average and spread only. Mixture SD combines weighted within-model squared standard errors and between-estimate variance. It is not a sampling standard error for an average of correlated fits.}
\value{Multiverse returns decision rows and fit diagnostics. TOST returns component and joint p-values, decisions and 1-2 alpha intervals. Robustness returns evidence, conclusion, range, sign and practical shares, weighted average and dispersion. Plot invisibly returns sorted evidence. Influence reports each deletion, removed row count, estimate, change from full data and errors.}
\examples{
d <- data.frame(estimate=c(.2,.3),se=c(.05,.08),df=Inf,
                estimand="mean gain",scale="seconds")
a <- dsma_robustness(d,.1)
a$evidence
plot(a)
}
