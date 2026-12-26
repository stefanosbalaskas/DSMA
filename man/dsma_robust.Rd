\name{dsma_robust}
\alias{dsma_robust}
\title{L-moments, symmetric trimmed L-moments and medcouple}
\description{Computes the first four sample L-moments and their trimmed analogues using expected order statistics over subsamples.}
\usage{
dsma_robust(x, trim = 1L)
}
\arguments{
\item{x}{Finite numeric vector with at least four plus twice trim observations.}
\item{trim}{Nonnegative integer removed per tail in the order-statistic definition.}
}
\details{Order r uses subsamples of size r plus twice trim, with binomial weights over the middle r order statistics. No observations are globally deleted. Medcouple uses robustbase::mc on the original sample.}
\value{Ordinary and trimmed L1 through L4 with tau3 and tau4 ratios, trim and medcouple. Undefined ratios and constant-sample medcouple return NA.}
\examples{
dsma_robust(datasets::faithful$eruptions)
}
