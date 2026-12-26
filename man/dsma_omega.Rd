\name{dsma_omega}
\alias{dsma_omega}
\alias{dsma_validity}
\title{Congeneric reliability and construct diagnostics}
\description{Fit a continuous indicator CFA using lavaan with unit latent variances, simple structure and independent residuals.}
\usage{
dsma_omega(data, items)
dsma_validity(data, scales)
}
\arguments{
\item{data}{Numeric indicators in a data frame. Complete cases across all specified items are used.}
\item{items}{At least three distinct indicator names, already keyed in the intended direction.}
\item{scales}{Named list of at least two disjoint indicator vectors, each of length three or greater. Use syntactic names.}
}
\details{Omega divides squared summed loadings by that quantity plus summed residual variances. Composite reliability uses standardized loadings. AVE is the average squared standardized loading. HTMT divides mean absolute between-scale correlation by the geometric mean of within-scale means. The Fornell-Larcker flag checks both AVEs against squared latent correlation. Inspect global fit, convergence and content. These summaries cannot establish validity by themselves.}
\value{A dsma_flow with loadings, fit, scale and sample tables, plus pairwise diagnostics for multiple factors.}
\examples{
d <- lavaan::HolzingerSwineford1939
dsma_omega(d,paste0("x",1:3))$tables$scale
dsma_validity(d,list(visual=paste0("x",1:3),textual=paste0("x",4:6)))$tables$pairs
}
