\name{dsma_gain}
\alias{dsma_gain}
\title{Audit paired loss improvements on fixed test records}
\description{Computes a weighted mean loss improvement and variance estimates for recurring people and items.}
\usage{
dsma_gain(gain, person, item, item2 = NULL, target = c("row", "person"))
}
\arguments{
\item{gain}{Finite numeric baseline loss minus candidate loss on identical rows.}
\item{person}{Participant identifiers, one per score.}
\item{item}{First item identifiers.}
\item{item2}{Optional distinct second item per row, sharing the first item namespace.}
\item{target}{Equal row or equal observed participant weights.}
}
\value{List of target, counts, estimate, iid and union variance estimates and status.}
\details{Uncorrected residual sandwich for a weighted mean. Assumes zero covariance between rows without shared identities. Negative estimates are retained. Even positive estimates can be biased with few clusters. Training uncertainty is excluded.}
\examples{
dsma_gain(c(1,2,6), c(1,1,2), 1:3, target="person")
}
