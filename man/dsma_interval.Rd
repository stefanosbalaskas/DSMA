\name{dsma_interval}
\alias{dsma_interval}
\alias{dsma_cif}
\title{Incomplete event times and competing causes}
\description{Fit a parametric time distribution or estimate nonparametric cause-specific cumulative incidence.}
\usage{
dsma_interval(left, right, dist = c("weibull", "exponential", "lognormal"))
dsma_cif(time, cause)
}
\arguments{
\item{left,right}{Positive numeric endpoints. Equal endpoints denote exact events. NA on the left denotes left censoring and NA on the right denotes right censoring. Otherwise events occur after left and at or before right.}
\item{dist}{Intercept-only survival family.}
\item{time}{Nonnegative observed event or censoring times.}
\item{cause}{Zero for right censoring and positive integers for distinct causes.}
}
\details{Interval fitting uses survival::survreg with interval2 coding. For Weibull fits the shape is the reciprocal of the fitted scale and the time scale is the exponentiated intercept. Check identifiability and the observation process. The competing-risk estimator uses the Aalen-Johansen recursion for one initial state and absorbing causes. At tied times events precede censoring. It assumes independent right censoring, no delayed entry and known causes. The two procedures are separate and do not fit interval-censored competing risks jointly.}
\value{A survreg model or a data frame of time, risk set size, event-free survival and cumulative incidence by cause. No uncertainty intervals are calculated for incidence.}
\examples{
dsma_interval(c(NA,1,2,3,4), c(1,1,3,3,NA), "exponential")
dsma_cif(c(1,1,2,3), c(1,0,2,0))
}
