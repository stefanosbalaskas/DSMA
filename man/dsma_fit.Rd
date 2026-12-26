\name{dsma_fit}
\alias{dsma_fit}
\alias{plot.dsma_fit}
\title{Compare marginal maximum likelihood fits on independent observations}
\description{Computes information criteria, refitted parametric bootstrap goodness of fit and held-out log loss for a fixed family set.}
\usage{
dsma_fit(x, type = c("continuous", "count"), families = NULL,
         B = 199L, folds = 5L, seed = 1L, alpha = 0.05)
\method{plot}{dsma_fit}(x, family = names(x$details)[1], ...)
}
\arguments{
\item{x}{At least eight finite independent measurements or a fitted object for plotting.}
\item{type}{Continuous measurements or nonnegative integer counts.}
\item{families}{NULL selects all candidates for the type. Continuous names are norm, lnorm, exp, gamma and weibull. Count names are pois, geom and nbinom.}
\item{B}{Positive number of bootstrap samples per model.}
\item{folds}{Number of shared random folds between two and sample size.}
\item{seed}{Nonnegative integer random seed.}
\item{alpha}{Threshold for a Holm-adjusted lack-of-fit flag.}
\item{family}{One successfully fitted family name.}
\item{...}{Additional graphical arguments such as main.}
}
\details{Positive continuous families exclude zero. Geometric counts start at zero. Gamma and Weibull shape use profile score roots. Negative binomial size uses bounded profile optimization and requires an interior solution. AICc adds 2k(k+1)/(n-k-1) to AIC as a conventional approximation. KS checks both sides of each empirical jump, using the discrete left limit for counts. Each simulated sample is refitted. The upper tail estimate includes one added exceedance and one added draw. Failed replicates suppress the p-value. Holm adjustment counts all requested candidates. A flag indicates possible misspecification. Absence of a flag cannot establish adequacy. Use larger B for inference. Row folds do not support dependent data.}
\value{A list with table, details by family (parameters, row loss, bootstrap statistics and theoretical quantiles), sorted observations, fold assignments and controls. Smaller criteria and mean held-out negative log density or mass are preferred within a common measurement type. Incomplete results are NA. Plot draws a quantile comparison against the identity line.}
\examples{
m <- dsma_fit(datasets::faithful$eruptions, B = 9)
m$table
plot(m, "norm")
}
