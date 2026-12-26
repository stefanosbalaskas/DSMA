\name{dsma_missing}
\alias{dsma_missing}
\alias{plot.dsma_missing}
\alias{dsma_pool}
\title{Missing outcome sensitivity and scalar multiple-imputation pooling}
\description{Audit a bounded mean under alternative assumptions, or pool estimates from completed datasets.}
\usage{
dsma_missing(y, bounds, stratum = NULL, probability = NULL,
             delta = 0, threshold = NULL)
\method{plot}{dsma_missing}(x, ...)
dsma_pool(completed, analyse = function(x) c(mean(x), stats::var(x)/length(x)),
          level = 0.95)
}
\arguments{
\item{y}{Numeric outcomes with NA for missing records.}
\item{bounds}{Two finite scientifically justified support endpoints.}
\item{stratum}{Fully observed grouping variable. Each group needs observed outcomes.}
\item{probability}{Optional observation probabilities for every row. Defaults to observed fractions within strata.}
\item{delta}{Shifts in original units added to observed stratum means for missing records only.}
\item{threshold}{Optional decision cutoff on the overall mean.}
\item{x,...}{Audit result and additional plot arguments.}
\item{completed}{List of at least two completed datasets from proper imputation.}
\item{analyse}{Function returning a scalar estimate followed by its complete-data variance, not its standard error. Default assumes independent numeric samples.}
\item{level}{Two-sided confidence level.}
}
\details{The observed mean is a benchmark under missing completely at random. The stratified mean assumes missing at random conditional on the supplied strata. The normalized inverse probability estimate depends on correct positive probabilities. Supplied probabilities affect IPW only. The pattern-mixture curve clips each shifted missing mean to the support. Tipping solves the piecewise linear equation independently of grid spacing. Bounds assign all missing records to each endpoint. They describe the recorded cohort without sampling uncertainty. None of these diagnostics identifies a missingness mechanism. Pooling uses Rubin total variance and original large-sample degrees of freedom without a finite complete-data correction.}
\value{An audit with observed, mar, ipw, effective sample size, largest normalized weight, bounds, pattern counts, sensitivity grid and tipping delta (NA without missingness or a strictly interior cutoff). Plot draws the grid. Pool returns estimate, within and between variances, total variance, standard error, degrees of freedom, interval and individual results.}
\examples{
a <- dsma_missing(c(1,2,NA,4), c(0,5), delta=-3:3, threshold=2)
plot(a)
dsma_pool(list(c(1,2,3), c(1,2,4)))
}
