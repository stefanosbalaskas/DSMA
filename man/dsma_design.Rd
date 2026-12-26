\name{dsma_design}
\alias{dsma_design}
\alias{dsma_crossboot}
\alias{dsma_pit}
\alias{dsma_zero}
\alias{dsma_censored}
\alias{dsma_contrast}
\title{Validation, calibration and sensitivity with repeated measurements}
\description{Separate transfer designs, resample paired gains, assess held-out predictive CDFs, fit two-part counts or right-censored times and compare standardized contrasts.}
\usage{
dsma_design(person, item, mode = c("person", "item", "crossed"),
            folds = 3L, seed = 1L, score = NULL)
dsma_crossboot(gain, person, item, item2 = NULL,
               target = c("row", "person"), B = 999L, seed = 1L)
dsma_pit(upper, cluster, lower = upper, stratum = NULL, B = 999L, seed = 1L)
dsma_zero(formula, data, model = c("hurdle", "zip"))
dsma_censored(time, event, dist = c("weibull", "exponential", "lognormal"))
dsma_contrast(control, treated, weights = NULL, threshold = 0)
}
\arguments{
\item{person,item,item2}{Aligned identities. Splitting supports one item per row. The bootstrap optionally accepts two distinct items sharing a namespace.}
\item{mode,folds}{Holdout dimension and fold count per selected dimension.}
\item{seed,B}{Nonnegative seed and positive replicate count.}
\item{score}{Optional function of train and test row indices returning one loss per test row.}
\item{gain,target}{Baseline minus model loss and base weighting target.}
\item{upper,lower}{Held-out predictive CDF at the observation and its left limit. For continuous data use the same value.}
\item{cluster,stratum}{Independent cluster IDs and optional prespecified calibration groups.}
\item{formula,data,model}{Count regression formula, data frame and Poisson hurdle or zero-inflated Poisson choice.}
\item{time,event,dist}{Positive durations, event indicators (1 observed, 0 censored) and survival family.}
\item{control,treated}{Matched numeric response-scale prediction matrices. Rows are units and columns are models.}
\item{weights,threshold}{Nonnegative unit weights and decision cutoff.}
}
\details{Crossed folds test every observed block intersection, excluding both matching groups from training. Product exponential weights reweight fixed predictions. Percentiles are descriptive. The PIT test uses the maximum absolute calibration discrepancy at nine deciles over strata and a centered Gaussian cluster multiplier reference. A zero variance cell yields NA. Requires many independent clusters, fixed external predictions and prespecified groups. No correction for overlapping training sets. Count fits use pscl. Survival fits use survival with an intercept only and independent right censoring. Neither fit corrects for clustering.}
\value{Design returns splits, row losses and their mean. Crossboot returns the estimate, target, draws and percentiles. PIT returns randomized values, grid, strata, errors, statistic, cluster count and approximate p-value. Zero and censored return native pscl and survreg objects. Contrast returns weighted differences, range and threshold flags. Stability concerns point estimates only.}
\examples{
d <- datasets::CO2
a <- dsma_design(d$Plant, d$conc, "crossed")
length(a$splits)
dsma_contrast(matrix(0, 3, 2), cbind(1:3, 3:1))
}
