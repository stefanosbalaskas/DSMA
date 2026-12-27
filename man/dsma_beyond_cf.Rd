\name{dsma_beyond_cf}
\alias{dsma_lmoments}
\alias{dsma_shape_uncertainty}
\alias{dsma_shape_cluster}
\alias{dsma_shape_map}
\alias{dsma_tail_audit}
\alias{dsma_quantile_compare}
\alias{dsma_distribution_distance}
\alias{dsma_conditional_shape}
\alias{dsma_distribution_candidates}
\alias{dsma_distribution_stability}
\alias{dsma_distribution_evidence}
\alias{dsma_distribution_decision}
\alias{dsma_beyond_cf}
\alias{dsma_distribution_report}
\alias{plot.dsma_cf}
\alias{summary.dsma_cf}
\title{Beyond Cullen-Frey distributional and response contrast audit}
\description{Compare marginal shape, stability, held-out predictive loss and response mean contrasts.}
\usage{
dsma_lmoments(x,trim=1L)
dsma_shape_uncertainty(x,B=499L,level=.95,seed=1L)
dsma_shape_cluster(x,participant,stimulus=NULL,
    B=499L,level=.95,seed=1L)
dsma_shape_map(x,cloud=NULL)
dsma_tail_audit(x,probs=c(.90,.95,.99))
dsma_quantile_compare(x,y,
    probs=c(.01,.05,.25,.5,.75,.95,.99))
dsma_distribution_distance(x,y)
dsma_conditional_shape(x,participant=NULL,stimulus=NULL,fitted=NULL)
dsma_distribution_candidates(x,type=c("continuous","count"),
    families=NULL)
dsma_distribution_stability(x,type="continuous",families=NULL,
    participant=NULL,stimulus=NULL,B=199L,seed=1L,limits=c(.15,.5,.05))
dsma_distribution_evidence(x,type="continuous",families=NULL,
    participant=NULL,stimulus=NULL,B=199L,
    folds=3L,seed=1L,limits=c(.15,.5,.05))
dsma_distribution_decision(evidence)
dsma_beyond_cf(data,outcome,effect=NULL,participant=NULL,stimulus=NULL,
    estimand="mean_difference",adjust=NULL,from=NULL,to=NULL,
    type=c("continuous","count"),
    families=NULL,B=199L,folds=3L,seed=1L,
    level=.95,margin=0,limits=c(.15,.5,.05))
dsma_distribution_report(x,directory=NULL,
    formats=c("html","pdf","json"))
\method{summary}{dsma_cf}(object, ...)
\method{plot}{dsma_cf}(x, ...)
}
\arguments{
\item{x,y}{Finite numeric samples. For plot and report, x is the fitted audit.}
\item{data,outcome}{Complete data frame and response column name. At least eight observations with variation.}
\item{effect,adjust}{Optional main effect column name and additional adjustment column names.}
\item{participant,stimulus}{Identity vectors or, for the integrated workflow, column names. Supply independent sampling axes.}
\item{estimand}{The supported effect is a standardized response mean difference.}
\item{from,to}{Two settings, defaulting to the two observed levels when binary. The direction is to minus from.}
\item{type,families}{Continuous measurements permit norm, lnorm, gamma, weibull and exp. Positive-support families require strictly positive data. Nonnegative integer counts permit pois, geom and nbinom. Supply at least one compatible family.}
\item{trim}{Symmetric L-moment trimming count.}
\item{probs}{Type 7 quantile probabilities. Tail probabilities must be strictly between one half and one.}
\item{fitted}{Aligned response predictions.}
\item{B,seed,level}{Resampling count of at least two, seed and pointwise confidence level.}
\item{folds}{Number of folds per identity axis or for rows.}
\item{limits}{Three nonnegative exploratory tolerances for empirical KS, endpoint quantile error in sample standard deviations and excess mean negative log score.}
\item{margin}{Nonnegative symmetric practical margin in response units.}
\item{cloud}{Optional shape uncertainty or cluster result from the same sample.}
\item{evidence}{Result of dsma_distribution_evidence.}
\item{directory,formats}{New or empty output directory and report formats passed to dsma_report. Without a directory return tables.}
\item{object}{A fitted workflow.}
\item{...}{Reserved for generic methods.}
}
\details{
The point map uses central moments divided by sample size, squared skewness and Pearson kurtosis, ordinary L-ratios, Bowley skewness and Moors octile kurtosis. The cross and triangle mark normal and exponential population values. Dashed and dotted lines show the Gamma locus and moment lower bound. The resampling cloud is descriptive. Pointwise percentile limits are calculated separately using finite values. Ordinary and symmetrically trimmed L-moments follow dsma_robust. Six rows are required for trimmed shape. Between-group summaries weight each identity equally. Within-group deviations center one axis at a time. Conditional summaries use response residuals and fitted values. Tail counts are strict, tail means include ties.
The distance functions integrate the absolute empirical CDF difference and the square root of twice its integrated square for Wasserstein-1 and energy distance. The quantile difference is x minus y.

Resampling draws rows, entire groups, or independent multinomial counts for each crossed identity with product multiplicities. Empty intersections and failed fits reduce usable draws. This procedure is approximate and can be conservative. Training excludes every held-out identity on either supplied axis. Loss is row-weighted. Each marginal family is fitted by maximum likelihood. KS checks both sides of discrete jumps. The tail discrepancy is the largest absolute 5th or 95th percentile error divided by sample standard deviation. Win shares split ties for smallest KS among common successful draws. They are not posterior probabilities.

The screen requires at least 19 attempts, 80 percent usable draws and complete validation. Any unresolved eligible family gives the state insufficient. Otherwise retain families passing both shape thresholds on the original data and at least half of their valid resamples, within the specified log loss gap of the best passing family. The states one, multiple and none describe this candidate set only. The thresholds are illustrative choices, not calibrated tests. Choose them before use and vary them in sensitivity analyses.

With an effect, separate working regressions use Gaussian identity and, for positive observations, lognormal with empirical smearing, Gamma and inverse Gaussian with log links. Counts use Poisson and negative binomial log means. Standardize both predictions to the original covariate rows and difference their averages. Resample the regression fit using the same design draws. Effects do not condition on selecting a marginal winner. At least 19 valid draws and 80 percent success are required for intervals. Inspect failures, warnings and held-out RMSE. The models assume a correctly specified marginal mean and do not estimate random effects. No adjustment for model selection, informative dropout or multiplicity is implied.
}
\value{The integrated audit provides named tables, register, inputs, limitations, shape cloud, marginal evidence and effect models. Its summary returns the register and key comparisons. Plotting returns the object invisibly. Shape mapping returns coordinates invisibly. Uncertainty returns draws and limits. Evidence returns a table, support plan, limits and splits. Decision returns state, retained names and statuses. The other diagnostics return data frames. Reporting returns tables or exported paths.}
\examples{
x <- datasets::faithful$eruptions
dsma_lmoments(x)
dsma_distribution_distance(x[1:50],x[51:100])
a <- dsma_beyond_cf(datasets::faithful,"eruptions",B=19,
                     families=c("norm","lnorm"))
summary(a)
}
\seealso{\code{\link{dsma_fit}}, \code{\link{dsma_robust}}, \code{\link{dsma_report}}}
