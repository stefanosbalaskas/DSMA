\name{dsma_inference_compare}
\alias{dsma_matching}
\alias{dsma_matching_plot}
\alias{dsma_matching_compare}
\alias{dsma_matching_sensitivity}
\alias{dsma_satterthwaite}
\alias{dsma_kenward_roger}
\alias{dsma_fixed_tests}
\alias{dsma_failure_audit}
\alias{dsma_boot_precision}
\alias{dsma_boot_interval}
\alias{dsma_boot_failures}
\alias{dsma_boot_test}
\alias{dsma_boot_calibrate}
\alias{dsma_inference_compare}
\alias{dsma_inference_plot}
\alias{dsma_inference_report}
\alias{dsma_contrast_inference}
\alias{dsma_df_diagnostics}
\title{Disjoint matching and small-sample Gaussian mixed model inference}
\description{Select disjoint observations or compare procedures for a fixed linear contrast in a Gaussian mixed model.}
\usage{
dsma_matching(mask,method=c("maximum" ,"greedy","weighted"),
  weights=NULL)
dsma_matching_plot(mask,method=c("maximum","greedy","weighted"),
  weights=NULL)
dsma_matching_compare(mask,weights=NULL)
dsma_matching_sensitivity(x,B=99L,level=.95,seed=1L)
dsma_satterthwaite(model,term,
  level=.95,rhs=0)
dsma_kenward_roger(model,term,
  level=.95,rhs=0)
dsma_fixed_tests(model,term,
  level=.95,rhs=0)
dsma_failure_audit(model)
dsma_boot_precision(exceed,valid,level=.95,looks=1L)
dsma_boot_interval(x,level=.95)
dsma_boot_failures(x)
dsma_boot_test(model,term,B=999L,
  level=.95,rhs=0,seed=1L,looks=1L)
dsma_boot_calibrate(model,term,stages=c(499L,1999L,9999L),
  level=.95,rhs=0,seed=1L)
dsma_inference_compare(model,term,B=999L,
  level=.95,rhs=0,seed=1L)
dsma_inference_plot(x)
dsma_inference_report(x)
dsma_contrast_inference(model,contrasts,level=.95)
dsma_df_diagnostics(model,term)
}
\arguments{
\item{mask}{Logical person by item matrix indicating observed pairs.}
\item{method}{Maximum cardinality, greedy selection or maximum cardinality with a secondary weight objective.}
\item{weights}{Numeric matrix of prespecified edge scores. Use the same dimensions as mask.}
\item{x}{For matching, a numeric matrix with NA at unobserved pairs. For bootstrap helpers, a boot test result. For reporting and plotting, an inference comparison.}
\item{model}{A full rank REML fit from \code{lme4::lmer}. Use complete, unweighted data for simulation. The failure audit also accepts other merMod fits.}
\item{term}{A fixed coefficient name or contrast vector in fixed coefficient order.}
\item{contrasts}{Matrix of contrasts, one per row in fixed coefficient order.}
\item{level}{Nominal confidence level.}
\item{rhs}{Null contrast value.}
\item{B}{Simulation count of at least two.}
\item{seed}{Random seed.}
\item{exceed,valid}{Number of exceedances and number of successful simulations.}
\item{looks}{Prespecified number of precision assessments.}
\item{stages}{Increasing vector of prespecified bootstrap sizes.}
}
\details{
The matching linear program has unit vertex capacities. Its bipartite incidence matrix gives integral vertices. Weighted matching prioritizes cardinality before normalized weight. The dense constraint budget is ten million elements. Random weights explore alternatives without uniformly sampling matchings. Overlapping sets are dependent. Their t limits assume independent normal matched observations with common mean and variance. Choose the assignment and weights without using outcomes.

Wald uses a normal reference. Satterthwaite uses lmerTest and Kenward-Roger uses pbkrtest adjusted covariance and denominator degrees of freedom. The contrast table adjusts p-values by Holm within each method. Intervals are pointwise. Inspect singularity before interpreting results.

The parametric bootstrap draws new random effects and errors using fitted variances. It shifts simulated fixed means onto the null, refits the same model and compares absolute studentized contrasts. This is a plug-in test. Equal-tailed bootstrap t limits use the empirical signed pivots. The two-sided absolute test and asymmetric interval can differ. The corrected p-value adds one to numerator and denominator. Exact binomial limits concern the exceedance probability among valid draws. Nonconverged refits and errors are excluded and counted. Singular converged refits are retained and flagged. At least two valid draws are required.
Staged calibration repeats simulations at the specified sizes with the same seed. Bonferroni-adjusted limits allow stopping when the Monte Carlo interval excludes the test threshold. The precision guarantee concerns simulation error only. Use fixed sizes for interval estimation. Large simulations can require substantial memory.
}
\value{The matching plot invisibly returns selected indices. Matching returns indices, comparison counts or repeated subsets and intervals. Fixed tests return data frames. The fit audit reports singularity, convergence and dropped columns. Bootstrap tests return draws, failure counts, precision and endpoints. Calibration adds a history. Bootstrap helpers return a precision table, two endpoints or a count table. Inference comparison returns rows, fit and bootstrap information. Plotting returns rows invisibly. Reporting adds agreement and review flags.}
\examples{
dsma_matching_compare(matrix(TRUE, 4, 3))
m <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
dsma_fixed_tests(m, "Days")
}
