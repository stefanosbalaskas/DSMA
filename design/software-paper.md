# DSMA: Distributional Diagnostics and Shared Membership Audits in R

Stefanos Balaskas

Software paper draft accompanying DSMA 2.9.0. This manuscript has not undergone peer review.

## Summary

A study with 30 viewers and 20 images can produce 600 rows. Predictions for a new viewer, another encounter with a familiar image and a new viewer seeing a new image require different validation splits. DSMA records the sampling units and prediction target alongside model evidence, effects and numerical failures. The package links distributional assessment, prediction, sensitivity analysis and reporting through reusable R objects. We illustrate how the resulting audit can be inspected, rerun and checked against independent calculations. This article addresses software behaviour and implementation agreement. The comparative distribution study and the small-sample inference experiments have separate analysis records.

## Statement of need

A fixation count of zero can denote no gaze entry, an observation ending before entry, or lost tracking. These observations lead to different scientific targets. Even a well-fitting count distribution cannot identify which mechanism generated the zero. Similarly, a researcher may report hundreds of trials while drawing information from a small number of repeated stimuli. Marginal skewness and kurtosis summarize the values without describing these dependencies.

Existing software supplies specialized estimation and diagnostic procedures. DSMA uses glmmTMB and lme4 for mixed models and compares numerical results with external implementations. Its purpose is to keep the target, dependence assumptions, warnings and sensitivity results together, allowing a reader to reconstruct how the analysis led to a claim. Agreement among implementations is evidence about computations under matched assumptions. It leaves questions of sampling, identification and generalization open.

## Workflow

The analyst names the response, its measurement scale and the prediction population. The measurement screen suggests plausible families, with explicit overrides for rounded durations and bounded scales. For repeated measurements, the holdout design can separate participants, stimuli or both. Crossed splits remove rows sharing either test identity from training. Holding out both dimensions answers a more demanding prediction question and can reduce the available training sample sharply.

For regression contrasts, the analyst changes a predictor across an empirical population while retaining the other covariates. The reported difference averages response predictions under each setting. In log-link models, integration over centered Gaussian effects with variance V multiplies the mean evaluated at zero effects by exp(V/2). With random slopes V varies by design row. For two-part Gamma models the positive mean is multiplied by the probability of a nonzero response under the assumption of independent component effects.

Parametric bootstrap replicates simulate a new response at the observed design and repeat estimation and standardization. The case bootstrap resamples independent rows or whole groups, assigning fresh identities to duplicated groups. Case resampling is unavailable when both grouping dimensions are present. DSMA records each draw and withholds percentile endpoints if the original fit or a refit requires review. This conservative reporting rule can leave intervals unavailable for weakly identified data. It does not repair selection bias or establish nominal coverage.

## Beyond Cullen–Frey in version 2.8.0

A pooled skewness–kurtosis pair can reflect between-person differences, within-person variation or both. The workflow pairs those coordinates with signed skewness, quantile summaries, L-moment ratios and symmetrically trimmed L-moment ratios (Hosking, 1990, Elamir and Seheult, 2003). A common sequence of draws preserves the relationship between diagnostics. With crossed factors the multiplicity of observation (i,j) is the product of independent bootstrap frequencies for i and j (Owen, 2007). Sparse intersections can yield unusable draws. Each interval reports its own denominator.

The marginal screen checks support, empirical distribution discrepancies and tail quantiles before comparing held-out log scores. Its thresholds are configurable descriptive choices. A near tie can preserve several candidates. The frequency with which a family wins is sensitive to the candidate list and is not a posterior probability. Regression comparisons use a separate set of working mean models. For a difference, the target averages fitted means at the second exposure minus those at the first over a common covariate distribution. Lognormal fits use empirical retransformation. Holding out both identities in a crossed design leaves some observations outside each training and test pair. Report test counts with prediction errors.

## Architecture and data flow

| Layer | Entry points | Inspectable output |
|---|---|---|
| Measurement and shape | dsma_distribution_candidates, dsma_shape_cluster | Support exclusions, draws and usable counts |
| Candidate evidence | dsma_distribution_evidence, dsma_distribution_decision | Training and test indices, scores, decisions |
| Integrated audit | dsma_beyond_cf, summary, plot | Design register, tables and limitations |
| Existing fitted models | dsma_check | Fit checks and sensitivity summaries |
| Reporting | dsma_distribution_report | HTML, PDF or machine-readable JSON |

The integrated result inherits from dsma_cf, dsma_flow and dsma_audit. Summary and plot dispatch to the distributional implementation while the report writer reuses the common export infrastructure. The inputs slot can contain original observations. A replay bundle should be handled as research data and inspected before executing its code.

```r
library(DSMA)
d <- lme4::sleepstudy
a <- dsma_beyond_cf(d, "Reaction", "Days", "Subject",
                    from = 0, to = 5, B = 499, seed = 2801,
                    families = c("norm", "lnorm", "gamma"))
summary(a)
for (s in a$results$evidence$splits) {
  stopifnot(!length(intersect(d$Subject[s$train], d$Subject[s$test])))
}
stopifnot(sum(a$tables$holdouts$test) == nrow(d))
dsma_distribution_report(a, tempfile(), formats = c("html", "pdf", "json"))
```

The example checks for overlap in participant identities and accounts for test rows. A failed fold remains visible in validity counts. For a hierarchical target the explicit model interface below allows the analyst to estimate random effects.

## Worked example

The sleepstudy data distributed with lme4 contain repeated reaction times. The following example estimates the change in mean milliseconds between days zero and five under a common slope and varying intercepts.

```r
library(DSMA)
m <- dsma_hierarchical(lme4::sleepstudy, "Reaction", "Days",
                       person = "Subject", family = "gaussian")
m$table
dsma_standardize(m, "Days", 0, 5)
u <- dsma_uncertainty(m, "Days", 0, 5, B = 999, seed = 93)
table(u$rows$status)
u[c("estimate", "lower", "upper")]
```

Compare this specification with a varying slope and examine whether subject-specific changes are plausible. The number of bootstrap draws should be chosen with attention to the stability of the interval endpoints. The companion site also analyzes signal loss in word recognition, observed peak theophylline concentrations and responses to behavioural scenarios.

## Numerical verification

The reproducible script design/parity.R compares standardized response means with emmeans and their difference with marginaleffects in an additive fuel-economy regression. Maximum absolute differences were 3.36 × 10⁻⁷ and 4.72 × 10⁻⁷ respectively. For continuous simulations without ties, empirical ranks matched DHARMa at all 32 observations. The package's default randomized rank includes the observation and is a distinct convention. Small finite-population confidence sequences were checked by enumerating the binary paths for all possible success counts at N = 8. This enumeration is a regression test for a specific design.

The release pipeline runs 50 comparisons against five external packages. The version 2.8 verification suite carries forward 919 comparisons, including refitted held-out scores and checks of percentile endpoints using shared R draws. In version 2.9, a separate SciPy implementation refits three families on 96 fixed samples and checks log likelihood, Kolmogorov–Smirnov discrepancy, tail error and independent test loss. Checks on exported statistics test the decision logic separately from the numerical fitting. Measured line coverage cannot establish statistical calibration.

## Computational performance

We measured the workflow above under Ubuntu on a GitHub-hosted runner with one OpenBLAS and OpenMP thread. One call at each budget warmed up the implementation. Five further calls at the same seed measured elapsed time without rendering or file export. The data had 180 records and 18 participants.

| Draws | Median seconds | Range in seconds |
|---:|---:|---:|
| 39 | 0.170 | 0.169–0.170 |
| 199 | 0.671 | 0.668–0.676 |
| 499 | 1.614 | 1.610–1.774 |

Elapsed time grows with the number of fits. The resampling index list requires storage proportional to the total number of sampled rows across draws. A crossed design with K groups of folds on each axis may require K squared pairs of training and test sets. The timings are descriptive for this machine, data and configuration. They do not measure scaling to large studies or relative speed across libraries. The release includes the runner session and all fifteen timings.

## Reproducibility and availability

Install with `remotes::install_github("stefanosbalaskas/DSMA@v2.9.0")`. The [release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v2.9.0) includes checked source, numerical fixtures, reports and a checksum manifest. The [manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) provides worked workflows. Run `Rscript design/examples29.R` from the source directory to reproduce the timings. Run `Rscript design/cf28.R` and then `(cd cf28 && python3 ../design/cf28.py)` for the integrated examples. The R implementation and verification scripts are available under GPL-3.

## Selected methods and software references

* Hosking JRM (1990). [L-moments: analysis and estimation of distributions using linear combinations of order statistics](https://doi.org/10.1111/j.2517-6161.1990.tb01775.x). Journal of the Royal Statistical Society B, 52, 105–124.
* Elamir EAH, Seheult AH (2003). [Trimmed L-moments](https://doi.org/10.1016/S0167-9473(02)00250-5). Computational Statistics & Data Analysis, 43, 299–314.
* Owen AB (2007). [The pigeonhole bootstrap](https://doi.org/10.1214/07-AOAS122). Annals of Applied Statistics, 1, 386–411.

* Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest Package: Tests in Linear Mixed Effects Models. Journal of Statistical Software. https://doi.org/10.18637/jss.v082.i13
* Halekoh U, Højsgaard S (2014). A Kenward-Roger Approximation and Parametric Bootstrap Methods for Tests in Linear Mixed Models. Journal of Statistical Software. https://doi.org/10.18637/jss.v059.i09
* Luke SG (2017). Evaluating significance in linear mixed-effects models in R. Behavior Research Methods. https://doi.org/10.3758/s13428-016-0809-y

* Bates D, Mächler M, Bolker B, Walker S (2015). Fitting Linear Mixed-Effects Models Using lme4. Journal of Statistical Software. https://doi.org/10.18637/jss.v067.i01
* Brooks ME et al. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. The R Journal. https://doi.org/10.32614/RJ-2017-066
* Waudby-Smith I, Ramdas A (2020). [Confidence sequences for sampling without replacement](https://proceedings.neurips.cc/paper/2020/hash/e96c7de8f6390b1e6c71556e4e0a4959-Abstract.html). NeurIPS.
* Janson S (2004). Large deviations for sums of partly dependent random variables. Random Structures & Algorithms, 24, 234–248.
* Angelopoulos AN, Bates S, Fisch A, Lei L, Schuster T (2024). Conformal Risk Control. ICLR.
* Reference implementations and manuals: [emmeans](https://cran.r-project.org/package=emmeans), [marginaleffects](https://cran.r-project.org/package=marginaleffects), [DHARMa](https://cran.r-project.org/package=DHARMa).
