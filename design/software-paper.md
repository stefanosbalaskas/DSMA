# Beyond Cullen–Frey with DSMA: auditing distributional choices and shared observations in R

Stefanos Balaskas

Software paper draft accompanying DSMA 1.1.0. This manuscript has not undergone peer review.

## Summary

A distributional plot can suggest a plausible response family while leaving the unit of inference unresolved. In a study of 30 viewers and 20 images, the same 600 records can be used to estimate performance for another trial, another viewer, or an entirely new set of viewers and images. DSMA makes these choices explicit in R. It connects distributional screening, design-aware prediction, response standardization, sensitivity analysis and reporting. We illustrate why this distinction matters in a balanced Gaussian experiment and describe a reproducible procedure for auditing a fitted analysis.

## Statement of need

A fixation count of zero can denote no gaze entry, an observation ending before entry, or lost tracking. These observations lead to different scientific targets. Even a well-fitting count distribution cannot identify which mechanism generated the zero. Similarly, a researcher may report hundreds of trials while drawing information from a small number of repeated stimuli. Marginal skewness and kurtosis summarize the values without describing these dependencies.

Existing software supplies specialized estimation and diagnostic procedures. DSMA uses glmmTMB and lme4 for mixed models and compares numerical results with external implementations. Its purpose is to keep the target, dependence assumptions, warnings and sensitivity results together, allowing a reader to reconstruct how the analysis led to a claim. Agreement among implementations is evidence about computations under matched assumptions. It leaves questions of sampling, identification and generalization open.

## Workflow

The analyst names the response, its measurement scale and the prediction population. The measurement screen suggests plausible families, with explicit overrides for rounded durations and bounded scales. For repeated measurements, the holdout design can separate participants, stimuli or both. Crossed splits remove rows sharing either test identity from training. Holding out both dimensions answers a more demanding prediction question and can reduce the available training sample sharply.

For regression contrasts, the analyst changes a predictor across an empirical population while retaining the other covariates. The reported difference averages response predictions under each setting. In log-link models, integration over centered Gaussian effects with variance V multiplies the mean evaluated at zero effects by exp(V/2). With random slopes V varies by design row. For two-part Gamma models the positive mean is multiplied by the probability of a nonzero response under the assumption of independent component effects.

Parametric bootstrap replicates simulate a new response at the observed design and repeat estimation and standardization. The case bootstrap resamples independent rows or whole groups, assigning fresh identities to duplicated groups. Case resampling is unavailable when both grouping dimensions are present. DSMA records each draw and withholds percentile endpoints if the original fit or a refit requires review. This conservative reporting rule can leave intervals unavailable for weakly identified data. It does not repair selection bias or establish nominal coverage.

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

## Additional evidence from unresolved records

Four extensions implement selected methods from the DSMA methodology reports. The first separates unrestricted empirical event-risk bounds from posterior sensitivity to allocations of unknown causes and lost outcomes. The second intersects sequential hypergeometric acceptance sets for a finite population revealed in concealed random order. The third calibrates a threshold for either average within-person loss or complete-record error under exchangeable records. The fourth colors a graph of shared identities and uses bounded-loss concentration within independent color classes. The latter requires joint independence within each class. A common unmeasured shock can defeat that assumption. These procedures address different uncertainties and their outputs should not be pooled as interchangeable confidence limits.

## Numerical verification

The reproducible script design/parity.R compares standardized response means with emmeans and their difference with marginaleffects in an additive fuel-economy regression. Maximum absolute differences were 3.36 × 10⁻⁷ and 4.72 × 10⁻⁷ respectively. For continuous simulations without ties, empirical ranks matched DHARMa at all 32 observations. The package's default randomized rank includes the observation and is a distinct convention. Small finite-population confidence sequences were checked by enumerating the binary paths for all possible success counts at N = 8. This enumeration is a regression test for a specific design.

## Crossed simulation

We generated 10,000 complete arrays of 30 people and 20 stimuli using seed 706. Each response was the sum of independent, centered, unit-variance Gaussian person, stimulus and row effects. The target was the grand population mean. Its variance was 1/30 + 1/20 + 1/600 = 0.085. The crossed estimate adds the sample variance of row means divided by 30 and the sample variance of column means divided by 20, subtracting the residual mean square divided by 600 to avoid counting the residual contribution twice. All methods used the same normal critical value. Reusing the arrays after adding 0.5 generated the alternative.

| Variance method | Null rejection | Coverage | Power |
|---|---:|---:|---:|
| Independent rows | 0.6380 | 0.3620 | 0.9099 |
| Crossed components | 0.0575 | 0.9425 | 0.4150 |
| Known variance | 0.0514 | 0.9486 | 0.4082 |

No variance estimate was nonpositive. The Monte Carlo standard error of crossed coverage was 0.00233. The 0.0075 shortfall from nominal coverage indicates residual finite-sample error. The apparently high power of the independent-row procedure comes at an unacceptable false-positive rate. Null rejection and coverage are complementary here. The balanced experiment does not validate nonlinear mixed-model bootstrap intervals, arbitrary missingness, or unbalanced multiple memberships.

## Reproducibility and availability

The [repository](https://github.com/stefanosbalaskas/DSMA) provides source, tests and build instructions under GPL-3. The [release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v1.1.0) provides the checked source and machine-readable evidence. Run `dsma_crosscal(B = 10000, seed = 706)` to reproduce the crossed experiment. The [manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) describes further analyses and the limitations of individual procedures. Replay files may contain identifiable data and executable functions.

## Selected methods and software references

* Bates D, Mächler M, Bolker B, Walker S (2015). Fitting Linear Mixed-Effects Models Using lme4. Journal of Statistical Software. https://doi.org/10.18637/jss.v067.i01
* Brooks ME et al. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. The R Journal. https://doi.org/10.32614/RJ-2017-066
* Waudby-Smith I, Ramdas A (2020). [Confidence sequences for sampling without replacement](https://proceedings.neurips.cc/paper/2020/hash/e96c7de8f6390b1e6c71556e4e0a4959-Abstract.html). NeurIPS.
* Janson S (2004). Large deviations for sums of partly dependent random variables. Random Structures & Algorithms, 24, 234–248.
* Angelopoulos AN, Bates S, Fisch A, Lei L, Schuster T (2024). Conformal Risk Control. ICLR.
* Reference implementations and manuals: [emmeans](https://cran.r-project.org/package=emmeans), [marginaleffects](https://cran.r-project.org/package=marginaleffects), [DHARMa](https://cran.r-project.org/package=DHARMa).
