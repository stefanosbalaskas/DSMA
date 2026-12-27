# Beyond Cullen–Frey with DSMA: auditing distributional choices and shared observations in R

Stefanos Balaskas

Software paper draft accompanying DSMA 2.5.0. This manuscript has not undergone peer review.

## Summary

A distributional plot can suggest a plausible response family while leaving the unit of inference unresolved. In a study of 30 viewers and 20 images, the same 600 records can be used to estimate performance for another trial, another viewer, or an entirely new set of viewers and images. DSMA makes these choices explicit in R. It connects distributional screening, design-aware prediction, response standardization, sensitivity analysis and reporting. We examine balanced and sparse designs, including incomplete crossings, derive simultaneous variance bounds that remain valid when a component vanishes, and compare the software with independent likelihood and contrast calculations.

In 270,000 simulations on three fixed designs, we compare moment intervals with nonnegative component adjustment and a disjoint-subset t procedure. In an uneven Gaussian design with weak intercept variation, the raw method failed in 17.76% of runs. The disjoint subset attained 95.14% coverage but detected a half-unit shift in only 16.58% of runs. These results motivate displaying the number of usable intervals and the cost of each sensitivity analysis.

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

## Incomplete crossing and variance boundaries

A complete crossing is uncommon when participants see subsets of the available stimuli. Consider an observation vector with expectation µ1 and covariance V = aAA′ + bBB′ + cI. The incidence matrices A and B assign observations to people and items. Here a and b are nonnegative and c is positive. We condition on the assignment pattern and assume mutually independent Gaussian intercepts and errors. The model describes a common population mean. Outcome-dependent dropout changes the interpretation and requires a separate observation model.

### Restricted estimation

Write H = V/c and let r be the residual from fitting the intercept by generalized least squares with H. Profiling out c gives the restricted objective, up to constants,

    log |H| + log (1′ H⁻¹ 1) + (n − 1) log {r′ H⁻¹ r / (n − 1)}.

DSMA evaluates this expression by Cholesky solves and minimizes it with an analytic restricted score and a bounded L-BFGS-B optimizer from two starts in log(1 + variance ratio) coordinates. The plug-in standard error is the square root of c divided by the square root of the intercept information under H. All start codes are retained. Among objectives tied within 10⁻¹⁰, a converged fit takes precedence. Numerical convergence cannot guarantee a global optimum. The implementation flags boundary solutions and requires a connected incidence graph with residual degrees of freedom. Dense factorization limits practical sample size. Sparse estimation in lme4 remains preferable for large studies.

### Simultaneous confidence limits

Let M project orthogonally away from B. Use the nonzero singular directions of MA, with squared singular values λⱼ and projected outcomes zⱼ. Gaussianity implies independent coordinates of variance c + aλⱼ. Consequently the sum of zⱼ²/(c + aλⱼ) has a chi-square distribution with rank(MA) degrees of freedom, even when a = 0. Exchanging A and B yields a second pivot. Projecting away both factors gives a residual sum of squares divided by c with n − rank([A B]) degrees of freedom.

Allocate α/3 to each two-sided pivot. The probability that all three pivot inequalities hold is at least 1 − α by the union bound. The first pivot decreases in both a and c. Its lower endpoint therefore uses the upper residual limit and upper chi-square quantile. Its upper endpoint uses the opposite pair. Truncating negative solutions to zero preserves coverage on the joint event. The same argument applies to b. This conservative projection can yield wide limits. The guarantee concerns variances under the Gaussian model and does not transfer to the fitted mean, an adaptively selected model or informative assignment.

### Reproducible evaluation

The [incomplete crossing example](https://stefanosbalaskas.github.io/DSMA/articles/incomplete.html) retains 38 of 48 assignments across eight people and six items. The benchmark fixes this pattern and compares 24 data sets with an independently implemented sparse REML fit using lme4 and BOBYQA. Eight draws use zero person variance. The test suite also checks the balanced reduction against independently calculated mean-square limits and exchanges factor identities after rescaling the response.

The calibration experiment fixes the item and residual variances at one and varies person variance across zero, 0.05 and one. For each condition the script records joint coverage, Monte Carlo standard error and the proportion of person intervals excluding zero. All replicates contribute to the denominator. The design isolates boundary behaviour under correct specification. It leaves distributional robustness and more severe sparsity for further investigation.

### Results for incomplete designs

Across 24 paired fits, maximum absolute discrepancies from lme4 were 1.39 × 10⁻⁷ or less for the three variance estimates, 1.04 × 10⁻⁹ for the intercept and 1.39 × 10⁻⁸ for its standard error. All selected optimizations converged. These comparisons concern the fixed set of test problems generated with seed 150.

As a check on measured responses, we used the Penicillin data distributed with lme4. Removing every thirteenth record from the first left 132 of 144 measurements. We recalculated the interval endpoints in a nonorthogonal dummy-contrast basis by solving the corresponding covariance systems directly. The largest absolute discrepancy from singular-value inversion was 1.08 × 10⁻¹¹. The mask was imposed for verification. It supplies no evidence about the mechanism of missing data in other studies.

| Person variance | Joint coverage | Monte Carlo SE | Person interval excludes zero |
|---:|---:|---:|---:|
| 0 | 97.45% | 0.35 pp | 0.15% |
| 0.05 | 96.75% | 0.40 pp | 0.10% |
| 1 | 96.55% | 0.41 pp | 39.70% |

The three intervals jointly contained the generating variances more often than the nominal 95% target in these simulations. At person variance one, 60.3% of the person intervals still included zero. The design therefore has limited ability to distinguish person heterogeneity from noise. Zero inclusion alone provides little justification for dropping that effect. At the two smallest variances, counts excluding zero were three and two out of 2,000. The difference of one event is too small to interpret as a change in power.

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

## Mean inference with incomplete assignment

Consider a fixed observed set of n person and item pairs. The goal is the common marginal mean under the additive model above. If person i has count dᵢ and item j has count fⱼ, independence of the random effects gives the variance of the observed cell mean as

    a sum_i (d_i/n)^2 + b sum_j (f_j/n)^2 + c/n.

An intercept shared by several cells enters the mean once with the total weight of those cells. This explains why the effective information depends on the count distribution. The within-item residual mean square averages variation among distinct people at a fixed item. Its expectation is a + c. The corresponding within-person expectation is b + c. Subtracting the residual mean square from the two-factor additive fit gives unbiased component estimates under fixed, exogenous assignment. The calculations require positive residual degrees of freedom. On a complete grid the resulting mean variance reduces to the crossed formula above.

The raw interval uses a normal critical value when the estimated variance is positive. We retain negative estimates and mark missing endpoints. An alternative projects each negative intercept component to zero. This change can increase the estimated variance and introduces bias. Neither normal approximation accounts fully for component uncertainty.

A third calculation sorts observed pairs by increasing sum of the two marginal counts, using row and column indices to break ties. It keeps a pair only if neither identity has been selected. The selected scores use mutually disjoint sets of independent effects. Under Gaussian sampling with positive total variance they are independent normal observations with equal variance. Studentizing their mean by the subset sample standard deviation divided by the square root of the subset size therefore gives a t pivot with one fewer degree of freedom than selected pairs. This argument requires a fixed ordering independent of responses. The greedy subset can be small and is not guaranteed to have maximum size. Under heavy tails and skewness the t comparison is approximate.

### Calibration and model choice

The earlier balanced study exposed a failure mode. With eight participants, six items, intercept standard deviations of 0.1 and residual standard deviation one, the raw variance was nonpositive in 877 of 10,000 Gaussian runs. Conditional coverage was 87.94%. Conditioning on success alone would obscure a practical cost of the procedure.

For version 2.5.0 we crossed three assignment patterns with three common intercept standard deviations (0, 0.1 and 1) and three effect laws (Gaussian, standardized Student t with five degrees of freedom and centered exponential). Residual standard deviation was one. Each cell uses 10,000 draws and compares all three methods on the same scores. We report invalid counts, conditional 95% coverage, mean width and power at a shift of 0.5. The simulation standard errors use the valid count for each method. Comparisons across patterns combine changes in sample size and allocation.

```r
mask <- outer(1:8, 1:6, function(i, j) j <= 2 + i %% 5)
dsma_mask_stress(mask, sd = c(.1,.1,1), B = 10000, seed = 2513)$summary
```

Python independently constructs the matching, solves fixture regressions by least squares and averages the fitted covariance matrix. It also recomputes operating characteristics from the saved R draws. This second check shares the random inputs. It cannot detect every possible error in their generation.

### Results for uneven assignment

In the eight-person, six-item design, person i received items 1 through 2 + (i modulo 5), giving 32 observed pairs. The Gaussian simulation with both intercept standard deviations set to 0.1 used seed 2513. The target coverage was 95% and the alternative shifted the mean by 0.5.

| Rule | Scores used | Invalid per 10,000 | Conditional coverage | Conditional power |
|---|---:|---:|---:|---:|
| Raw moments | 32 | 1,776 | 89.13% | 68.00% |
| Nonnegative components | 32 | 0 | 97.00% | 60.55% |
| Disjoint subset | 6 | 0 | 95.14% | 16.58% |

Only 8,224 raw intervals entered the conditional estimates. The Monte Carlo standard errors for coverage were approximately 0.34, 0.17 and 0.22 percentage points, respectively. Matching retained less than one fifth of the observations. Its low power illustrates why protecting coverage by discarding shared observations can be expensive. With both intercept standard deviations increased to one, projection yielded 91.06% coverage and matching yielded 95.12%. The nonnegative constraint alone therefore does not ensure calibration. These scenarios do not support automatic switching after an invalid result.

### Empirical consequences

In the CO2 experiment, holding out plants by identity reduced the risk of testing on familiar plants. Adding log concentration to a linear model lowered grouped root mean squared error from 10.128 to 9.179. For Oxboys growth measurements the addition of squared age reduced the same loss from 8.122 to 8.118 while mean absolute error rose from 6.231 to 6.233. The latter ranking depends on the loss and both differences are small. These examples use four grouped folds with seed 240 and establish performance only for these particular splits. The contrast illustrates why a report should retain both the prediction target and loss function.

### Limitations and software scope

The dense fixed-mask routine accepts up to 1,000 observed pairs. It does not address repeated trials in one cell, informative assignment, correlated random slopes or arbitrary heterogeneity. Researchers should prespecify variance scenarios and avoid selecting the interval after seeing which excludes zero. The contribution of this implementation is a common audit of competing rules, their failure frequencies and sensitivity to design. The component identities and Student pivot use established statistical arguments.

## Reproducibility and availability

The [repository](https://github.com/stefanosbalaskas/DSMA) provides source, tests and build instructions under GPL-3. The [release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v2.5.0) provides the checked source and machine-readable evidence. Run `dsma_crosscal(B = 10000, seed = 706)` to reproduce the crossed experiment. The [manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) describes further analyses and the limitations of individual procedures. Replay files may contain identifiable data and executable functions.

Reproduce the fixed-mask experiment with `Rscript design/validation25.R`. The release supplies validation25.csv, draws25.csv.gz, fixture25.csv and interval25.csv. Run the evidence job in .github/workflows/check.yaml for the full R and Python dependency sequence and empirical fixtures. The calibration design uses seeds 2501 through 2527. The software is available under GPL-3 and versioned archives are linked from the release.

## Selected methods and software references

* Bates D, Mächler M, Bolker B, Walker S (2015). Fitting Linear Mixed-Effects Models Using lme4. Journal of Statistical Software. https://doi.org/10.18637/jss.v067.i01
* Brooks ME et al. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. The R Journal. https://doi.org/10.32614/RJ-2017-066
* Waudby-Smith I, Ramdas A (2020). [Confidence sequences for sampling without replacement](https://proceedings.neurips.cc/paper/2020/hash/e96c7de8f6390b1e6c71556e4e0a4959-Abstract.html). NeurIPS.
* Janson S (2004). Large deviations for sums of partly dependent random variables. Random Structures & Algorithms, 24, 234–248.
* Angelopoulos AN, Bates S, Fisch A, Lei L, Schuster T (2024). Conformal Risk Control. ICLR.
* Reference implementations and manuals: [emmeans](https://cran.r-project.org/package=emmeans), [marginaleffects](https://cran.r-project.org/package=marginaleffects), [DHARMa](https://cran.r-project.org/package=DHARMa).
