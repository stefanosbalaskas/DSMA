# Beyond Cullen–Frey with DSMA: auditing distributional choices and shared observations in R

Stefanos Balaskas

Software paper draft accompanying DSMA 2.8.0. This manuscript has not undergone peer review.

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

## Beyond Cullen–Frey in version 2.8.0

A pooled skewness–kurtosis pair can reflect between-person differences, within-person variation or both. The workflow pairs those coordinates with signed skewness, quantile summaries, L-moment ratios and symmetrically trimmed L-moment ratios (Hosking, 1990, Elamir and Seheult, 2003). A common sequence of draws preserves the relationship between diagnostics. With crossed factors the multiplicity of observation (i,j) is the product of independent bootstrap frequencies for i and j (Owen, 2007). Sparse intersections can yield unusable draws. Each interval reports its own denominator.

The marginal screen checks support, empirical distribution discrepancies and tail quantiles before comparing held-out log scores. Its thresholds are configurable descriptive choices. A near tie can preserve several candidates. The frequency with which a family wins is sensitive to the candidate list and is not a posterior probability. Regression comparisons use a separate set of working mean models. For a difference, the target averages fitted means at the second exposure minus those at the first over a common covariate distribution. Lognormal fits use empirical retransformation. Holding out both identities in a crossed design leaves some observations outside each training and test pair. Report test counts with prediction errors.

### Empirical checks of the complete workflow

We used 499 draws, seed 2801 and three folds per sampling axis. The illustrative screening limits were 0.15 for KS, 0.5 sample standard deviations for the largest endpoint discrepancy at the fifth and 95th percentiles and 0.05 natural log units per held-out observation for excess loss. We required the two discrepancy limits to hold on the original sample and in at least half the usable draws. A family with less than 80% usable draws or incomplete scores leaves the overall comparison unresolved.

| Data | Resampled units | Marginal families retained |
|---|---|---|
| Old Faithful eruption durations | Rows | None |
| Sleep study reaction times | Subjects | Normal, lognormal, Gamma |
| Penicillin diameters | Plates and samples | None |
| Warp breaks | Rows | Negative binomial |

These results describe a restricted candidate list. For example, the pooled warp count comparison ignores the wool and tension treatments. Serial structure in eruption times could also affect uncertainty. An empty set invites further investigation of grouping, support and omitted structure.

For 180 observations from 18 subjects, the estimated day-five minus day-zero difference in reaction time depended on the working model. Each model produced 499 valid refits and predictions for all 180 records with subjects held out.

| Working model | Difference (ms) | Pointwise 95% percentile limits (ms) | Held-out RMSE (ms) |
|---|---:|---:|---:|
| Gaussian | 52.34 | 37.71 to 66.31 | 47.88 |
| Lognormal | 46.80 | 33.37 to 59.73 | 47.91 |
| Gamma | 48.55 | 35.57 to 60.86 | 47.83 |
| Inverse Gaussian | 48.39 | 35.34 to 60.93 | 47.82 |

Every interval lies above zero and spans an illustrative 50 ms threshold. The direction is consistent while the evidence leaves a change above 50 ms unresolved. The very similar prediction errors give little reason to choose one model solely on RMSE. These comparisons do not establish repeated-sampling coverage.

Run `Rscript design/cf28.R` from the repository root with this version installed and then `(cd cf28 && python3 ../design/cf28.py)`. Python enumerates order statistic combinations on a small fixture, fits distributions on the exported training splits and solves the mean-model equations separately. It checks identity separation and one test prediction per record per model in the sleep example. Percentile checks reuse the R draws. The release includes the inputs, the R draws and row-level verification tolerances in cf28.zip.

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

## From subset choice to inference on fixed contrasts

### Maximum matching and the role of assignment

For a fixed incidence graph, let each observed edge carry a decision variable between zero and one. Maximizing their sum subject to a capacity of one at every vertex solves the disjoint subset problem. Multiplying the item rows of the bipartite incidence matrix by minus one gives a directed incidence matrix. Total unimodularity and integer capacities imply integral vertices. DSMA uses lpSolve and checks integrality and absence of repeated identities. For secondary edge preferences, normalize weights to lie between minus one and one and add twice the smaller vertex count plus one to each objective coefficient. One additional edge dominates the largest possible secondary score difference. Users must prespecify weights independently of responses.

For example, consider four people with respective item sets {1,3,4}, {2,3}, {1,2} and {1}. The degree-based greedy rule retains three pairs. Assigning items 4, 3, 2 and 1 in person order retains all four. Optimizing cardinality need not optimize power under heterogeneity. Different optima reuse observations, so their distribution describes sensitivity to subset choice. It does not provide independent repeated evidence.

### Inference for a common linear contrast

For Gaussian mixed models fitted by restricted likelihood, let the target be a fixed coefficient contrast L beta and the null value be h. The workflow retains one fitted model and one design matrix. Wald uses the estimated fixed-effect covariance with a normal reference. Satterthwaite inference uses lmerTest. Kenward-Roger inference uses the adjusted covariance and denominator degrees of freedom from pbkrtest. These are integrations of existing methods. Agreement with the corresponding package calls checks the interface. With several contrasts, DSMA reports Holm-adjusted probabilities separately within each procedure. Confidence limits remain pointwise.

For parametric calibration, simulate new random effects and errors using the fitted variance parameters. Subtract X L' (L beta_hat - h)/(L L') from the simulated response. This enforces the null while retaining the fitted nuisance covariance. In a Gaussian linear model the studentized contrast is invariant to fixed shifts orthogonal to the target. For every refit compute the signed contrast relative to h divided by its estimated standard error. The two-sided estimate divides one plus the number of absolute statistics at least as large as observed by one plus the number of valid replicates. The equal-tailed interval reverses the signed pivot quantiles around the observed estimate. It need not agree exactly with the absolute test.

This calculation differs from a nested likelihood-ratio bootstrap. We include a separate maximum-likelihood comparison of sleepstudy models using PBmodcomp. Converged singular fits remain in the studentized calculation, with their frequency displayed. Nonconverged refits and errors are recorded and excluded. Precision intervals condition on valid draws. With K prespecified looks, each exact binomial interval uses error probability alpha/K. The union bound protects the sequence of precision assessments without requiring independent looks. This controls Monte Carlo error in estimating the plug-in tail probability, without guaranteeing nominal sampling error in the original study.

### Validation design

The matching grid combines five participant counts (8, 12, 24, 48, 96), four item counts (4, 6, 12, 24), four assignment patterns, four common intercept standard deviations (0, 0.1, 0.5, 1), three standardized laws (normal, t with five degrees of freedom and centered exponential), two person slope settings and two assignment mechanisms. The target is the marginal mean at covariate value one. The independent random slope, when present, contributes a standard deviation of 0.4. The residual standard deviation is one. The grid evaluates the null and a shift of 0.5 on paired samples. It generates scores only on the union of selected edges.

Each of the 3,840 scenarios has 1,000 replications. The two assignment policies reuse the latent draws. The informative stress condition allocates larger person effects to rows with larger counts when counts differ. Equal-count schedules serve as controls. This deliberately extreme selection violates the fixed-assignment assumption. Sparse blocks include a graph designed to challenge the greedy algorithm. Patterns need not contain every nominal item. Their relative frequency is a design choice and cannot estimate prevalence in practice.

A separate series of 120 Gaussian-model fits varies the generating law, intercept variance, assignment and random slope. Implementation comparisons use lmerTest contrast tables. A second 120 experiments use 12 people and six items with complete or incomplete assignment, with or without random slopes. Each uses 99 inner bootstrap refits. With only 30 experiments per cell these are stress checks. Even at a true rejection rate of 5%, the standard error of a cell proportion is about four percentage points. The empirical bootstrap uses 1,999 refits per data set. Python independently solves maximum matching with SciPy and minimizes the profiled fixed-effect restricted likelihood by dense Cholesky factorization for the two reference fits. It checks simulated decisions from saved R pivots.

### Results from the assignment and inference checks

Maximum matching improved cardinality on seven of the 80 prespecified graphs. Six improvements occurred in sparse blocks and one in an uneven design. On the 24 by 24 sparse graph, the maximum was 24 versus 18 greedy pairs. On most graphs, both rules retained the same number. Assignment selection driven by latent responses can bias either subset. More pairs cannot remove selection bias. For the targeted mixed fits, one cyclic item per person augments the sparse graph to allow a random slope with residual degrees of freedom.

| Bootstrap design | Null rejections | Intervals covering zero | Rejections at shift 0.5 | Invalid refits |
|---|---:|---:|---:|---:|
| Complete, intercepts | 2/30 | 25/30 | 7/30 | 5/2970 |
| Incomplete, intercepts | 2/30 | 28/30 | 7/30 | 1/2970 |
| Complete, random slopes | 2/30 | 26/30 | 11/30 | 7/2970 |
| Incomplete, random slopes | 0/30 | 29/30 | 4/30 | 69/2970 |

The 120 trials yielded 82 invalid refits among 11,880 attempts. The original model was singular in 44 trials. The table retains these trials. The absolute test uses a strict threshold below 0.05. Its rejection rate need not equal one minus the equal-tailed interval coverage. The observed 25/30 coverage in the first cell warrants further investigation before using small inner runs for inference.

In sleepstudy the estimated daily increase was 10.467 ms. A random intercept model gave an estimated standard error of 0.804 ms and 161 denominator degrees of freedom for both corrections. Allowing subject-specific slopes increased the standard error to 1.546 ms and reduced the corrected degrees of freedom to approximately 17. Against an illustrative 8 ms null, the Wald probability was 0.1105, the two adjusted probabilities were 0.1289 and the bootstrap estimate was 0.1408 (1,988 valid draws). Changing the random structure altered precision more than switching between the two degrees-of-freedom corrections.

In Penicillin the crossed intercept estimate was 22.972 with a standard error of 0.809. Satterthwaite and Kenward-Roger both gave approximately 5.49 degrees of freedom. Against an illustrative reference of 22, the Wald probability was 0.2292, the adjusted values were about 0.2785 and the bootstrap estimate was 0.2626 (1,998 valid draws). The empirical comparisons illustrate sensitivity, not a population-wide ranking of procedures.

## Auditing fitted analyses in version 2.7.0

A researcher may have fitted a model before encountering DSMA. The function dsma_check() accepts a fitted object and separates numerical information from residual structure and sensitivity to deletion. A missing indicator means that the check was unavailable. A fit without flags may still have the wrong mean function, dependence structure or observation model. The action list associates each warning with a suggested check. It never automatically deletes observations.

Ordinary linear regression uses response residuals. Generalized, additive and supported mixed models use Pearson residuals. For a Cox model the display relates martingale residuals to the linear predictor. It cannot establish proportional hazards. For single-group structural models it displays the lower triangle of the observed covariance matrix minus its fitted counterpart, including the diagonal. These are dependent matrix entries. Summaries of their magnitudes should not be interpreted as a sample of case residuals or compared directly to regression residual scales.

### Influence and practical decisions

For a fixed coefficient, deletion influence is the estimate after exclusion of a unit minus the original estimate. Units may be cases or entire groups. Ordinary linear and generalized linear refits reuse the fitted design columns, offset and weights. If preprocessing itself should vary on deletion, a user-supplied callback must repeat it. For mixed models the callback receives retained row indices and must reproduce the full estimate before the deletion loop. It is the analyst's responsibility to align the analysis population, row order and coding. Failed refits remain visible. A reversal prompts review of data quality and scientific scope, without implying that removing a unit is justified.

```r
fit <- lm(mpg ~ wt + hp, data = mtcars)
cases <- dsma_check(fit, "wt")
groups <- dsma_check(fit, "wt", cluster = mtcars$cyl)
range(cases$influence$rows$estimate)
range(groups$influence$rows$estimate)
```

Holding horsepower fixed, the estimated fuel economy difference for an additional 1,000 pounds was -3.878 miles per gallon. Individual car deletions gave estimates from -4.420 to -3.563. Excluding whole cylinder categories yielded a wider range from -5.116 to -2.561. These categories define deliberate sensitivity scenarios. The ranges are not sampling intervals. In a Poisson model of warpbreaks adjusted for tension, the estimated wool B log rate contrast was -0.206 and single-observation estimates ranged from -0.235 to -0.166. In the random-intercept sleepstudy model, removing each participant in turn gave estimated increases of 9.803 to 11.252 milliseconds per day.

For compatible intervals, dsma_conclusion_map() compares each lower and upper endpoint with a symmetric practical region fixed by the researcher. An interval wholly above, below or inside the region receives that label. Overlap remains uncertain and missing limits prevent a claim of agreement. A threshold of 7.3 milliseconds per day in the random-slope example places the Wald lower endpoint above the margin, while the two corrected limits cross it. This retrospective illustration shows what changes when uncertainty is adjusted. It is neither a prespecified clinical threshold nor an equivalence test.

### Expanded bootstrap calibration

We retained the four generating mechanisms from the earlier 30-trial exploration. Each used 12 participants and six items, a balanced assignment of the two predictor values across observed cells, Gaussian intercept standard deviations of 0.5 and residual standard deviation one. Incomplete designs excluded pairs whose indices summed to a multiple of three. The slope standard deviation was 0.4 when present. Eight random streams supplied 50 experiments apiece, two streams per cell. Each original fit generated 499 studentized refits. Power for a half-unit shift reused the null pivots under fixed-shift equivariance.

| Design | Null rejection | Coverage | Monte Carlo SE of coverage | Power | Invalid refits | Singular originals |
|---|---:|---:|---:|---:|---:|---:|
| Complete, intercepts | 4% | 96% | 1.96 pp | 55% | 29 | 8 |
| Incomplete, intercepts | 6% | 95% | 2.18 pp | 29% | 17 | 23 |
| Complete, slopes | 2% | 97% | 1.71 pp | 32% | 854 | 52 |
| Incomplete, slopes | 1% | 97% | 1.71 pp | 29% | 1,134 | 59 |

Each row summarizes 100 original experiments and 49,900 attempted refits. In total 2,034 of 199,600 refits were invalid. Two original incomplete slope fits had convergence flags. We retained their results in this operating assessment and recorded these flags in the trial tables. Singular fits are separately identified and may overlap with other flags. The large fraction of singular originals in the slope scenarios limits interpretation of apparent coverage. A one- or two-point departure from 95% coverage is within the scale of Monte Carlo uncertainty. Increasing the inner count reduces simulation noise for an individual test, whereas additional independent outer trials are needed for more precise calibration estimates.

### Numerical verification and limits

Python solves the ordinary regression by least squares and the Poisson score equations by numerical root finding. It independently computes fitted values, residuals and deletion contrasts. The balanced common time grid in sleepstudy permits a separate centered least-squares slope calculation after every participant deletion. These 476 comparisons cover specific examples. The calibration verifier recomputes 1,600 counts, probabilities and coverage indicators from saved R pivots. It shares the simulated outcomes and cannot independently verify every refit. The expanded run used the existing bootstrap engine before the audit interface was added. The release workflow checks its input file hashes against the tagged source.

## Reproducibility and availability

The [repository](https://github.com/stefanosbalaskas/DSMA) provides source, tests and build instructions under GPL-3. The [release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v2.8.0) provides the checked source and machine-readable evidence. Run `dsma_crosscal(B = 10000, seed = 706)` to reproduce the crossed experiment. The [manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) describes further analyses and the limitations of individual procedures. Replay files may contain identifiable data and executable functions.

Reproduce the fixed-mask experiment with `Rscript design/validation25.R`. The release supplies validation25.csv, draws25.csv.gz, fixture25.csv and interval25.csv. Run the evidence job in .github/workflows/check.yaml for the full R and Python dependency sequence and empirical fixtures. The calibration design uses seeds 2501 through 2527. The software is available under GPL-3 and versioned archives are linked from the release.

The new evidence is in study26-grid.zip and study26-1.zip through study26-4.zip. From the repository root run `Rscript design/validation26.R` and `Rscript design/bootstrap26.R 1` through task 4 in separate working copies. The inference26 job in .github/workflows/check.yaml preserves the exact commands, software environment and Python verification. The scripts use data distributed with lme4.

The [version 2.7.0 release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v2.7.0) includes audit27.zip, calibration27.zip and calibration27.csv. Run design/audit27.R and then run design/audit27.py from the audit27 output directory. The release-calibration27 workflow runs design/bootstrap27.R in isolated working directories for shards one through eight and consolidates their results with design/aggregate27.py. Source hashes, simulation logs and trial-level results accompany the calibration tables.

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
