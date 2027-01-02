# DSMA 3.2.0

[Version 3.2.0 on Zenodo](https://doi.org/10.5281/zenodo.25896247) · [All versions](https://doi.org/10.5281/zenodo.25654934)

* Choose a matching risk cap before data collection, compute the precision frontier and compare two-term CV1 intervals for regular crossed designs.
* Explore six diagnostic panels, including Gaussian coverage and the cost of choosing the shorter interval in a specific two-by-two example.
* Use the new workflow with matrices or long tables. Existing optimal interval functions remain unchanged.

# DSMA 3.1.0

[Software archive](https://doi.org/10.5281/zenodo.25769743)

* Add seven functions for connected regular crossed assignments, including Proposition 3 intervals, numerical certification, method comparisons and principal-angle plots.
* Add a fixation-duration tutorial, two gallery plots and independent Python optimisation checks.

# DSMA 3.0.1

[Archived software and DOI](https://doi.org/10.5281/zenodo.25701635)

Version 3.0.1 corrects two calculations. Recompute standardized means and contrasts for two-part Gamma, ZIP and ZINB fits if your zero predictor included fitted group effects. Both components now start at the fixed predictor. With integration enabled, each random effect distribution enters once. With integration disabled, all group effects are zero.

For Cox deletion audits, supply the data actually used in fitting, including censored records, in fitted order. Remove omitted records first. The callback receives row positions, even when the number of events is smaller. Use a patient identifier as the cluster for multiple intervals per patient.

# DSMA 3.0.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25699426)

* Freeze the 149-function interface and retain existing estimators and thresholds.
* Check matched candidate sets, mild misspecification, assignment bias and incomplete-design bootstrap calibration.
* Document numerical failures, operating limits, installation checks and two-platform resource use.

# DSMA 2.9.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25685630)

* Compare distribution screens on independent, grouped and crossed samples and report paired errors and abstentions. Evaluate mean contrasts in a separate experiment.
* Add empirical comparisons, timing evidence and an interactive gallery. The public R interface and screening defaults remain unchanged.

# DSMA 2.8.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25684558)

* Add the Beyond Cullen-Frey workflow with classical and robust shape, group resampling, candidate stability, predictive evidence and response-scale sensitivity.
* Report unresolved families, failed draws and identity-separated prediction alongside practical decisions.

# DSMA 2.7.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25683524)

* Inspect fitted models, residuals and deletion sensitivity using dsma_check(). Compare aligned intervals with a practical margin and retain unavailable decisions.
* Expand the crossed bootstrap study to 100 trials per cell with 499 refits each.

# DSMA 2.6.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25681109)

* Compare maximum, weighted and greedy disjoint matching. Explore sensitivity across alternative assignments.
* Audit Gaussian REML contrasts using Wald, Satterthwaite, Kenward-Roger and studentized parametric bootstrap inference. Track precision, singular fits and refit failures.

# DSMA 2.5.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25680449)

* Compare raw moment, projected and disjoint matched mean intervals with `dsma_mask_interval()`.
* Study nonpositive variance estimates and conditional calibration on fixed incomplete designs with `dsma_mask_stress()`.

# DSMA 2.4.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25672942)

* Estimate uncertainty in a complete crossed matrix and investigate calibration across four error distributions.
* Add 120,000 simulated datasets, timing and memory-size benchmarks, new held-out applications and independent Python checks to release validation.
* Start with a first-use tutorial, a workflow finder and grouped prediction guides. Browse articles by research task.

# DSMA 2.3.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25672197)

* Compare aligned held-out predictions with row or equal-group weighting. Inspect how removing each scoring unit changes RMSE gains.
* Match numerical results by metric name using explicit absolute and relative tolerances.
* Expand empirical checks against e1071, psych, metafor, nlme and yardstick. Independently refit held-out growth models in Python.

# DSMA 2.2.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25671731)

* Add correlated random slopes and integrated predictions for unseen groups in dsma_auto().
* Estimate fractional means with one-way or crossed robust covariance and grouped validation.
* Stress-test models under heterogeneous noise, heavy tails and omitted interactions.
* Find worked examples through the new homepage and filter the gallery by research question.

# DSMA 2.1.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25671105)

* Compare named specifications across measurement-aware candidate families, with shared folds, target checks and explicit numerical review.
* Fit occurrence and positive magnitude models for semicontinuous responses, including crossed random intercepts.
* Inspect qualification, held-out errors and simulated residuals. Run reproducible misspecification experiments.

# DSMA 2.0.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25670639)

* Use dsma_decision() for an integrated linear coefficient audit with shared validation folds, robust intervals and model agreement.
* Inspect marginal candidates, conditional diagnostics, membership concentration and sharp coefficient bounds with four standalone functions.
* Explore model influence and membership plots and export the entire audit with existing reporting tools. Existing interfaces remain available.

# DSMA 1.9.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25670067)

* Prepare editable Word and Excel tables, offline dashboards, vector and raster graphics, LaTeX tables and machine-readable results.
* Explore fixed and random effects synthesis, normal prior sensitivity, multiverse analysis and equivalence or noninferiority.
* Estimate congeneric reliability, AVE, HTMT and latent correlations for continuous indicators.

# DSMA 1.8.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25669275)

* Estimate independent and paired differences, standardized effects and TOST p-values for equivalence.
* Plot crossed random effects, fixed coefficients, prediction intervals and calibration. Compare Gaussian models on shared folds.
* Assess specification sensitivity, interval agreement, internal consistency and resource-constrained sample sizes.

# DSMA 1.7.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25666586)

* Inspect regression assumptions and influence, including robust covariance and optional ordered diagnostics.
* Compare relationships using pair-specific sample sizes and Holm adjustments.
* Explore outliers using robust distances, local density, isolation trees and random projections without automatic deletion.
* Examine response patterns, Little's test, response weights, multiple imputation pooling and bounded sensitivity.

# DSMA 1.6.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25666071)

* Combine data checks, exploration, normality and candidate distributions in reusable plot panels.
* Fit sparse crossed Gaussian, Student, gamma, binary and count models with optional random slopes and dispersion predictors.
* Examine selection sensitivity, test a zero variance component and simulate balanced study power.
* Compare native R results with independent NumPy and SciPy calculations.

# DSMA 1.5.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25656419)

* Fit intercept-only Gaussian crossed models to incomplete designs with dsma_unbalanced().
* Calculate simultaneous variance intervals that accommodate zero components using dsma_boundary().
* Inspect missing cells in the gallery and reproduce external comparisons and boundary simulations with design/unbalanced.R.
* Test backend failure handling for nonfinite outputs, convergence warnings, invalid optima and failed document conversion.

# DSMA 1.4.0

[Archived software and DOI](https://doi.org/10.5281/zenodo.25655815)

* Estimate crossed random-intercept variances with constrained REML, profile and bootstrap intervals. Inspect weak directions and approximate small-sample degrees of freedom.
* Compare outcome means with cluster multiplier intervals and locate threshold crossings and plateaus.
* Account for delayed entry in competing risks and check posterior chains using rank diagnostics, effective sizes and Monte Carlo error.
* Explore department ratings and clinical follow-up in two worked articles and an interactive decision dashboard.

# DSMA 1.3.0

[Zenodo archive for v1.3.0](https://doi.org/10.5281/zenodo.25655280)

* Estimate multi-membership covariance components and examine global shocks.
* Compare prior assumptions, choose minimax policies, audit sequentially and certify predictions with incomplete labels.
* Refit learners inside grouped validation. Add an empirical gaze application and interactive uncertainty calculator.

# DSMA 1.2.0

[Zenodo archive for v1.2.0](https://doi.org/10.5281/zenodo.25654935)

* Add two-arm event-risk identification, coherent ordinal sequences, simultaneous selective-risk certificates and identity-load intervals.
* Check the procedures against enumerated audit paths, binomial limits and direct incidence calculations.

# DSMA 1.1.0

* Add parametric and case bootstrap intervals, crossed Gaussian calibration and simulation ranks.
* Introduce Dirichlet sensitivity, sequential finite population audits, participant risk thresholds and shared-identity concentration bounds from editions 24 and 28 through 30.
* Add independent comparisons, R-devel and CRAN checks, interactive diagnostics and application articles.

# DSMA 1.0.0

* Fit crossed random slopes, Gamma hurdle models and zero-inflated Poisson or negative binomial models. Standardize response contrasts over Gaussian random effects.
* Evaluate fixed-design OLS and HC3 operating characteristics. Add an analysis manual, gallery, worked examples and coverage reporting.

# DSMA 0.9.0

* Add measurement screening, model qualification, crossed random intercepts, split diagnostics, simulation ranks and comparison target checks.

# DSMA 0.8.0

* Compose seeded analyses, inspect step failures and warnings, and export HTML, PDF, Word, JSON and optional replay bundles. Explore specification curves interactively in HTML.

# DSMA 0.7.0

* Add multiverse analysis, specification curves, equivalence tests, model averaging and identity deletion diagnostics.

# DSMA 0.6.0

* Add split conformal prediction, whole-cluster calibration, partial labels, abstention, probability diagnostics and shift comparisons.

# DSMA 0.5.0

* Add bounded missing-mean sensitivity, tipping points, IPW, Rubin pooling, interval fitting and competing-risk cumulative incidence.

# DSMA 0.4.0

* Add disjoint validation, crossed bootstrap, cluster calibration, count and survival adapters and response-scale contrasts.

# DSMA 0.3.0

* Add robust L-moments, trimmed L-moments and medcouple.
* Fit eight families with bootstrap diagnostics and cross-validation.

# DSMA 0.2.0

* Add dsma_screen() for row and cluster resampling with a bootstrap shape plot.
* Compare four moment-matched candidates using standardized quantile distances.
* Retain invalid draw counts and explicit support exclusions.

# DSMA 0.1.0

* Introduce dsma_shape() and dsma_gain() for descriptive moments and shared membership audits.
