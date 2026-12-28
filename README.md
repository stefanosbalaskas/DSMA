# DSMA

## DSMA 3.0.1

Version 3.0.1 corrects two calculations. Recompute standardized means and contrasts for two-part Gamma, ZIP and ZINB fits if your zero predictor included fitted group effects. Both components now start at the fixed predictor. With integration enabled, each random effect distribution enters once. With integration disabled, all group effects are zero.

For Cox deletion audits, supply the data actually used in fitting, including censored records, in fitted order. Remove omitted records first. The callback receives row positions, even when the number of events is smaller. Use a patient identifier as the cluster for multiple intervals per patient.

[Validation and limitations](https://stefanosbalaskas.github.io/DSMA/articles/validation30.html) · [Study protocol](design/protocol30.md)

The 149 exports and statistical defaults are unchanged from 2.9. Choose the estimand and resampling units before screening. A shortlist is descriptive and an empty set is a reason to investigate model assumptions.

[Comparative validation](https://stefanosbalaskas.github.io/DSMA/articles/comparison29.html) · [Study design](design/protocol29.md)

[Explore Beyond Cullen–Frey](https://stefanosbalaskas.github.io/DSMA/reference/dsma_beyond_cf.html)

[Audit a fitted model](https://stefanosbalaskas.github.io/DSMA/articles/fitted-audit.html) · [Study deletion sensitivity](https://stefanosbalaskas.github.io/DSMA/articles/deletion.html)

[Compare small-sample inference](https://stefanosbalaskas.github.io/DSMA/articles/inference26.html)

[Small samples and incomplete designs](https://stefanosbalaskas.github.io/DSMA/articles/masked.html)

[Start your first analysis](https://stefanosbalaskas.github.io/DSMA/articles/first-steps.html) · [Choose a workflow](https://stefanosbalaskas.github.io/DSMA/articles/workflow-map.html) · [Inspect simulation evidence](https://stefanosbalaskas.github.io/DSMA/articles/stress.html)

[Benchmark predictions on unseen groups](https://stefanosbalaskas.github.io/DSMA/articles/benchmark.html) and inspect comparisons with established R packages.

[Predict for new groups](https://stefanosbalaskas.github.io/DSMA/articles/population.html) with random slopes, integrated means and fractional response models.

[Qualify candidate models](https://stefanosbalaskas.github.io/DSMA/articles/automatic.html) across measurement types and predictor sets. Review failed fits, shared validation folds and simulation residuals before ranking predictions.

[Run an integrated decision audit](https://stefanosbalaskas.github.io/DSMA/articles/decision.html) to compare the same effect across models, separate participants and stimuli in validation, and assess missing outcomes.

[Prepare a publication bundle](https://stefanosbalaskas.github.io/DSMA/articles/publication.html) or open the [interactive evidence dashboard](https://stefanosbalaskas.github.io/DSMA/dashboard.html).

[Compare effects, validate predictions and plan a study](https://stefanosbalaskas.github.io/DSMA/articles/decisions18.html). Explore the [model dashboard](https://stefanosbalaskas.github.io/DSMA/articles/gallery.html) to see how prediction errors change across candidate models.

[Diagnose regression assumptions, influential cases and missing outcomes](https://stefanosbalaskas.github.io/DSMA/articles/diagnostics.html). Trace flagged rows to the original data and compare observed, weighted and imputed means.

Start with the [workflow guide](https://stefanosbalaskas.github.io/DSMA/articles/workflows.html). Inspect distribution panels, fit sparse crossed models, evaluate missing outcomes and plan sample sizes.

Estimate crossed effects when observations are missing and examine variance intervals that allow zero. Read the [incomplete design guide](https://stefanosbalaskas.github.io/DSMA/articles/incomplete.html).

How much precision comes from sampling more people, and how much from adding more items? Compare [crossed variance intervals](https://stefanosbalaskas.github.io/DSMA/articles/precision.html), study [competing events](https://stefanosbalaskas.github.io/DSMA/articles/events.html) or vary the decision threshold in the [gallery](https://stefanosbalaskas.github.io/DSMA/articles/gallery.html).

Install the tagged source.

```r
remotes::install_github("stefanosbalaskas/DSMA@v3.0.1")
```

### Previous release and archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25699426.svg)](https://doi.org/10.5281/zenodo.25699426)

[Official release](https://github.com/stefanosbalaskas/DSMA/releases/tag/v3.0.0) · [Archived source](https://zenodo.org/records/25699426) · [Reference manual](https://github.com/stefanosbalaskas/DSMA/releases/download/v3.0.0/DSMA-manual.pdf)

[Shared-item inference](https://stefanosbalaskas.github.io/DSMA/articles/membership.html) · [Decision analysis](https://stefanosbalaskas.github.io/DSMA/articles/policies.html) · [Nested gaze validation](https://stefanosbalaskas.github.io/DSMA/articles/gaze.html)

Compare random effects shared by both items, evaluate uncertainty about missing outcomes and measure performance after model selection.

## Cite version 3.0.0

Balaskas, S. (2026). *DSMA: Distributional Diagnostics and Shared Membership Audits* (Version 3.0.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25699426](https://doi.org/10.5281/zenodo.25699426)

Use the version DOI above to reproduce this release. The [all-versions DOI](https://doi.org/10.5281/zenodo.25654934) follows the software across releases.

## New in 1.1.0

[Refit standardized contrasts](https://stefanosbalaskas.github.io/DSMA/articles/refitting.html) or explore [risk and identification](https://stefanosbalaskas.github.io/DSMA/articles/records.html).
[Worked applications](https://stefanosbalaskas.github.io/DSMA/articles/applications.html) use eye movements, physiological measurements and behavioural responses.

[Analysis manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) · [Plot gallery](https://stefanosbalaskas.github.io/DSMA/articles/gallery.html) · [Calibration study](https://stefanosbalaskas.github.io/DSMA/articles/calibration-study.html)

## Hierarchical contrasts in 1.0.0

```r
library(DSMA)
m <- dsma_hierarchical(lme4::sleepstudy, "Reaction", "Days",
  person = "Subject", slopes = list(Subject = "Days"), family = "gaussian")
m$table
dsma_standardize(m, "Days", 0, 5)
```

Check convergence and the design before interpreting a contrast. The contrast is a point estimate.

[![R checks](https://github.com/stefanosbalaskas/DSMA/actions/workflows/check.yaml/badge.svg)](https://github.com/stefanosbalaskas/DSMA/actions/workflows/check.yaml)

**How much does a result depend on who contributed the observations?** DSMA describes empirical shape and audits paired differences in prediction loss when people or items recur. [Build a reproducible audit](https://stefanosbalaskas.github.io/DSMA/articles/audit.html) with the reporting tools in v0.8.0.

## Install from GitHub

```r
install.packages("remotes")
remotes::install_github("stefanosbalaskas/DSMA")
```

## Explore a distribution

```r
library(DSMA)
s <- dsma_shape(faithful$eruptions)
s
plot(s)
```

The graph locates the sample using squared skewness and Pearson kurtosis. Inspect the histogram alongside it. Different distributions can occupy the same point.

## Compare predictions on repeated observations

```r
d <- datasets::CO2
g <- abs(d$uptake - 20) - abs(d$uptake - 30)
dsma_gain(g, d$Plant, d$conc, target = "person")
```

Positive gain favors the second prediction. Here plants play the role of people and concentrations play the role of items. The two fixed values illustrate the calculation. Concentrations are controlled settings, so a random-item interpretation needs additional justification.

## Interpret the result

Choose row weighting for a typical recorded measurement or person weighting for a typical observed contributor. Shared identities can change the uncertainty even when the estimate stays fixed. A negative variance estimate signals an invalid interval. Positive variance alone does not establish coverage. Training variability, missing outcomes and causal identification lie outside this calculation.

See the [research inventory](https://github.com/stefanosbalaskas/DSMA/tree/main/design) for methods, evidence and limitations. Report reproducible problems using the issue tracker.

## Assess candidate stability in v0.2.0

```r
a <- dsma_screen(faithful$eruptions, B = 499, seed = 2026)
a$candidates
plot(a)
```

Smaller distances mean closer agreement across 19 quantiles. First-place shares describe resampling stability within the specified candidates. All candidates can fit poorly. Supply an independent grouping variable with `cluster` when whole groups should be resampled.

[Worked examples and reference](https://stefanosbalaskas.github.io/DSMA/)

## Qualify fitted candidates in v0.3.0

```r
dsma_robust(faithful$eruptions)
fit <- dsma_fit(faithful$eruptions, B = 199, seed = 41)
fit$table
plot(fit, "weibull")
dsma_fit(warpbreaks$breaks, type = "count")$table
```

These marginal diagnostics assume independent observations. See the [worked example](https://stefanosbalaskas.github.io/DSMA/articles/qualification.html) for limitations and reporting.

## Design-aware validation in v0.4.0

See the [design guide](https://stefanosbalaskas.github.io/DSMA/articles/design.html) for disjoint validation, clustered calibration, product reweighting, hurdle and zero-inflated counts, censored times and model sensitivity.

## Missing observations and event times in v0.5.0

[Worked guide](https://stefanosbalaskas.github.io/DSMA/articles/missing.html) covering bounded means, inverse weighting, external imputations, censoring and competing causes.

```r
a <- with(airquality, dsma_missing(Ozone, c(0,250), Month,
                                   delta = -50:100, threshold = 45))
plot(a)
a$tipping_delta
```

The support and cutoff are illustrative assumptions.

## Predictive validation in v0.6.0

[Prediction guide](https://stefanosbalaskas.github.io/DSMA/articles/predict.html) with held-out iris classification and repeated plant measurements.

```r
a <- dsma_conformal(1:20, rep(10,20), c(8,9))
dsma_evaluate(a, c(7,15))
```

Use predictions from an independently trained model and preserve disjoint calibration and test units.

## Scientific robustness in v0.7.0

[Compare specifications](https://stefanosbalaskas.github.io/DSMA/articles/robustness.html) with dsma_multiverse() and dsma_robustness(). Use dsma_tost() for equivalence and dsma_influence() for refitted deletion analyses. Keep distinct scientific targets in separate tables.

## Audit reports

```r
a <- dsma_audit(faithful, "eruptions")
a$register
dsma_report(a, tempfile())
```

Review all tables before sharing. Replay bundles include the original data. Word export requires Pandoc.

## Model qualification in v0.9.0

[Work through measurement, mixed models and validation](https://stefanosbalaskas.github.io/DSMA/articles/qualification-models.html). Run `dsma_qualify(mtcars, "mpg", "wt", type="continuous")` and inspect `$table` before comparing predictions.
