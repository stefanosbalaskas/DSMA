# DSMA

**Distributional Diagnostics and Shared Membership Audits** is an R package for checking whether a scientific conclusion holds across plausible models. It helps you compare distributions, account for repeated observations and test predictions on new people or items.

[![R checks](https://github.com/stefanosbalaskas/DSMA/actions/workflows/check.yaml/badge.svg)](https://github.com/stefanosbalaskas/DSMA/actions/workflows/check.yaml)
[![Documentation](https://github.com/stefanosbalaskas/DSMA/actions/workflows/site.yaml/badge.svg)](https://stefanosbalaskas.github.io/DSMA/)

[Get started](https://stefanosbalaskas.github.io/DSMA/articles/first-steps.html) · [Choose a workflow](https://stefanosbalaskas.github.io/DSMA/articles/workflow-map.html) · [Interactive gallery](https://stefanosbalaskas.github.io/DSMA/articles/gallery.html) · [Function reference](https://stefanosbalaskas.github.io/DSMA/reference/index.html) · [Latest release](https://github.com/stefanosbalaskas/DSMA/releases/latest) · [Cite DSMA](#cite-dsma)

## Install

Use R 4.1 or later. This installs the latest published GitHub release.

```r
install.packages("remotes")  # once
remotes::install_github("stefanosbalaskas/DSMA@*release")
```

## Beyond Cullen–Frey in one example

**Did average reaction time increase by more than 50 milliseconds?** In `lme4::sleepstudy`, the same people performed a task on successive days. Compare day 5 with day 0 across four models, resampling whole participants to keep each person's observations together.

[![Mean increases of 46.80 to 52.34 ms. All four pointwise 95% bootstrap intervals are above zero and include 50 ms.](design/reaction-time.svg)](https://stefanosbalaskas.github.io/DSMA/articles/beyond-cf.html)

All four models support an increase. **Whether it exceeds 50 ms remains uncertain.** The threshold is illustrative. Choose a meaningful threshold for your study before examining the estimates.

```r
library(DSMA)

audit <- dsma_beyond_cf(
  lme4::sleepstudy, outcome = "Reaction", effect = "Days",
  participant = "Subject", from = 0, to = 5,
  margin = 50, B = 499, seed = 2801
)

audit$tables$effects
plot(audit)
```

[Walk through the analysis](https://stefanosbalaskas.github.io/DSMA/articles/beyond-cf.html) to see how pooled shape, held-out predictions and the estimated change answer different questions.

## Choose a workflow

| Research question | Where to start |
| --- | --- |
| Which distributions are plausible? | [Shape and candidate stability](https://stefanosbalaskas.github.io/DSMA/articles/candidate-evidence.html) |
| Do a few observations drive the result? | [Fitted models](https://stefanosbalaskas.github.io/DSMA/articles/fitted-audit.html) · [Deletion sensitivity](https://stefanosbalaskas.github.io/DSMA/articles/deletion.html) |
| Will predictions hold for new people or items? | [Grouped validation](https://stefanosbalaskas.github.io/DSMA/articles/repeated-workflow.html) · [Prediction benchmarks](https://stefanosbalaskas.github.io/DSMA/articles/benchmark.html) |
| What if participants see only some items? | [Incomplete designs](https://stefanosbalaskas.github.io/DSMA/articles/masked.html) · [Small samples](https://stefanosbalaskas.github.io/DSMA/articles/inference26.html) |
| Could missing outcomes change the conclusion? | [Missingness](https://stefanosbalaskas.github.io/DSMA/articles/missing.html) · [Decision audit](https://stefanosbalaskas.github.io/DSMA/articles/decision.html) |
| How can I share the analysis? | [Export tables and plots](https://stefanosbalaskas.github.io/DSMA/articles/publication.html) · [Example dashboard](https://stefanosbalaskas.github.io/DSMA/dashboard.html) |

**What does shared membership mean?** In an eye-tracking study, two trials may involve the same participant, the same image, or both. These shared identities can affect uncertainty. Decide whether each trial or each person should carry equal weight and which identities should be held out for prediction.

## Evidence and limitations

A distribution screen can return several candidates or none. Check model assumptions, convergence and prediction errors before interpreting a contrast. The [validation studies](https://stefanosbalaskas.github.io/DSMA/articles/validation30.html) compare screening rules at matched shortlist sizes and describe where the evidence is limited.

[Explore Proposition 3 with eye-tracking data](https://stefanosbalaskas.github.io/DSMA/articles/optimal.html) and compare four population mean intervals.

## Plan a crossed study

[Explore the precision frontier](https://stefanosbalaskas.github.io/DSMA/articles/optimal.html#precision-frontier) for a fixed, connected regular assignment. Before inspecting outcomes, choose how much expected squared half-width you can trade at a pure factor law for better precision under residual noise.

```r
mask <- outer(1:8, 1:8, function(i, j) (j - i) %% 8 < 3)
dsma_risk_frontier(mask)
```

In this design a 1% cap saves 28.69% of residual expected squared half-width against the full additive projection. The Gaussian guarantee concerns a common mean. It does not cover outcome-driven selection.


## Cite DSMA

Run `citation("DSMA")` for installed-version metadata. [Archived v3.1.0](https://doi.org/10.5281/zenodo.25769743) remains available for earlier analyses.

[DSMA 3.2.0 on Zenodo](https://doi.org/10.5281/zenodo.25896247) · [All versions](https://doi.org/10.5281/zenodo.25654934)

To reproduce this release, use `remotes::install_github("stefanosbalaskas/DSMA@v3.2.0")`. When reporting your own analysis, record `packageVersion("DSMA")` and cite the version you used.

[Analysis manual](https://stefanosbalaskas.github.io/DSMA/articles/manual.html) · [Research methods](design/) · [Report an issue](https://github.com/stefanosbalaskas/DSMA/issues) · [GPL-3 license](https://www.gnu.org/licenses/gpl-3.0.html)
