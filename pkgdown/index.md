# DSMA

<div class="ds-hero">
<div class="ds-intro">
<span class="ds-kicker">Distributional Diagnostics and Shared Membership Audits</span>
<p class="ds-head">Does your conclusion survive a different model?</p>
<p>Compare plausible models in R, account for repeated observations and test predictions on new people or items.</p>
<div class="ds-actions">
<a class="ds-action" href="#install-in-r">Install in R</a>
<a class="ds-more" href="articles/first-steps.html">Run a first analysis →</a>
</div>
</div>
<div class="ds-example" aria-label="Prediction benchmark" role="region">
<div class="ds-caption">ChickWeight · 50 chicks · 5 folds</div>
<strong>Which model predicts a new chick’s weight?</strong>
<div class="ds-choice" role="group" aria-label="Prediction error metric">
<button type="button" aria-pressed="true" data-score="RMSE">RMSE</button>
<button type="button" aria-pressed="false" data-score="MAE">MAE</button>
</div>
<div class="ds-result" aria-live="polite">
<span id="ds-unit">Reduction in RMSE vs. a straight line (g)</span>
<div class="ds-bar"><span>Curve</span><b>0.48</b><div><i style="width:13.85%"></i></div></div>
<div class="ds-bar"><span>Curve + diet</span><b>3.06</b><div><i style="width:87.32%"></i></div></div>
</div>
<p>Longer bars mean less error. Switch the metric to see why the preferred model changes.</p>
<a href="articles/benchmark.html">How the models were tested →</a>
</div>
</div>

## Choose a research question

<div class="ds-grid">
<a href="articles/beyond-cf.html"><b>Does the model change the answer?</b><span>Follow one effect from a Cullen–Frey plot to a comparison of four models.</span></a>
<a href="articles/fitted-audit.html"><b>Can I trust this fit?</b><span>Check residuals, convergence and the influence of individual cases.</span></a>
<a href="articles/repeated-workflow.html"><b>Will predictions generalize?</b><span>Hold out entire participants or items when testing a prediction.</span></a>
<a href="articles/missing.html"><b>What if outcomes are missing?</b><span>Vary assumptions about unobserved values and look for a change in the conclusion.</span></a>
<a href="articles/precision.html"><b>More people or more items?</b><span>Compare how each design choice affects precision.</span></a>
<a href="articles/publication.html"><b>How do I share results?</b><span>Export tables, figures and a dashboard that works offline.</span></a>
</div>

## Eye tracking with repeated observations

[Compare four intervals for fixation duration](articles/optimal.html) across eight participants and eight advertisements. Inspect the assignment geometry and the numerical optimality bound.

## Plan a crossed study

[Explore the precision frontier](https://stefanosbalaskas.github.io/DSMA/articles/optimal.html#precision-frontier) for a fixed, connected regular assignment. Before inspecting outcomes, choose how much expected squared half-width you can trade at a pure factor law for better precision under residual noise.

```r
mask <- outer(1:8, 1:8, function(i, j) (j - i) %% 8 < 3)
dsma_risk_frontier(mask)
```

In this design a 1% cap saves 28.69% of residual expected squared half-width against the full additive projection. The Gaussian guarantee concerns a common mean. It does not cover outcome-driven selection.


## Install in R

Use R 4.1 or later. These commands install the [latest published release](https://github.com/stefanosbalaskas/DSMA/releases/latest).

```r
install.packages("remotes")  # once
remotes::install_github("stefanosbalaskas/DSMA@*release")
```

## Try Beyond Cullen–Frey

Did mean reaction time increase by more than 50 milliseconds between day 0 and day 5? The same people contributed repeated observations. Resample whole participants and compare the same change across four models.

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

All four pointwise 95% intervals lie above zero and include 50 ms. The models agree on an increase. Whether it exceeds this illustrative threshold remains uncertain. [See the estimates and plots](articles/beyond-cf.html).

## Explore the evidence

<div class="ds-paths">
<a href="articles/gallery.html">Interactive gallery</a>
<a href="articles/validation30.html">Validation and limits</a>
<a href="articles/comparison29.html">Distribution screening</a>
<a href="articles/inference26.html">Small samples</a>
<a href="articles/masked.html">Incomplete designs</a>
<a href="articles/manual.html">Analysis manual</a>
<a href="dashboard.html">Example dashboard</a>
</div>

## Release and citation

**Using earlier results?** Recheck affected two-part Gamma, ZIP and ZINB standardized estimates and Cox deletion audits. [Read the corrections](news/index.html).

[Version 3.2.0 DOI](https://doi.org/10.5281/zenodo.25896247) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25654934) · [Release files](https://github.com/stefanosbalaskas/DSMA/releases/latest)
