# DSMA

<div class="ds-hero">
<div class="ds-intro">
<span class="ds-kicker">Distributional Diagnostics and Shared Membership Audits</span>
<p class="ds-head">Does your conclusion survive a different model?</p>
<p>Use DSMA in R to compare models, account for repeated observations and test predictions on new people and items.</p>
<div class="ds-actions">
<a class="ds-action" href="articles/first-steps.html">Get started →</a>
<a class="ds-more" href="articles/gallery.html">Explore the gallery</a>
</div>
</div>
<div class="ds-example" aria-label="Prediction benchmark" role="region">
<div class="ds-caption">ChickWeight · 50 animals</div>
<strong>Which model predicts better?</strong>
<div class="ds-choice" role="group" aria-label="Prediction error metric">
<button type="button" aria-pressed="true" data-score="RMSE">RMSE</button>
<button type="button" aria-pressed="false" data-score="MAE">MAE</button>
</div>
<div class="ds-result" aria-live="polite">
<span id="ds-unit">Reduction in RMSE vs. a straight line (g)</span>
<div class="ds-bar"><span>Curve</span><b>0.48</b><div><i style="width:13.85%"></i></div></div>
<div class="ds-bar"><span>Curve + diet</span><b>3.06</b><div><i style="width:87.32%"></i></div></div>
</div>
<a href="articles/benchmark.html">How the models were tested →</a>
</div>
</div>

<div class="ds-paths">
<a href="articles/first-steps.html">First analysis</a>
<a href="articles/workflow-map.html">Workflow finder</a>
<a href="articles/index.html">All guides by topic</a>
<a href="articles/fitted-audit.html">Audit a fitted model</a>
<a href="articles/beyond-cf.html">Beyond Cullen–Frey</a>
<a href="articles/inference26.html">Small samples</a>
<a href="articles/masked.html">Incomplete designs</a>
<a href="articles/stress.html">Simulation evidence</a>
</div>

## Rechecking earlier analyses

Version 3.0.1 corrects two calculations. Recompute standardized means and contrasts for two-part Gamma, ZIP and ZINB fits if your zero predictor included fitted group effects. Both components now start at the fixed predictor. With integration enabled, each random effect distribution enters once. With integration disabled, all group effects are zero.

For Cox deletion audits, supply the data actually used in fitting, including censored records, in fitted order. Remove omitted records first. The callback receives row positions, even when the number of events is smaller. Use a patient identifier as the cluster for multiple intervals per patient.

## Choose a research question

<div class="ds-grid">
<a href="articles/beyond-cf.html"><b>What shape is my data?</b><span>Inspect skewness, tails and candidate stability.</span></a>
<a href="articles/automatic.html"><b>Which models qualify?</b><span>Compare fit diagnostics on common validation folds.</span></a>
<a href="articles/population.html"><b>Will it generalize?</b><span>Predict for new people with different trajectories.</span></a>
<a href="articles/decision.html"><b>Does the effect hold?</b><span>Check practical thresholds and missing outcomes.</span></a>
<a href="articles/precision.html"><b>Who should I recruit?</b><span>Compare the value of more people and more items.</span></a>
<a href="articles/publication.html"><b>How do I share results?</b><span>Export tables, figures and an offline dashboard.</span></a>
</div>

## Install in R

```r
remotes::install_github("stefanosbalaskas/DSMA@v3.0.1")
library(DSMA)
audit <- dsma_beyond_cf(lme4::sleepstudy, "Reaction", effect="Days",
                        participant="Subject", from=0, to=5, B=499, seed=2801)
summary(audit)
plot(audit)
```

[Validation and limits](articles/validation30.html) · [Compare distribution screens](articles/comparison29.html) · [Empirical benchmarks](articles/benchmark.html) · [Browse the manual](articles/manual.html) · [All functions](reference/index.html) · [Interactive report](dashboard.html)

## Cite DSMA

[DSMA 3.0.0 on Zenodo](https://doi.org/10.5281/zenodo.25699426) · [All versions](https://doi.org/10.5281/zenodo.25654934)
