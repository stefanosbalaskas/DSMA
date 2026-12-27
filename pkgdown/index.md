# DSMA

<div class="ds-hero">
<span class="ds-kicker">Distributional Diagnostics and Shared Membership Audits</span>
<p class="ds-head">Does your conclusion survive a different model?</p>
<p>Compare assumptions, account for repeated observations and check predictions on unseen people and items in R.</p>
<a class="ds-action" href="articles/workflows.html">Run a first analysis →</a>
<a class="ds-more" href="articles/gallery.html">Explore the gallery</a>
</div>

## Choose a research question

<div class="ds-grid">
<a href="articles/shape.html"><b>What shape is my data?</b><span>Inspect skewness, tails and candidate stability.</span></a>
<a href="articles/automatic.html"><b>Which models qualify?</b><span>Compare fit diagnostics on common validation folds.</span></a>
<a href="articles/population.html"><b>Will it generalize?</b><span>Predict for new people with different trajectories.</span></a>
<a href="articles/decision.html"><b>Does the effect hold?</b><span>Check practical thresholds and missing outcomes.</span></a>
<a href="articles/precision.html"><b>Who should I recruit?</b><span>Compare the value of more people and more items.</span></a>
<a href="articles/publication.html"><b>How do I share results?</b><span>Export tables, figures and an offline dashboard.</span></a>
</div>

## Check the evidence

[Compare predictions for unseen groups](articles/benchmark.html) and review numerical checks against five established R packages.

## Install in R

```r
remotes::install_github("stefanosbalaskas/DSMA@v2.3.0")
library(DSMA)
fit <- dsma_auto(mtcars, "mpg", list(base="wt", adjusted=c("wt","hp")),
                 type="continuous")
fit$tables$qualification
```

[Browse the manual](articles/manual.html) · [All functions](reference/index.html) · [Interactive report](dashboard.html)

## Cite DSMA

[Previous release 2.2.0 on Zenodo](https://doi.org/10.5281/zenodo.25671731) · [All versions](https://doi.org/10.5281/zenodo.25654934)
