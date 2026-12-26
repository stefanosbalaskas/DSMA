# Release checks for DSMA 1.4.0

The GitHub Actions matrix builds and checks release R on Linux, macOS and Windows and R-devel on Windows. The separate Linux job runs R CMD check --as-cran with LaTeX, qpdf and HTML Tidy. Its log and PDF manual are retained in the cran artifact. Review incoming checks including the expected new-submission note before submitting. Passing these checks does not imply CRAN acceptance.

The validation job requires measured line coverage above 99 percent and compares numerical results with emmeans, marginaleffects and DHARMa. The inference suite also checks lme4, survival and a separate matrix calculation for the multiplier maximum. See design/parity.R and tests/stable.R. The pkgdown build executes the articles and tests the recruitment, shock and decision controls before deployment.

Before submitting, confirm author details, release name availability and [current CRAN policy](https://cran.r-project.org/web/packages/policies.html). Zenodo metadata is provided separately. Only cite a DOI after checking the exact archived version.
