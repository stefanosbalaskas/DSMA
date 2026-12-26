# DSMA 1.0.0 submission assessment

Release checks cover native builds, documentation, examples and regression tests on three operating systems. Linux also records line coverage and the seeded calibration study. The release tag includes the pkgdown articles and archival metadata. The R source tarball excludes website sources.

## Outstanding before submission

* Run R CMD check --as-cran with current R-devel and a working LaTeX toolchain, then inspect incoming feasibility, spelling, timings, URLs and manual output. The release matrix uses --no-manual.
* Confirm maintainer contact, author roles and third-party attribution with the maintainer. Check current name availability and repository policy.
* Review dependency availability, particularly compiled glmmTMB and lme4 dependencies. Review Markdown articles for eventual conversion to installed vignettes.
* Verify Zenodo ingestion and assigned DOI separately. Metadata files do not establish a deposit.

[CRAN policies](https://cran.r-project.org/web/packages/policies.html)
