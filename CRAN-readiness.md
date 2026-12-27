# DSMA 2.4.0 submission preparation

Run the [R matrix](.github/workflows/check.yaml) on the candidate commit. The Linux job builds the source, inspects its size, metadata and contents, checks the active CRAN index and runs R CMD check --as-cran including PDF and HTML checks. Windows R-devel also runs --as-cran --no-manual. Inspect every NOTE and both logs. The New submission message is expected for an initial application. Release checks cover macOS, Windows and Linux.

The submission file is the checked DSMA_2.4.0.tar.gz. Keep GitHub-only articles, large simulations and performance benchmarks outside the installable source. The validation evidence includes the seed, software environment and all simulation cells. Benchmarks include the size of the returned object and wall time, not peak resident memory.

Before submitting, recheck [policy](https://cran.r-project.org/web/packages/policies.html) and the [submission checklist](https://cran.r-project.org/web/packages/submission_checklist.html), review active and archived name conflicts, licensing and contributor attribution, and confirm the maintainer can receive the confirmation email. The index snapshot cannot reserve a name. Submit only after explicit maintainer approval. No CRAN submission is made by CI.
