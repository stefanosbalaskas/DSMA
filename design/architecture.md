# DSMA v0.1.0 | Architecture and evidence decisions

## Release boundary
The first release answers two questions. What shape do the recorded values exhibit? How does the estimated gain from a fixed predictor depend on the weighting and repeated identities? These questions can be answered independently. No shape statistic authorizes a model or an inferential claim. Native R with stats and graphics keeps the core installable without Python.

| Layer | Contract | Failure policy |
|---|---|---|
| Input | Finite vectors from a single declared analysis set. Caller aligns observations, units and direction before calling. | Reject missing values. Never silently omit a trial. |
| Shape | Empirical standardized third and fourth central moments, type 7 Bowley skewness. Plot squared skewness against Pearson kurtosis. | Reject constants. Flag zero IQR. Preserve skew direction in result. |
| Design | Person IDs separate from one shared item vocabulary across positions. One or two distinct items per observation. | Reject blank IDs, identical paired items, insufficient identities. |
| Target | Compare two fixed predictors on the same records. Row weight 1/n or person weight 1/(P n_p). | Changing weights changes the target. Never pool estimates across targets. |
| Variance | Center weighted scores u_i=w_i(d_i−mean_w). Sum squared grouped scores over single identities, subtract pairs, add triples. | Preserve negative values and flag zero. No automatic confidence decision. |
| Reporting | Named list for downstream tables and S3 plot for shape. | Show weighting, sample sizes and status alongside results. |

Shared identities count once regardless of position. Disjoint observations must have zero covariance for the overlap argument. The estimated mean can induce bias. A common session shock, few influential identities or product interactions can invalidate normal approximations. The v30 mixed scenario reached 93.4% coverage and the common shock scenario 59.1% at 30 participants and 40 images (p. 6). No universal coverage claim follows.

## Attribution and qualification
| Lineage and pages in complete PDF | Assessment | Decision |
|---|---|---|
| Pooled foundations 136–180, v5–8 | Existing moments, L moments, refitting, calibration and scoring. DSMA contributions include the candidate-set benchmarks and the way design and estimands are checked together. | Describe only. Recover v7–8 code before parity claims. |
| v9–11 | Conditional rotations, crossing, RMST and bounded latency have precedents. The specific simulation designs and comparison protocols are research products. | Preserve as benchmarks. |
| v12–20 | Interval censoring, competing risks, data augmentation and covariance priors are established. The integrated gaze loss model and paired stress tests are possible applied contributions. | Require likelihood, recovery, convergence and transport tests separately. |
| v21–24 | Posterior engine comparisons and joint prior/selection analyses are documented. | Recovered outputs cannot establish source parity. |
| v25–29 | Partial identification, confidence sequences and conformal prediction have precedents. Coherent fixation paths, selective actions and audit designs merit focused comparison. | Defer pending checks of observability, exchangeability and stopping rules. |
| v30 pp. 2–12 | Strongest implementation candidate is a participant plus two interchangeable items with sparse inclusion–exclusion and explicit diagnostics. Multiway and dyadic covariance and product weighting predate DSMA. | Experimental paired mean only. Test position invariance against dense reference. |
| v30 pp. 13–14 | Weighted color bound uses known concentration tools. Optimization of class weights is a candidate derivation. | Review priority and proof assumptions separately. A covariance restriction alone is insufficient. |

No priority claim is established. Compare Cameron, Gelbach & Miller (2011) doi:10.1198/jbes.2010.07136, Aronow et al. (2015) doi:10.1093/pan/mpv018, Owen & Eckles (2012) doi:10.1214/12-AOAS547 and Janson (2004) doi:10.1002/rsa.20008 before claiming a new estimator. For verification details see v30 pp. 15–22.

## R ecosystem and integration
| CRAN package | Benchmark or later adapter |
|---|---|
| [fitdistrplus](https://cran.r-project.org/package=fitdistrplus) | Compare descdist under matched empirical moment conventions. Fitting stays external. |
| [lmom](https://cran.r-project.org/package=lmom) | Future L moment ratios. |
| [robustbase](https://cran.r-project.org/package=robustbase) | Medcouple as a separate robust summary. It differs from Bowley. |
| [sandwich](https://cran.r-project.org/package=sandwich) | Compare intercept-only equal-row results for one item per row with vcovCL, HC0, cadjust FALSE, fix FALSE. |
| [multiwayvcov](https://cran.r-project.org/package=multiwayvcov) | Secondary ordinary crossed benchmark. Treating positions separately misses cross-position overlap. |
| [rsample](https://cran.r-project.org/package=rsample) | Group resampling. Explicitly verify disjoint people and all item positions for crossed transfer. |
| [DHARMa](https://cran.r-project.org/package=DHARMa) | Later conditional residual checks on supported fitted objects. |
| [multiverse](https://cran.r-project.org/package=multiverse) | Later specification analysis grouped by estimand. |

## Evidence register and reproducibility
editions.csv maps 30 editions. pages.csv maps the physical PDF sequence, with the early material pooled in the v10 body. Page locators are abbreviated extraction aids. archives.csv records one selected copy per recovered package. sources.csv includes repeated historical files, so deduplicate by SHA-256. Static parsing checks syntax only. Separate large trace companions, nested ZIPs and report code excerpts are outside the top-level source count. The v25 PACKAGE_SCOPE.txt documents the historical gaps.

Run python design/verify.py from the project root with the listed ZIPs in data/ using Python 3. It overwrites the three generated CSV registers. The script checks the v30 ZIP digest, parses Python files without running them and recomputes eight fixed-score summaries from gain1. checks.csv contains approximate normal intervals with no small-sample adjustment. Eye scores measure log-loss improvement and movie scores measure squared-error improvement. Compare row values with p.16 and movie targets with p.17. Equal-person eye results extend the displayed comparison. No refits, raw-data reconstruction, trace validation or full simulation reruns were performed.

## Release tests still required
1. Run the supplied 160 dense covariance comparisons, weighting and shape checks on Linux, macOS and Windows. Require clean R CMD check and inspect all notes.
2. Add unequal-weight dense comparisons, position swaps, duplicate pairs, negative estimates, invalid IDs, extreme numeric ranges, tied samples and scale/translation invariance. Compare all eight archived targets in R within 1e-10 absolute error. Test the ordinary two-way reduction independently.
3. Before release add leverage summaries, reproducibility metadata, user-facing warnings for unstable designs and a worked example with redistribution permission. Confirm package name, authorship, license and version. Keep research archives outside the installed package.
4. Future adapters should record row IDs, prediction regime, outcome scale, marginalization, target weights, missingness and training scope. Compare only like targets. For example, convert Gamma and lognormal predictions to the same arithmetic mean before computing condition differences. Show effect estimates against a prespecified scientific threshold. Keep changed targets in separate panels. Defer automated verdicts, mixed-model fitting, survival, missingness bounds and conformal inference.

## Implementation update

Run python design/parity.py from the repository root to regenerate the independent dense equal-person fixtures. tests/check.R compares 40 such designs plus 160 equal-row designs. The release checklist above records the original development plan. Current automated results are in GitHub Actions. The historical empirical checks require the separate private archives.
