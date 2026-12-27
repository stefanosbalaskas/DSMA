# Three manuscripts from DSMA

Stefanos Balaskas · Evidence allocation for version 2.9.0 · Working plan

## 1. Beyond Cullen–Frey: An Uncertainty-Aware and Dependence-Sensitive Framework for Distributional Assessment

**Question.** How much ambiguity must be retained to reduce unsupported single-family decisions when people or stimuli recur?

**Formal target.** For a future observation from new sampling units, compare the marginal log score of competing families on the same measurement scale. A separate response contrast averages differences in fitted means over one common adjustment distribution. Treat model retention as a set-valued decision. An empty set records failure of an adequacy screen and an unresolved state records missing evidence. Neither supplies a confidence set.

**Theory to develop.** Start with the map from a distribution to squared standardized skewness and Pearson kurtosis. A standard normal and a symmetric three-point distribution with masses 1/6, 2/3 and 1/6 at minus square root of three, zero and plus square root of three share coordinates (0,3). Smoothing the three-point variable by adding independent Gaussian noise and rescaling preserves both coordinates. Its fourth cumulant is zero and cumulants add under independence. Its characteristic function differs from the Gaussian one. This gives a continuous counterexample even when population moments are known. Dependence creates a second problem. With m exchangeable groups of q observations and common within-group correlation rho, the sample mean has variance sigma squared times [1 + (q-1)rho] divided by mq. Shape estimates require their own influence functions and cannot simply inherit this multiplier.

**Evidence.** Own the family-screen comparison, component removals, paired Monte Carlo errors, tail diagnostics, out-of-list examples and contrast sensitivity from the complete designs. Present the signed shape and L-moment panels as diagnostics. No current trial establishes a causal advantage of displaying those panels. Include one empirical figure contrasting the pooled model screen with the day-five mean contrast. Reserve performance measurements and code listings for Paper 2.

**Reading the findings.** In 3,600 in-list trials, AIC led exact singleton recovery (78.03%). The CV shortlist retained the truth more often than DSMA (97.83% versus 93.36%). DSMA kept fewer alternatives and identified the separated mixture in all 1,200 cases, including after removing the stability pass criterion. The evidence supports an explicit trade-off and a warning about forcing a family under severe misspecification. The resampling benefit is clearest in the separate contrast study. Clustered percentile intervals still undercovered. See the [complete comparison](https://stefanosbalaskas.github.io/DSMA/articles/comparison29.html).

**Before submission.** Specify the cost of retaining alternatives and abstaining, quantify paired uncertainty for prespecified headline contrasts, test decision thresholds on additional unseen mechanisms, and compare with a set-valued baseline using a matched retention budget. Document where a reader of a visual chart could reasonably disagree with the automated proxy. Check prior work on model confidence sets, resampling, multiverse analysis and distribution fitting before claiming novelty.

## 2. DSMA: Distributional Diagnostics and Shared Membership Audits in R

**Question.** Can a researcher preserve the target, sampling design, fit failures and verification trail through an executable R workflow?

**Evidence.** Own the package object structure, validation contracts, external package agreement, R and Python computational checks, installation, reporting, timings, tests and reproducible scripts. Use a short application to teach the API. Point to Paper 1 for the comparative selection study and to Paper 3 for inferential calibration. The [software draft](software-paper.md) is the starting manuscript.

**Before submission.** Independently reproduce a clean installation, document memory use and scaling on more than one machine, check each supported adapter and citation, and run a reader exercise with an unfamiliar dataset. Distinguish tests that refit models from checks on shared fixtures.

## 3. Small-Sample Inference under Incomplete Crossed Designs: Calibration, Variance Boundaries and Statistical Failure

**Question.** When does preserving all observations harm inference relative to an independent subset, and what precision is lost by discarding overlaps?

**Evidence.** Own the fixed incomplete assignment masks, boundary estimates, graph matchings, likelihood comparisons and studentized refits in versions 2.4–2.7. Reconcile all estimands and denominators before comparing methods. Report unusable original fits, singular fits and failed refits separately. For any interval procedure report both conditional coverage among usable fits and the unconditional probability of returning an interval that covers. Use the [technical evidence archive](inference-evidence.md) to trace preliminary estimates.

**Before submission.** Increase outer simulation counts for the key slope and boundary scenarios. One hundred trials give roughly 2.2 percentage points of Monte Carlo error at 95% coverage. About 1,900 independent trials per cell target 0.5 percentage points. Report uncertainty for paired differences, test informative assignment separately and identify when matching changes the population represented.

## Publication boundary

Keep one shared repository with three distinct analysis manifests. Identify the shared software and datasets in every submission, cite companion work according to its actual status, disclose overlap to editors and give each numerical table one primary manuscript. The software article can link to validation outputs without repeating the methods papers' tables. No journal submission or acceptance is implied.

## Starting points for the literature review

The [fitdistrplus paper](https://doi.org/10.18637/jss.v064.i04) supplies a distribution-fitting reference for the software comparison. The [Model Confidence Set](https://doi.org/10.3982/ECTA5771) provides a formal benchmark for discussing uncertainty about predictive rankings. The DSMA set is produced by user-specified tolerances and has no corresponding confidence level. The [pigeonhole bootstrap](https://doi.org/10.1214/07-AOAS122) provides a starting point for the crossed resampling argument. A research contribution must explain what the integrated decision rule adds beyond each existing component.
