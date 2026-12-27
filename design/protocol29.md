# Beyond Cullen–Frey comparative study

## Scope and estimands

The primary task is to retain useful marginal descriptions of a future observation from new sampling units. Within the candidate list, record inclusion of the generating family, exact singleton recovery, wrong singleton selection and list size. Outside it, record empty decisions separately from unresolved computations. An empty set can be justified under gross misspecification, but detecting one separated mixture says little about near misses. No procedure here identifies a distribution from moments alone.

The second experiment studies a known arithmetic mean difference under complete assignment. It isolates the sampling unit. It does not estimate post-selection coverage or evaluate the entire model-selection pipeline. The comparison code was committed before inspecting the results. This is an internal software study, with no external registration.

## Distribution experiment

Each of 12 tasks runs 200 trials at 72 observations (12 by 6) and 200 at 288 (24 by 12). Seeds are 2900000 + 1000 times task + trial. The four margins are a normal with mean 10 and unit variance, lognormal with log mean zero and log SD 0.55, unit-rate Gamma of shape 4, and an equal mixture of uniforms on [1,1.6] and [5,5.6]. A standard Gaussian latent variable drives the marginal quantile transform. It is independent, contains a 50% person variance component, or contains 30% person, 20% item and 50% independent variance. All realized training values must be positive for the three common candidates. The experiment does not cover structural zeros, counts, censoring or incomplete crossing.

Each trial uses the same data for every rule. The CF proxy uses the closest Euclidean point in squared skewness and Pearson kurtosis. The normal coordinate is (0,3). For u from zero to two in steps of .002, squared skewness is u(u+3)^2. Lognormal kurtosis is (1+u)^4 + 2(1+u)^3 + 3(1+u)^2 - 3. Gamma kurtosis is 3 plus 1.5 times squared skewness. The grid and scale are conventions. This measures a deterministic comparator and cannot measure how individual readers interpret the diagram.

AIC selects the largest marginal log likelihood because all three models have two parameters. Under dependence this is a working independence score. CV minimizes mean log loss across three folds per axis. The crossed layout uses up to nine intersections, excluding from training either identity in the test block. DSMA uses the version 2.8 screening defaults with 39 draws. KS must be at most .15 and the larger 5th or 95th quantile error at most .5 sample SD. Both must pass on the sample and in at least half the usable draws. At least 80% of draws must be usable. The log loss allowance is .05 per observation from the best passing family. Every tenth trial repeats the calculation with 199 draws from the same seed. This nested budget check measures agreement, not independent replication.

The supplemental CVSet comparator retains every family within .05 of minimum CV loss without screening adequacy. It was added after the R simulation code was fixed and before the pooled analysis. Rows changes both the resampling and splitting units to observations. NoStability drops the bootstrap pass-frequency requirement but retains the usable-fit safeguard. Exact and Wide set the loss allowance to zero and .10. Within each set, bits 1, 2 and 4 encode normal, lognormal and Gamma. Zero encodes empty and minus one unresolved. Record the mean of the retained models' losses on 2,048 new independent observations minus the minimum realized loss among the three fitted models. This is the expected regret of choosing uniformly within the set. It is undefined on abstention and differs from a mixture density score. Compare paired losses only on common supported trials.

## Contrast experiment

Seeds are 3900000 + 1000 times task + trial. Four independent streams supply 400 trials per design, sample size and shift. The last half of participants receive a shift of zero or 0.5. Gaussian outcomes have marginal variance one. In the crossed case the shared item contribution changes sign between arms to model a random item contrast. The remaining variance shares match the first study. The intervals use Welch's formula, an ordinary row bootstrap or the package's sampling index generator for a design bootstrap. Both percentile procedures use 199 draws, discard draws missing an arm and require 160 valid draws. We compute the two group means directly. This checks resampling without model-fitting error. Report coverage, width, exclusion of zero and positive decisions separately. Percentile intervals are approximate with few units.

## How to reproduce

Install the tagged package, then from a clean checkout run the following in a shell with R, NumPy, pandas and SciPy available.

```sh
for i in $(seq 1 12); do Rscript design/compare29.R "$i"; done
Rscript design/examples29.R
(cd study29 && python3 ../design/verify29.py)
```

The archive contains trial and contrast files by task. In selection.csv and intervals.csv each metric has a denominator and Monte Carlo standard error computed as the sample SD divided by the square root of that denominator. Paired files use DSMA minus comparator or design minus comparator on the same trials. A zero empirical SE at a boundary does not establish zero uncertainty. The report pools equally sized cells descriptively. Use the individual cells to examine heterogeneity. Independent fits use every 50th trial, including its new test sample. Python reuses the R training splits' aggregate scores for decision checks and does not regenerate the entire random process.
