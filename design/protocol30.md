# DSMA 3.0.0 validation protocol and analysis specification

This internal follow-up extends the [initial comparison](protocol29.md). The design and analysis scripts were fixed before pooling the new outcomes. They were developed with knowledge of the earlier experiment. Results provide operating characteristics within the grid and carry no general confidence-set or optimality guarantee.

## Marginal distribution experiment

Use six margins, three Gaussian dependence structures and two sample sizes (12 by 6 and 24 by 12). Each of the 36 cells has 150 trials with 99 bootstrap draws and three validation folds per axis. The first 450 indices of each task use the smaller sample size. Modes 1 through 3 cycle through independent rows, a participant effect accounting for .50 of latent variance, and crossed participant and item effects accounting for .30 and .20 respectively. Seeds are 3400000 + 10000 times task + trial.

The standard Gaussian latent variable Z yields these outcomes in task order.

1. 10 + Z
2. exp(.35 Z)
3. A unit-rate Gamma of shape nine via the probability transform
4. exp(.35 Z + .9 H), with independent Bernoulli H of probability .03
5. A unit-scale Weibull of shape two via the probability transform
6. exp(.35 Z + .35 H), with independent Bernoulli H of probability .50

All three fitted families have two parameters. We compare normal, lognormal and Gamma working densities. Training values must be positive for the complete comparison. The first three mechanisms have an in-list truth. The last three are out of list. A weak departure need not warrant rejection of a useful approximation. In particular, do not interpret a nonempty result as proof of correct specification.

Apply the existing support, validity, KS, quantile and bootstrap pass rules. Compare held-out log-loss gaps .02, .05 and .10, the minimum AIC, and the .05 CV shortlist. A matched control takes exactly the same number of families as the default decision on each sample, including empty sets, selecting by CV loss alone. This is a conditional comparison of membership. It depends on DSMA for its list size. We also evaluate a cost of 0.5 for abstention or, for a nonempty decision, an indicator of excluding the true family plus a cost per extra model of .05, .25 or .50. Costs are illustrative. No default was tuned on the results.

Test regret uses 2,048 independent future observations per trial and the mean of the chosen models' individual negative log scores minus the lowest candidate test loss. It is missing on abstention. Scores are finite test-sample comparisons. A Gaussian generating distribution permits negative observations outside the support of two candidates, so population log loss need not be finite. Report denominators alongside conditional contrasts. The paired file subtracts comparator performance from the default on common usable observations. An equally weighted contrast over J cells has Monte Carlo SE equal to the square root of the sum of squared cell SEs divided by J. All raw measurements, thresholds and sampling identifiers are in the scripts and CSV files.

## Informative assignment

For each of 3,000 independent complete 12 by 8 arrays, add independent standard normal participant, item and residual terms. Apply the same uniform random variates to response-independent inclusion with log odds −.5 and informative inclusion with log odds −.5 + .75 times the response. Compare the observed mean and means on greedy and maximum disjoint assignments with the realized full-array mean. Record paired deviations and sizes. These comparisons diagnose shifts in the population represented and cannot identify the missing values in practice.

## Incomplete crossing and variance boundaries

Twenty streams supply 4,000 experiments. The 12 by 6 array drops pairs with indices summing to a multiple of three. A random balanced predictor takes values ±.5 over the 48 remaining cells. Participant and item intercept SDs are .5 and the residual SD is one. The fitted Gaussian REML model always includes a correlated participant random intercept and slope plus an item intercept. Odd experiment IDs have zero generating slope SD and even IDs have SD .4. Each regime has 2,000 experiments. Seeds are 3000000 + ID for original data and 3100000 + ID for bootstrap draws.

Use 99 refits for each outer experiment. This increases the outer sample size relative to the earlier 499-draw study but reduces the resolution of each test. The plus-one two-sided test rejects strictly below .05. A half-unit alternative reuses pivots under a fixed shift. The bootstrap-t interval inverts empirical pivot quantiles. The two decisions need not coincide. Count fitting success, numerical return, singular originals, flagged nonconvergence and invalid refits separately. The usable analysis excludes flagged original nonconvergence and retains singular fits. Its unconditional coverage counts unavailable outputs as failures. Python recomputes probabilities and coverage from exported pivots rather than refitting every mixed model.

## Reproduction

Install the release and run these commands from a clean checkout on a Unix-like host. Run the scaling script once on each of Linux and macOS, copying both scale files into out before verification.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for i in $(seq 1 20); do Rscript design/outer30.R "$i"; done
for i in $(seq 1 6); do Rscript design/validation30.R "$i"; done
Rscript design/scale30.R
(cd out && python3 ../design/verify30.py)
```

Open validation30.zip for the archived runner sessions, source hashes and results. The screen bits 1, 2 and 4 denote normal, lognormal and Gamma. Zero records an empty screen and −1 an unresolved one. Each summary has metric-specific counts and Monte Carlo errors. Scaling uses one warmup, three calls per configuration, R heap high-water estimates from garbage collection and the size of the returned object. Heap estimates exclude memory outside R and are distinct from operating-system peak resident memory.
