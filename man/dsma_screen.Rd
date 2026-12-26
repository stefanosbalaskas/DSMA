\\name{dsma_screen}
\\alias{dsma_screen}
\\alias{plot.dsma_screen}
\\title{Resample empirical shape and candidate quantile distances}
\\description{Compare moment-matched families on a common quantile grid and inspect rank stability.}
\\usage{
dsma_screen(x, cluster = NULL, B = 499, seed = 1,
            families = c("normal", "gamma", "lognormal", "exponential"))
\\method{plot}{dsma_screen}(x, ...)
}
\\arguments{
\\item{x}{At least eight finite numeric observations, or the fitted screen for plotting.}
\\item{cluster}{Optional vector of independent group identifiers. Groups are drawn with replacement and all their rows retained.}
\\item{B}{Positive integer number of bootstrap draws.}
\\item{seed}{Nonnegative integer random seed. The prior random state is restored.}
\\item{families}{Distinct family names from the default list.}
\\item{...}{Additional plotting options such as main.}
}
\\details{The normal, gamma and lognormal match the empirical mean and variance with divisor n. The exponential matches the mean. Only normal is eligible if any observation is nonpositive under the strict positive-data convention. Eligibility is fixed before resampling. Distance is mean absolute deviation of type 7 sample quantiles from fitted quantiles at probabilities 0.05 through 0.95 in steps of 0.05, divided by the empirical standard deviation. Smaller is closer. Exact ties split credit. Draws with fewer than four rows, constant data or unusable scores do not vote. Undefined Bowley skewness alone does not invalidate a vote. Cluster resampling retains a row-weighted target and assumes independent clusters. Crossed designs require further analysis.}
\\value{A list containing candidates (eligibility, distance and first-place share), shape, draws, valid draw count, B, seed, units and resampling scheme. Shares describe relative stability, not correctness probabilities. Plotting displays bootstrap points, the original point in orange, the normal cross, dashed gamma locus and dotted moment bound.}
\\examples{
a <- dsma_screen(datasets::faithful$eruptions, B = 39)
a$candidates
plot(a)
}
