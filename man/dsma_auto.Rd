\name{dsma_auto}
\alias{dsma_auto}
\alias{dsma_misspecification}
\title{Qualify measurement-aware prediction models on common folds}
\description{Compare predictor sets across candidate response families and inspect numerical validity. Run a separate simulation of omitted curvature.}
\usage{
dsma_auto(data, outcome, models, type = "auto", participant = NULL,
  stimulus = NULL, folds = 3L, B = 99L, seed = 1L, targets = NULL,
  slopes = list(), marginal = FALSE, grouped_fraction = FALSE)
dsma_misspecification(n = 120L, reps = 100L, curvature = c(0,1), seed = 1L,
  scenario = c("normal","heterogeneous","heavy_tail","interaction"))
}
\arguments{
\item{data, outcome}{Complete data frame and numeric response column name. Use distinct syntactic names.}
\item{models}{Named list of character vectors of fixed predictor names.}
\item{type}{auto, continuous, positive, binary, count, fraction or nonnegative. Override automatic detection using measurement knowledge.}
\item{participant, stimulus}{Optional grouping column names for random intercepts and identity-separated prediction.}
\item{folds}{Number of folds per identity axis, or row folds without groups.}
\item{B, seed}{Simulation count for residual ranks and random seed.}
\item{slopes}{List named by grouping columns, with numeric slope variable names included in every fixed specification.}
\item{marginal}{Integrate over the fitted Gaussian random effects in held-out predictions for new groups.}
\item{grouped_fraction}{Allow fixed fractional logit with group-separated folds. No random effects are fitted for fractions.}
\item{scenario}{Standard normal noise, conditional standard deviation 0.2 plus absolute x, standardized t noise with three degrees of freedom, or an interaction between independent standard normal predictors.}
\item{targets}{Optional data frame with character columns estimand, scale, population and conditioning, one row per model in list order. Defaults describe response means on the observed rows.}
\item{n, reps, curvature}{Training and independent test size per replicate, replicate count of at least two, and quadratic coefficients.}
}
\details{See \code{\link{dsma_qualify}} for candidate assumptions. Nonnegative responses with real zeros use a logistic occurrence model times a Gamma log-link conditional mean. Each training split must contain zeros and enough positive responses. Components have separate random effects. New effects default to zero. Integrated two-part means assume independent components. Fractional logit receives review because simulation ranks are unavailable. Failures are retained. Ranks use row-weighted RMSE only for compatible specifications passing fit and fold checks. Equal labels do not establish scientific equivalence. Numerical checks do not prove identification. Review warnings, measurement and residuals. Validate any selected rule separately.

The default simulation draws independent standard normal predictors and errors with mean function x plus curvature times squared x. The interaction scenario replaces the square by a product and includes both main effects in both models. It compares linear and quadratic fits on fresh rows. Positive RMSE differences favor the quadratic fit. Monte Carlo standard errors use paired replicate differences.}
\value{A dsma_flow with qualification and measurement tables, available predictions, diagnostics and plot keys. The simulation returns a data frame of means, differences, Monte Carlo errors and win rates.}
\examples{
x <- dsma_auto(mtcars,"mpg",list(base="wt",full=c("wt","hp")),"continuous",B=19)
x$tables$qualification
plot(x)
dsma_misspecification(reps=10)
}
