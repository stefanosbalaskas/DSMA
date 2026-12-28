\name{dsma_check}
\alias{dsma_check}
\alias{dsma_residual_audit}
\alias{dsma_model_health}
\alias{dsma_influence_audit}
\alias{dsma_visual_audit}
\alias{dsma_conclusion_map}
\alias{dsma_recommend}
\alias{plot.dsma_check}
\alias{summary.dsma_check}
\title{Inspect fitted models, deletion sensitivity and interval decisions}
\description{Combine model health, residuals, optional deletion refits and explicit recommendations.}
\usage{
dsma_check(model, term = NULL, cluster = NULL, refit = NULL,
  conclusion = NULL)
dsma_model_health(model)
dsma_residual_audit(model)
dsma_influence_audit(model, term, cluster = NULL, refit = NULL)
dsma_recommend(x)
dsma_visual_audit(x)
dsma_conclusion_map(rows, target, margin = 0, plot = FALSE)
\method{summary}{dsma_check}(object, ...)
\method{plot}{dsma_check}(x, ...)
}
\arguments{
\item{model}{A univariate lm, glm, mgcv gam, lme4 linear or generalized mixed model, nlme lme, glmmTMB, ordinary coxph or single-group lavaan fit.}
\item{term}{One coefficient name. Omit for a descriptive audit without deletion.}
\item{cluster}{Optional grouping vector in the exact order of the fitted rows, after exclusions. Each group is deleted once.}
\item{refit}{Function of integer indices to retain, returning the same model class. Use complete data in fitted order. For Cox models include censored rows and omit records excluded at fitting. Each index denotes a modeled record, including each interval for counting-process data. Required outside ordinary lm and glm.}
\item{conclusion}{Optional result of dsma_conclusion_map for the same scientific question.}
\item{rows}{Data frame with unique method names in method, estimates in estimate and endpoints low and high.}
\item{target}{Common estimand and units, verified by the analyst before comparison.}
\item{margin}{Nonnegative half-width of the symmetric region around zero.}
\item{plot}{Draw the intervals and their classifications.}
\item{x,object}{Audit result. The visual audit also accepts a fitted model.}
\item{...}{Reserved for generic methods.}
}
\details{
Health flags cover available convergence, coefficient and rank information, lme4 singularity, glmmTMB Hessian definiteness and lavaan post-fit admissibility. NA means unchecked. A clear flag does not establish model adequacy.
Ordinary linear models use response residuals, Cox fits use martingale residuals against linear predictors and single-group SEM uses lower-triangular observed minus implied covariance entries, including the diagonal. Other supported models use Pearson residuals. The summaries describe finite pairs only. Covariance entries are not independent cases. These panels impose no normality requirement.

Default deletion refits reuse the fixed design matrix, weights and offsets in ordinary lm and glm, without recomputing transformations. Supply a callback to refit a preprocessing pipeline or a mixed model. Use a named coefficient, not a smooth or a structural equation path. The full callback estimate is checked first. Invalid deletions are retained with an error message. The change is the deleted estimate minus the full estimate. Sign reversals exclude zero. Deletion ranges are not confidence limits.

Intervals entirely beyond either margin are above or below, intervals wholly inside the closed region are inside, and overlaps are uncertain. Incomplete rows remain unavailable. Agreement requires every method to be available. The analyst must align scale, population, direction, confidence level and estimand. Classification is descriptive and is not an equivalence test.
}
\value{An audit object or its components. Health and actions are data frames. Residual and deletion lists contain rows and summaries. A conclusion map returns classified rows, completeness and agreement. Plotting returns the audit invisibly.}
\examples{
fit <- lm(mpg ~ wt + hp, data = mtcars)
a <- dsma_check(fit, "wt")
summary(a)
plot(a)
}
