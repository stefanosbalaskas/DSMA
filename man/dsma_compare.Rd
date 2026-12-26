\name{dsma_compare}
\alias{dsma_compare}
\alias{dsma_effects}
\alias{dsma_sensitivity}
\alias{dsma_conclusions}
\title{Compare means, estimate effects and assess agreement}
\description{Estimate differences and examine whether interval conclusions agree across comparable specifications.}
\usage{
dsma_compare(data, outcome, group, design = c("independent","paired"),
  id = NULL, level = .95, margin = NULL)
dsma_effects(data, outcome, group, design = "independent", id = NULL,
  level = .95)
dsma_sensitivity(data, outcome, term, models, margin = 0, level = .95)
dsma_conclusions(intervals, margin = 0)
}
\arguments{
\item{data}{Data frame with complete analysis columns.}
\item{outcome, group}{Numeric outcome and grouping column names.}
\item{design, id}{Independent groups or paired measurements with one row per identity and level. Supply the identity column for paired comparisons.}
\item{level}{Pointwise interval confidence level.}
\item{margin}{Positive symmetric equivalence bound for comparisons or nonnegative practical threshold for agreement.}
\item{term}{Coefficient name shared across all linear models.}
\item{models}{Named list of predictor name vectors.}
\item{intervals}{Data frame containing unique label, estimate, low and high columns.}
}
\details{Later levels minus earlier levels define the sign. Independent comparisons use Welch tests and Hedges g based on pooled standard deviation. Paired comparisons use a paired t test and the mean difference divided by its sample standard deviation. More than two independent groups also yield Welch ANOVA. The equivalence p-value is the maximum of the two one-sided p-values. Holm corrections apply separately. Forest intervals use original units.

Sensitivity compares ordinary and HC3 standard errors using residual t quantiles. Intervals entirely above or below the margin, contained in the band, or uncertain are classified separately. Different classifications yield sensitive. This is descriptive and assumes a common estimand.}
\value{A dsma_flow object with interval rows and diagnostics. Effects emphasizes standardized estimates.}
\examples{
a <- dsma_compare(PlantGrowth,"weight","group",margin=.5)
plot(a,type="forest")
dsma_effects(sleep,"extra","group","paired","ID")$tables
s <- dsma_sensitivity(mtcars,"mpg","wt",list(base="wt",full=c("wt","hp")))
s$tables$decision
}
