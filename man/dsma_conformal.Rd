\name{dsma_conformal}
\alias{dsma_conformal}
\alias{dsma_evaluate}
\alias{dsma_calibration}
\alias{dsma_shift}
\title{Split conformal prediction, selective evaluation and calibration}
\description{Build regression intervals or classification sets from a frozen predictor, then audit coverage and efficiency on separate outcomes.}
\usage{
dsma_conformal(y, calibration, test, alpha = 0.1, cluster = NULL)
dsma_evaluate(object, y, cluster = NULL, max_width = Inf)
dsma_calibration(y, prob, bins = 10L)
dsma_shift(evaluation, group, weights = NULL)
}
\arguments{
\item{y}{Outcomes for the relevant split. Numeric regression values, class names or a logical matrix of possible classes aligned with probability columns. Calibration diagnostics require exact labels.}
\item{calibration,test}{Numeric point predictions or probability matrices with matching named class columns. Rows must follow the supplied outcome order.}
\item{alpha}{Target miscoverage strictly between zero and one.}
\item{cluster}{Calibration IDs when fitting and separate test IDs when evaluating. Keep entire clusters disjoint across training, calibration and evaluation.}
\item{object}{Output of dsma_conformal.}
\item{max_width}{Largest finite interval width accepted. Classification accepts singleton sets only.}
\item{prob,bins}{Held-out probability matrix and number of equal-width confidence bins.}
\item{evaluation}{Output of dsma_evaluate.}
\item{group,weights}{Test group per row and optional nonnegative scenario weights normalized within each group.}
}
\details{Use a model trained independently of calibration and test. Scores are absolute residual or one minus true-class probability. Among possible labels use the maximum for prediction and minimum for a sensitivity cutoff. The true label must belong to each supplied set. Cluster maxima target all observations in one new exchangeable cluster. Rank is ceiling((n+1)(1-alpha)), with an infinite sentinel. Include ties. No guarantee applies under arbitrary shift or conditional on acceptance. Reliability uses top-label confidence with first-column tie breaking. Brier sums squared errors across classes. Log loss uses natural logs without clipping.}
\value{The conformal object contains prediction (two endpoints or a logical set matrix), test predictions, rank, unit count, cutoffs and settings. Evaluation returns row coverage bounds, simultaneous whole-unit coverage, average width or cardinality, acceptance, conditional error bounds (NA if none accepted) and row details. Calibration returns Brier, log loss, expected calibration error and occupied bins. Shift returns group summaries with effective sample size, lower coverage minus nominal, width or cardinality and acceptance.}
\references{Angelopoulos and Bates, A Gentle Introduction to Conformal Prediction and Distribution-Free Uncertainty Quantification, arXiv:2107.07511.}
\examples{
a <- dsma_conformal(1:20, rep(10,20), c(8,9))
dsma_evaluate(a, c(7,15))
p <- cbind(no=c(.8,.3), yes=c(.2,.7))
dsma_calibration(c("no","yes"),p)
}
