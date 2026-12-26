\name{dsma_audit}
\alias{dsma_audit}
\alias{dsma_report}
\alias{plot.dsma_audit}
\title{Run a sequence of analyses and export an audit}
\description{Collect diagnostics, assumptions and analysis warnings in a reproducible report with optional interactive specification curves.}
\usage{
dsma_audit(data, outcome = NULL, steps = list(), assumptions = character(),
           seed = 1L, title = "Scientific audit")
\method{plot}{dsma_audit}(x, ...)
dsma_report(x, directory, formats = c("html", "pdf", "json"))
}
\arguments{
\item{data}{Nonempty data frame.}
\item{outcome}{Optional numeric column name for Shape and Robust summaries of finite values.}
\item{steps}{Named list of functions taking original data and a named list of previous successes. Return a DSMA result or a rectangular evidence table.}
\item{assumptions}{Character vector of user-specified assumptions.}
\item{seed}{Nonnegative integer random seed.}
\item{title}{Report heading.}
\item{x}{Audit object.}
\item{...}{Additional arguments to diagnostic plots.}
\item{directory}{New or empty destination directory.}
\item{formats}{Any of html, pdf, json, docx (requires Pandoc on PATH), replay.}
}
\details{Inspect the register before interpreting results. A failed step is recorded and later steps still run. Review indicates warnings or methodological cautions. An ok status does not establish model adequacy. Graphics cover shape, screening, fitted families, missingness and robustness where available. Tables summarize selected fields. JSON omits raw inputs and model objects but tables can contain identifying information. Replay stores original inputs and functions. Only run trusted bundles with required dependencies available.}
\value{An audit contains register, tables, results, limitations, inputs and metadata. Plot draws panels and returns NULL invisibly. Reporting returns file paths invisibly.}
\examples{
a <- dsma_audit(faithful, "eruptions")
a$register
dsma_report(a, tempfile(), "json")
}
