\name{dsma_export}
\alias{dsma_export}
\alias{dsma_publication}
\alias{dsma_interpret}
\alias{dsma_dashboard}
\title{Prepare workflow reports, tables, graphics and offline dashboards}
\description{Create a publication copy, extract descriptive text and export analysis results.}
\usage{
dsma_publication(x, title = "Statistical results", digits = 3L)
dsma_interpret(x, digits = 3L)
dsma_dashboard(x, file)
dsma_export(x, directory, formats = c("docx","xlsx","html","pdf","svg",
  "tiff","png","tex","csv","json"), plots = x$plots, dpi = 300L)
}
\arguments{
\item{x}{A dsma_flow object.}
\item{title, digits}{Report heading and number of decimal places for estimates.}
\item{file}{New HTML path.}
\item{directory}{New or empty destination directory.}
\item{formats}{Any subset of the listed lowercase format keys. Word requires Pandoc on PATH.}
\item{plots}{Plot keys for standalone figure files.}
\item{dpi}{Raster dots per inch from 72 through 1200.}
}
\details{Publication adds a descriptive interpretation table. Check the original estimand, units and model conditions before quoting. PDF, Word and HTML use the default plot. Each requested standalone graphic measures seven by five inches. Workbook sheets retain numerical values. CSV text starting with formula-like prefixes receives an apostrophe. LaTeX fragments require a compatible document encoding. HTML includes local filtering, sorting and embedded imagery. Inspect row identifiers before sharing.}
\value{Publication returns an augmented workflow. Interpretation returns text. Dashboard and export invisibly return file paths.}
\examples{
x <- dsma_publication(dsma_meta(c(.1,.4,.6),c(.1,.12,.15)))
dsma_interpret(x)
folder <- tempfile()
dsma_export(x,folder,c("html","csv"))
unlink(folder,recursive=TRUE)
}
