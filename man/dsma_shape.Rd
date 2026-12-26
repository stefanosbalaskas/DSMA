\name{dsma_shape}
\alias{dsma_shape}
\alias{plot.dsma_shape}
\title{Describe empirical distribution shape}
\description{Summarizes sample shape and plots the empirical point against reference moment relationships.}
\usage{
dsma_shape(x)
\method{plot}{dsma_shape}(x, ...)
}
\arguments{
\item{x}{At least four finite numeric observations, or the resulting object for plotting.}
\item{...}{Extra plot arguments such as main.}
}
\value{A list with n, moment skewness, Pearson kurtosis, Bowley skewness and a zero IQR flag. Plotting draws a graph.}
\details{Central moments divide by n. Bowley uses type 7 quartiles and returns NA if the interquartile range is zero. Dotted line is the moment lower bound, dashed line the gamma locus and cross the Gaussian reference. No family selection or uncertainty is implied.}
\examples{
plot(dsma_shape(1:10))
}
