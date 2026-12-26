\name{dsma_calibrate}
\alias{dsma_calibrate}
\title{Calibrate fixed-design slope inference}
\description{Compare conventional and leverage-adjusted HC3 standard errors for independent Gaussian, heteroscedastic Gaussian and scaled Student errors.}
\usage{
dsma_calibrate(n = 80L, B = 5000L, effect = 0.4, seed = 1L)
}
\arguments{
\item{n}{At least eight observations per sample.}
\item{B}{Replications per law, at least two.}
\item{effect}{Nonzero alternative slope.}
\item{seed}{Nonnegative random seed.}
}
\details{The regressor is equally spaced from minus one to one with an intercept. Standard deviations are one or 0.2 plus 1.6 times absolute predictor. Student errors have four degrees of freedom and unit variance. The same errors generate the null and alternative by slope translation. Both procedures use two-sided five percent t tests with n minus two degrees of freedom. Null rejection and interval noncoverage are complementary by construction.}
\value{A table of slope bias, type I error, power, 95 percent coverage and Monte Carlo standard errors.}
\examples{
dsma_calibrate(B = 100)
}
