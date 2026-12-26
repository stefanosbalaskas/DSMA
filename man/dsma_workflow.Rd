\name{dsma_workflow}
\alias{dsma_overview}
\alias{dsma_explore}
\alias{dsma_normality}
\alias{dsma_distribution}
\alias{dsma_workflow}
\alias{dsma_tables}
\alias{dsma_plots}
\alias{dsma_warnings}
\alias{dsma_theme}
\alias{dsma_panel}
\alias{plot.dsma_flow}
\alias{summary.dsma_flow}
\title{Explore measurements and assemble distribution diagnostics}
\description{Create an audit with named tables, plot options and diagnostic cautions.}
\usage{
dsma_overview(data)
dsma_explore(data, variables = names(data)[vapply(data, is.numeric, logical(1))],
  group = NULL)
dsma_normality(data, variables = names(data)[vapply(data, is.numeric, logical(1))],
  bootstrap = 199L, seed = 1L)
dsma_distribution(data, variable, participant = NULL, stimulus = NULL,
  bootstrap = 199L, seed = 1L, type = "continuous", families = NULL)
dsma_workflow(data, outcome, participant = NULL, stimulus = NULL,
  bootstrap = 199L, seed = 1L, type = "continuous", families = NULL)
dsma_tables(x)
dsma_plots(x)
dsma_warnings(x)
dsma_theme(theme = "journal")
dsma_panel(x, plots = utils::head(x$plots, 4), layout = c(2, 2),
  theme = "journal", variable = names(x$values)[1])
\method{summary}{dsma_flow}(object, ...)
\method{plot}{dsma_flow}(x, type = x$plots[1], variable = names(x$values)[1],
  theme = "journal", family = names(x$fit$details)[1], ...)
}
\arguments{
\item{data}{Data frame.}
\item{variables, variable, outcome}{Numeric column names with at least eight observed values and positive variation.}
\item{group}{Optional grouping column for descriptive summaries.}
\item{participant, stimulus}{Optional identity column names for cluster resampling.}
\item{bootstrap, seed}{Simulation count and integer seed.}
\item{type}{Continuous or count measurement as in \code{dsma_fit}, or a plot name for the plot method.}
\item{families, family}{Candidate codes as in \code{dsma_fit}, or one fitted code to draw.}
\item{x, object}{Workflow result.}
\item{plots, layout}{Plot keys and numbers of rows and columns.}
\item{theme}{Journal, minimal, publication, colorblind, grayscale or presentation in lowercase.}
\item{...}{Reserved for method compatibility.}
}
\details{Normality uses a fitted normal CDF and simulated null samples with parameters re-estimated for Anderson-Darling, Cramer-von Mises, Kolmogorov-Smirnov and Jarque-Bera statistics. Shapiro-Wilk is included through 5000 observations. With multiple variables, full-rank complete cases (at most 2000) also yield simulated Mardia skewness and two-sided kurtosis tests and the Henze-Zirkler test. Holm adjustment applies separately within each table. Continuous independent samples include fitted-model parametric bootstrap AD and CvM probabilities, percentile parameter intervals, a midpoint quantile approximation to Wasserstein distance and a tail-weighted error. Incomplete refits invalidate the bootstrap probabilities and intervals. These tests require independent continuous observations. Shape clouds use independent resampling of levels along each supplied axis, multiplying frequencies for crossed designs. AIC first-place frequencies split ties and use resamples with all retained fits available. Model fits remain marginal descriptions. The workflow suppresses independent-row tests and validation scores for grouped observations. Missing outcomes are omitted. Inspect missingness separately.}
\value{Workflow constructors return a dsma_flow audit. Accessors return tables, plot names or warnings. The theme returns a colour. Panels draw on the active device and return the input invisibly.}
\examples{
w <- dsma_workflow(mtcars, "mpg", bootstrap=19, families="norm")
summary(w)
dsma_panel(w, c("histogram","qq","cullen_frey","bootstrap"))
}
