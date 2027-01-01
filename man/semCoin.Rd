\name{semCoin}
\alias{semCoin}
\title{Graphs of the Measurement and Structural Parts of a Model}
\description{
\code{semCoin} produces a netCoin object from a lavaan object, drawing latent variables with their indicators, regressions and covariances, as in the usual diagrams of confirmatory factor analysis and structural equation models.
}
\usage{
semCoin(model, data=NULL, estimates=c("beta","b","se","z","pvalue"),
        fitMeasures=c("chisq", "cfi", "rmsea"), layout=NULL, ...)
}
\arguments{
\item{model}{a lavaan object, fitted to a single group and level, or a lavaan model syntax, which is then fitted by \code{lavaan::sem}.}
\item{data}{the data frame to fit a model syntax. Other arguments of lavaan, such as \code{sample.cov}, \code{sample.nobs} or \code{estimator}, are given by name.}
\item{estimates}{A vector with at least one element amongst "beta", "b", "se", "z", "pvalue". The first one is written on the links. The width of the links always shows the standardized estimate.}
\item{fitMeasures}{Names of the measures of \code{lavaan::fitMeasures} written in the note of the graph. "chisq" is written with its degrees of freedom and p-value. Use NULL to write none.}
\item{layout}{NULL to compute the positions from the model; otherwise any \code{layout} accepted by \link{netCoin}. The row names of a matrix of coordinates can be the names of the variables.}
\item{...}{Arguments of lavaan, for a model syntax, and any \link{netCoin} argument. As in \link{pathCoin}, if a \code{nodes} data frame is given, its 'name' column also acts as a filter.}
}
\details{
Latent variables are drawn as circles and observed variables as squares. Factors and the variables of the structural part are placed from left to right according to their causal order, and indicators below their factor, at as many heights as needed to keep their names and estimates apart. Models with many indicators are zoomed out at the start.

Nodes can be dragged. The "Dynamic" box of the graph lets its force algorithm arrange them instead.

A covariance is drawn as two opposite links, so it appears twice in the table of links. Residual variances are not drawn: they are in the \code{residual} column of the nodes, standardized.
}
\value{
The function creates a netCoin object and eventually a folder in the computer with an HTML document named index.html which contains the produced graph. This file can be directly opened with your browser and sent to a web server to work properly.
}
\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}
\seealso{\link{pathCoin}}
\examples{
library(lavaan)

# Confirmatory factor analysis
cfa.model <- '
visual  =~ x1 + x2 + x3
textual =~ x4 + x5 + x6
speed   =~ x7 + x8 + x9
'
fit <- cfa(cfa.model, data = HolzingerSwineford1939)
semCoin(fit)

# The same graph from the model syntax and the data
semCoin(cfa.model, data = HolzingerSwineford1939)

# Structural equation model
sem.model <- '
visual  =~ x1 + x2 + x3
textual =~ x4 + x5 + x6
visual ~ ageyr
textual ~ visual + ageyr
'
fit2 <- sem(sem.model, data = HolzingerSwineford1939)
semCoin(fit2, estimates = c("b", "se", "pvalue"))

# From a covariance matrix
semCoin(sem.model,
        sample.cov = cov(HolzingerSwineford1939[, c(paste0("x", 1:6), "ageyr")]),
        sample.nobs = nrow(HolzingerSwineford1939))
}
