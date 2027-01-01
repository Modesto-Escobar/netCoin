\name{pathCoin}
\alias{pathCoin}
\title{Structural Equation Models Graphs}
\description{
\code{pathCoin} produces a netCoin object from a lavaan object, i.e., parameters of structural equation model. 
}
\details{
Variables are placed in columns following their causal order, with causes on the left, and can be dragged. Latent variables are drawn as circles and observed variables as squares. The width of a link shows the size of its standardized coefficient and its color the sign.
}
\value{
The function creates a netCoin object and eventually a folder in the computer with an HTML document named index.html which contains the produced graph. This file can be directly opened with your browser and sent to a web server to work properly.
}
\usage{
pathCoin(model, estimates=c("beta","b","se","z","pvalue"), 
         fitMeasures=c("chisq", "cfi", "rmsea"), data=NULL, ...)
}
\arguments{
\item{model}{a lavaan object with a path model, i.e. with at least one regression, fitted to a single group, or the lavaan syntax of such a model, which is then fitted by \code{lavaan::sem}. Its variables may be observed or latent.}
\item{estimates}{A vector with at least one element amongst "beta", "b", "se", "z", "pvalue". The first one is written on the links.}
\item{fitMeasures}{Names of the measures of \code{lavaan::fitMeasures} written in the note of the graph. "chisq" is written with its degrees of freedom and p-value. Use NULL to write none.}

\item{data}{the data frame to fit a model syntax. Other arguments of lavaan, such as \code{sample.cov}, \code{sample.nobs} or \code{estimator}, are given by name.}

\item{...}{Arguments of lavaan, for a model syntax, and any \link{netCoin} argument. If a \code{nodes} data frame is given, its 'name' column also acts as a filter: variables not listed, and their links, are not drawn. Estimates and fit measures always refer to the whole model.}
}
\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}
\examples{
# Classic Wheaton et al. model
library(lavaan)
lower <- '
11.834
6.947 9.364
6.819 5.091 12.532
4.783 5.028 7.495 9.986
-3.839 -3.889 -3.841 -3.625 9.610
-21.899 -18.831 -21.748 -18.775 35.522 450.288 '
wheaton.cov <- lav_getcov(lower, 
               names = c("anomia67", "powerless67","anomia71", "powerless71",
                         "education", "sei"))
wheaton.model <- '
# latent variables
ses =~ education + sei
alien67 =~ anomia67 + powerless67
alien71 =~ anomia71 + powerless71
# regressions
alien71 ~ alien67 + ses
alien67 ~ ses
# correlated residuals
anomia67 ~~ anomia71
powerless67 ~~ powerless71
'
fit <- sem(wheaton.model, sample.cov = wheaton.cov, sample.nobs = 932)

pathCoin(fit)

# Path analysis with observed variables
path.model <- '
x4 ~ x1 + x2
x7 ~ x4 + x2
'
fit2 <- sem(path.model, data = HolzingerSwineford1939)

pathCoin(fit2)

# The same graph from the model syntax and the data
pathCoin(path.model, data = HolzingerSwineford1939)

# Same model from a covariance matrix
pathCoin(sem(path.model,
             sample.cov = cov(HolzingerSwineford1939[, c("x1","x2","x4","x7")]),
             sample.nobs = nrow(HolzingerSwineford1939)))

# Latent and observed variables
mixed.model <- '
visual =~ x1 + x2 + x3
textual =~ x4 + x5 + x6
visual ~ ageyr
textual ~ visual + ageyr
'
fit3 <- sem(mixed.model, data = HolzingerSwineford1939)

pathCoin(fit3, estimates = c("beta", "b", "pvalue"))

# Labels for the nodes
labels <- data.frame(name  = c("visual", "textual", "ageyr"),
                     label = c("Visual ability", "Textual ability", "Age"))

pathCoin(fit3, nodes = labels, label = "label")

# Hide a control variable
pathCoin(fit3, nodes = labels[1:2, ], label = "label", note = "Controlled by age.")
}

