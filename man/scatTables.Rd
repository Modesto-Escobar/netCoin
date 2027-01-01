\name{scatTables}
\alias{scatTables}
\alias{print.scatTables}
\title{Tables behind a scattergram of surScat}
\description{
\code{scatTables} returns, as data frames, the figures behind a scattergram built by
\link{surScat}: the centroids of its groups and their means on the variables, the vectors and
category points of its biplot, and the loadings of its variables on the factors.
}

\usage{
scatTables(x, what=c("centroids", "means", "vectors", "points", "loadings"), planes=NULL)

\method{print}{scatTables}(x, digits=3, ...)
}
\arguments{
\item{x}{a 'netCoin' object returned by \link{surScat}; for \code{print}, one returned by
\code{scatTables}.}
\item{what}{the tables asked for, any of "centroids", "means", "vectors", "points" and
"loadings". All of them by default, in which case those the object cannot give are left out
without a word, whereas asking by name for one of these is warned of.}
\item{planes}{names or indices of the planes whose centroids, vectors and points are given.
NULL (default) takes every plane. The means and the loadings do not depend on the planes.}
\item{digits}{decimal places shown. The tables themselves are not rounded.}
\item{...}{not used.}
}
\value{
A list of class "scatTables" holding those of these data frames which were asked for and the
object can give:

\item{centroids}{one row per group of every clusterization on every plane: clusterization,
plane, group, its coordinates x and y, as \code{$clusters} holds them, and n, what the group
weighs in them: the number of its cases or, in a weighted analysis, the sum of their weights,
whether the nodes are cases or patterns of cases. Where maxN has drawn a sample, only the nodes
drawn are counted.}
\item{means}{one row per group of every clusterization: its mean on every numeric column of the
node table, as \code{$clusterMeans} holds it.}
\item{vectors}{one row per plane and quantitative variable of the biplot: plane, variable, role
("active" or "supplementary"), x, y and fit. x and y are the coefficients of the vector, read
from the origin of the plane (see the biplot argument of \link{surScat}).}
\item{points}{one row per plane and category of the biplot: plane, variable, category, role, x,
y, fit and n. Unlike in \code{$vectors}, x and y are given in the coordinates of the plane, as
the centroids are, that is, with the origin already added. They are weighted whenever the
analysis is, as the centroids are. They are computed on every case before any jitter, so they
need not match the centroids of a clusterization grouping the cases alike where jitter has
moved the nodes, maxN has drawn a sample of them, or the nodes are patterns whose cases fall
in several of those groups.}
\item{origins}{the origin of the biplot on every plane, given along with vectors and points.}
\item{loadings}{only for a pca, asked for as "loadings": the (weighted) correlation of every
active quantitative variable, and of every supplementary one named in the biplot argument of
\link{surScat}, with every component extracted (see its nfactors argument), plus h2, the sum of
their squares, which is the share of the variance of the variable those components account
for. Unlike the vectors of the biplot, they depend neither on the planes drawn nor on how
their axes are scaled.}
\item{loadings.varimax, loadings.quartimax, loadings.equamax}{the same after each rotation
asked for in the layouts argument of \link{surScat}, with all its components together.}
\item{discrimination}{in place of loadings for an mca, which has none, and for a famd: the discrimination
measure of every active variable, and of every supplementary one of the biplot, on every factor
extracted, that is, the correlation ratio (eta squared) of a qualitative variable, and the
squared correlation of a quantitative one. The mean of those of the active variables on a factor
is its eigenvalue in an mca, and their sum in a famd.}
\item{variance}{along with loadings or discrimination: the eigenvalue of every factor, its
percentage of variance (pca) or of inertia (mca, adjusted as in the labels of the axes) and the
cumulative percentage, within each solution. The rotated components have no eigenvalue.}
}

\details{
The loadings are worked out by \link{surScat}, which keeps them in the attribute "loadings" of
the object, as the scores of the factors which are not plotted are not kept. An object built by
an earlier version holds none, and must be built again to get them. Those of the supplementary
variables, as well as the vectors and points, need the biplot argument of \link{surScat}.

Every table is a plain data frame, ready to be filtered or exported.
}

\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}

\examples{
data(iris)
S <- surScat(iris, active=names(iris)[1:4], biplot=names(iris), nclusters=3,
             nfactors=3, layouts="varimax")
scatTables(S, planes="PCA")

L <- scatTables(S, "loadings")
L$loadings

# Discrimination measures of a multiple correspondence analysis
data(ess)
M <- surScat(ess, variables=c("Gender", "Social participation", "Political participation"),
             biplot=TRUE)
scatTables(M, c("points", "loadings"))
}
