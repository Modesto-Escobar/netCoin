\name{addCommunities}
\alias{addCommunities}
\title{Add communities of cases to a netCoin object from surScat.}
\description{
\code{addCommunities} adds one cluster column per community detection method to a netCoin object
from surScat, taken from the network of similarities between its cases.
}
\value{
A 'netCoin' object, with one more cluster column per method. Its attribute "communityIndex" is a
data.frame with one row per column added by \code{addCommunities}: the name of the column
(column), the method, the \code{k} or the \code{minL} which built the network, the number of
groups, the number of cases in the residual group (residual), the modularity of the communities
the method found, before the small ones are gathered, and the Calinski-Harabasz index of the
groups (ch). See details.
}

\usage{
addCommunities(scatObj, data=NULL, variables=NULL, community="lo",
  scale=TRUE, method=c("cosine", "pearson", "kendall", "spearman", "euclidean"),
  criteria="value", minL=0.3, maxL=Inf, pairwise=FALSE,
  minSize=0.01, maxCommunities=NULL, name=NULL, sort=TRUE,
  weight=NULL, maxGroups=25, maxNodes=NULL, seed=2020, nominal=NULL, k=NULL)
}
\arguments{
\item{scatObj}{A 'netCoin' object returned by \code{\link{surScat}}.}
\item{data}{the data.frame the scattergram was drawn from. NULL (default) takes the active
variables of the cases \code{surScat} analysed, which the object keeps in its attribute
"communityData". It is only needed to compare the cases over other variables, or with objects
built by earlier versions, which keep none.}
\item{variables}{the variables the cases are compared over, three at least. NULL (default) takes
the active variables of the scattergram or, when \code{data} does not hold them all, every column
of \code{data}.}
\item{community}{one or several community detection methods, each given by its two-letter code
or by its name: edge_betweenness ("ed"), fast_greedy ("fa"), label_prop ("la"),
leiden ("ld"), leading_eigen ("le"), louvain ("lo"), optimal ("op"), spinglass ("sp"),
walktrap ("wa"). One cluster column is added per method. Leiden maximizes the modularity.}
\item{scale}{divide each variable by its standard deviation. A variable named in \code{nominal}
then weighs as one numeric variable, however many categories it has.}
\item{method}{how alike two cases are: "cosine" (default), their correlation by "pearson",
"kendall" or "spearman", or their "euclidean" distance, which needs \code{k}. See details.}
\item{criteria}{which statistic the links are filtered on, "value" for the cosine or the
correlation itself, or, with a correlation, "p" for its significance.}
\item{minL}{lowest value of \code{criteria} a pair of cases needs to be linked. 0.3 by default,
or 0 when \code{criteria} is "p", where \code{maxL} is the one which selects.}
\item{maxL}{highest value of \code{criteria} a pair of cases may have to be linked.}
\item{pairwise}{use pairwise complete observations for the correlations. Only complete cases are
compared, so it makes no difference here.}
\item{minSize}{communities holding fewer cases than this are gathered into a residual group,
read as a proportion of the cases when below 1 and as a count of them otherwise. Either reading
is rounded up. Read as a proportion it never falls below two cases, since a community of a
single case is not a group. 1 keeps every community apart.}
\item{maxCommunities}{how many groups may come out at most, the residual one among them: 5
keeps the four largest communities apart and gathers every other into a fifth group. Nothing is
gathered on this account when the groups already fit. NULL (default) leaves as many groups as
clear \code{minSize}.}
\item{name}{name of the new cluster column. Each column keeps the name of its method by
default, and 'name' becomes a prefix when several methods are asked for at once.}
\item{sort}{sort the groups by their mean coordinate on the first axis. The residual group is
pinned last whatever its coordinate.}
\item{weight}{a vector of weights for the mean coordinate the groups are sorted by. NULL
(default) takes those of \code{surScat}. It does not weigh the similarities themselves.}
\item{maxGroups}{clusterizations with more groups than this are skipped with a warning. See
\code{\link{addClusters}}.}
\item{maxNodes}{how large a network a method may be asked about, overriding the ceiling each
one carries. NULL keeps those.}
\item{seed}{the random seed each method is run from, as in \code{\link{surScat}}. NULL leaves
the random state as it is. The random state of the caller is restored on exit either way.}
\item{nominal}{names of the variables, among \code{variables}, to be treated as nominal. Each
enters as one indicator column per category. Labelled vectors take their categories from their
labels, only within the function. NULL (default) takes none as nominal, except on a scattergram
drawn by MCA or FAMD: there, the active variables which are not ordered factors (in a FAMD,
only the qualitative ones) are taken as nominal, as
\code{surScat} took them, when \code{data} or \code{variables} is left to its default, and
otherwise the unordered factors, characters and logicals. \code{character(0)} takes none.}
\item{k}{number of nearest neighbours of each case. When stated, the cases are linked with their
neighbours instead of by a threshold, so \code{minL}, \code{maxL} and \code{criteria} cannot be
stated along with it. NULL (default) links by \code{minL}.}
}
\details{
The cases are compared with one another over the variables, and a link joins two cases which are
alike. The communities of that network are a grouping of
cases, of the same shape as any other clusterization, and reach the node table through
\code{\link{addClusters}}, with the naming and the labelling described there. A louvain of five
groups is a column named "louvain(5)", labelled "Louvain: 1" ... "Louvain: 5".

By default the likeness is the cosine of the angle between two cases, each variable centred on
its mean and divided by its standard deviation: two cases are alike when they depart from the
average case in the same directions. It does not matter which end of a scale is coded high:
reversing any variable leaves every cosine, and so the communities, as they were. With
\code{scale=FALSE} the variables are only centred, and the one of widest range weighs the most. A
case at the average on every variable is like no other and is left isolated.

The other methods correlate the two cases, which also centres each case on its own mean across
the variables, so that only the shape of the profiles is compared. That mean changes when some
variables are reversed and not others, and the communities change with it, so these methods call
for variables all pointing the same way.

Either way, comparing cases over very few variables says very little, and fewer than three are
refused.

There are two ways of choosing the pairs of cases to link: those above a threshold, \code{minL},
or, with \code{k}, the neighbourhoods. In the latter each case takes as neighbours the \code{k}
most like it by \code{method}, and two cases are linked by the share of neighbours they have in
common (the Jaccard index, those below 1/15 left out). Cases answering alike are a single node of
this network, so \code{k} counts distinct profiles of answers and \code{maxNodes} limits their
number. \code{k} takes the place of \code{minL} and weighs as much: the smaller it is, the more
and the smaller the communities. There is no value of it fit for every data set, so it is worth
trying several; on simulated data, numbers around a tenth of the profiles did well, while 15 was
too small.

Numeric and labelled variables enter by their values, and ordered factors by the order of
their levels. Unordered factors, character and logical variables are refused unless named in
\code{nominal}, and then each enters as one indicator column per category, so that the order of
its categories makes no difference.

With a correlation as \code{method}, the direction of every other variable does matter: point the
items of a scale the same way, and name the dichotomies in \code{nominal}, even the 0/1 ones, if
which value is 1 is arbitrary.

The links are weighted by their similarity in every method but edge betweenness, which igraph
would read as a distance. The value of \code{minL} matters: too high a one leaves most cases
isolated, more so as the variables grow in number, and they end up in the residual group.
Spinglass also needs the network to be connected.

A network of cases leaves isolated ones behind, those reaching no other case above \code{minL},
and igraph returns each of them as a community of its own. \code{minSize} gathers those and any
other small community into one residual group, which is pinned after the real ones and labelled
with a word instead of a number, so that it reads apart from them in a legend. Without it a
scattergram of three readable groups reports dozens and runs into \code{maxGroups}.

\code{minSize} sets a rule and lets the count of groups fall where it may; \code{maxCommunities}
sets the count and lets the rule fall where it may, keeping the largest communities apart and
gathering the rest, whatever their size. They work together, into one residual group, and a
community falling to either of them ends up in it. Note that \code{maxGroups} is neither of
these two: it gathers nothing, it merely refuses a clusterization of too many groups, so a
\code{maxCommunities} at or below it means the column is always added.

Four of the methods draw on the random number generator, and so may answer differently on the
same network from one run to the next: louvain, leiden and label propagation sweep the nodes in a
random order, and spinglass anneals from a random state. The other five (edge betweenness, fast greedy,
leading eigenvector, optimal and walktrap) return the same communities every time. Left to run
unseeded, the unstable four move their communities between runs, and with them the sizes
\code{minSize} is read against, so that the same \code{minSize} gathers a different set of
communities each time. \code{seed} therefore defaults to 2020, as in \code{\link{surScat}}, and
is set afresh before each method, so that a method answers the same whichever others were asked
for alongside it in \code{community}.

The whole network is built before the links are filtered, so its cost grows with the square of
the number of cases: some thousands of them are a matter of seconds and a few gigabytes, and
well beyond that it stops being feasible. The methods themselves do not all bear the same size
either, and each one carries the ceiling it can meet: cluster_optimal is exponential and refuses
above a hundred nodes and cluster_edge_betweenness, which takes minutes on a few hundred, above
three hundred, whereas cluster_louvain answers on thousands.

To choose a method or a value of \code{k}, \code{attr(x, "communityIndex")} can be read. The
modularity tells how well separated the communities are on their own network, so it compares
methods run on the same one, but not different values of \code{k} or \code{minL}, which build
different networks. \code{ch}, the between-group over the within-group variance of the variables
compared, each divided by its degrees of freedom, does compare them: the higher the better. It
leaves the residual group out, so it is to be read along with the number of residual cases, and
it is comparable only among solutions over the same variables, standardized alike.

When surScat collapsed the cases into patterns through \code{vPatterns}, the communities are
found case by case and then reduced to the most frequent one of each pattern, as any other
clusterization is. When surScat capped the nodes through \code{maxN}, the network is built on the
cases that were drawn, which the object records, so that the communities line up with the nodes
that are actually plotted. The two together cannot be resolved: a sample of patterns cannot be
traced back to the cases behind it, and that is an error.
}
\seealso{
\code{\link{addClusters}}, \code{\link{surScat}}, \code{\link{netCorr}}.
}
\examples{
\dontrun{
# three kinds of cases, each one high on its own pair of variables
set.seed(2020)
kind <- sample(1:3, 300, replace=TRUE)
profiles <- rbind(c(2,2,0,0,0,0), c(0,0,2,2,0,0), c(0,0,0,0,2,2))
data <- as.data.frame(profiles[kind,] + matrix(rnorm(1800, sd=.5), ncol=6))
names(data) <- c("a", "b", "c", "d", "e", "f")
S <- surScat(data, maxN=Inf, nclusters=3)
S <- addCommunities(S, community=c("louvain", "walktrap"))
# how the communities found match the kinds the data were made of
table(kind, S$nodes[[grep("louvain", names(S$nodes))]])
plot(S)

# several numbers of neighbours, told apart by name, and their indices
for(k in c(10, 30)) S <- addCommunities(S, k=k, name=paste0("k", k))
attr(S, "communityIndex")

# the same communities asked for from surScat itself
surScat(data, nclusters=3, clusters="louvain")
}
}
\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}
