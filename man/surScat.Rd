\name{surScat}
\alias{surScat}
\title{Interactive scattergram of the cases of a data frame}
\description{
\code{surScat} produces an interactive scattergram of the cases (rows) of a data frame. Its axes are, by default, the two first dimensions of a multiple correspondence analysis (MCA) of the active qualitative variables, or of a principal component analysis (PCA) of the active quantitative variables (or, when these are of both kinds, of a factor analysis of mixed data, FAMD: see type), and its cases are colored by groups obtained by k-means clustering of these coordinates. Either axis may hold instead another factorial dimension or an observed variable (see xaxis and yaxis), and further planes and clusterizations can be added from \link{looking4clusters} (see layouts and clusters). Details explain how the axes are labelled, how each node is described and which group centroids the resulting object keeps.
}
\details{
\subsection{Axes}{
Either axis, or both, may be changed with xaxis and yaxis: a different factorial dimension, or an observed variable of the data frame. Clustering is not affected by this choice, so a plot of an observed variable against a factor still colors its cases according to the whole structure found in the active variables.
}

\subsection{Mixed data}{
With type="famd", quantitative and qualitative active variables are analysed together by the factor analysis of mixed data (FAMD) of Pagès (2004): a principal component analysis of the quantitative variables standardized, next to the 0/1 indicator of every category of the qualitative ones less its proportion p and divided by the square root of p. A quantitative variable thus has an inertia of 1, and a qualitative one of its number of categories less 1, and every factor makes the most of the sum of the squared correlations of the former and the correlation ratios (eta squared) of the latter. It takes case weights. The null eigenvalues are left out, so the mean of the others is 1 and critFactors=1 is Kaiser's rule.

A variable is quantitative when is.numeric says so, the same rule by which type is chosen when not stated: a labelled vector is therefore quantitative, and must be turned into a factor (haven::as_factor) to be taken as qualitative. Factors, ordered ones included, character and logical variables are qualitative.

When the active variables are all of one kind, type="famd" is the PCA or the MCA itself and gives exactly the same object as type="pca" or type="mca". Its plane, axes, percentages and latent model are those of that analysis.

Neither latent model takes variables of both kinds, so with mixed data clusters adds no "lpa" nor "lca", and clusterIndex="bic" is replaced, with a warning, by Calinski-Harabasz. The rotations of layouts are only made of principal components.
}

\subsection{Axis labels}{
A plotted factorial axis is labelled with the percentage of variance (PCA) or of inertia (MCA and FAMD) it accounts for, computed on the full factorial spectrum. In MCA the raw inertia percentages are known to be strongly pessimistic, so Benzecri's adjustment is applied: only the factors whose eigenvalue exceeds 1/Q (Q being the number of active variables) are retained, their eigenvalues are transformed into (Q/(Q-1))^2 (eigenvalue - 1/Q)^2, and the percentages are computed on this adjusted inertia. The adjustment is skipped, and the raw inertia percentages are kept, when the second factor does not itself exceed the 1/Q threshold, since it would then be labelled as 0 percent. An axis holding an observed variable is labelled with the label of that variable, or with its name if it has none. These labels are passed to \link{netCoin} as its axesLabels argument, unless another axesLabels is stated.
}

\subsection{Node descriptions}{
Every node carries an HTML description, in a column named ntext which is passed to \link{netCoin} as its ntext argument, unless another ntext is stated. When cases are collapsed it describes the pattern (see patterns). Otherwise it describes the case itself: its value on each of the two axes, followed in brackets by the mean of the k-means group it belongs to on that same axis, and the number of that group (the last k-means solution, when nclusters states several). A factorial axis is described by the coordinate which is plotted, whereas an observed variable is described in its own units and with its own labels, even if its axis has been standardized.
}

\subsection{Group centroids}{
The resulting object also holds \code{$clusters}, the (weighted) centroid of every group of every k-means solution, on the plane just drawn: a flat list with one matrix per clusterization, its name joining the clusterization and the plane with a dot, as in \code{S$clusters[["Groups(2).PCA"]]}, and one row per group. The plane surScat draws is named after the analysis ("PCA", "MCA" or "FAMD") when it holds the first two factors, and after its two axes otherwise (as in "PC1-PC3"). When the nodes are patterns whose cases fall in several groups (see vPatterns), each pattern takes part in the centroid of every group it spans with the (weighted) cases it holds of that group, as recorded in the attribute "clusterShares" (see \link{addClusters}). \link{addAxes} extends it with an entry for every clusterization on whichever plane it adds, and \link{addClusters} with an entry on every plane the object already holds for whichever clusterization it adds, so that \code{$clusters} always holds one entry per clusterization-plane pair. Printing it, on its own or as part of the object, only states how many clusterizations and planes it covers.

It also holds \code{$clusterMeans}, the (weighted) mean of every group of every clusterization on every numeric column of the node table but fx and fy: a list with one data frame per clusterization, as in \code{S$clusterMeans[["Groups(2)"]]}, with one row per group, in the same order as the rows of its entries in \code{$clusters}, and one column per variable. These are the centroids of the groups when the graph places a variable on an axis rather than a coordinate of a plane: a centroid being the mean on each axis separately, any two of its columns give the centroid on the plane they span, and either of them can also be paired with a column of an entry of \code{$clusters}. They are computed just as \code{$clusters}, patterns spanning several groups included, and kept up to date by \link{addClusters} and \link{replaceClusters}.
}

\subsection{Biplot of the variables}{
With biplot, the object also holds \code{$vectors}, which places variables on the planes of the scattergram so that they can be read next to the cases. It is a list with one entry per plane, named as the selector of the graph names it (as in \code{S$vectors$PCA}). Unlike \code{$clusters}, it depends on the plane alone. Each entry is a list holding origin, the (weighted) centroid of the cases on that plane, and items, a data frame with one row per quantitative variable and one per category of each qualitative variable. Its columns are variable; category (empty for a quantitative variable); type, "vector" for a quantitative variable and "point" for a category; role, "active" or "supplementary"; x and y, always read from origin; fit, the share of the variance of the variable (or of the 0/1 indicator of the category) that the plane accounts for; and n, the (weighted) number of cases. The active variables of an MCA are taken as qualitative; any other variable, those of a FAMD included, is quantitative when the node table would hold it as a number.

For a vector, x and y are the coefficients of the (weighted) regression of the standardized variable on the two coordinates of the plane as drawn, so that the standardized value of a case is approximated by the inner product of (x, y) and the position of the case from origin. On the plane of two principal components with scaleAxes=TRUE and no weights, they are the loadings, that is, the correlations of the variables with the components (fit being then the communality); with scaleAxes=FALSE, the eigenvectors; and on a plane of rotated components, the rotated ones. The formula holds for oblique axes too, as when observed variables are plotted (see xaxis and yaxis). For a point, x and y are the (weighted) mean position of the cases holding the category: on the first plane of an MCA with scaleAxes=TRUE, these are the usual principal coordinates of the categories (the barycentric relation of correspondence analysis), up to the way the axes are standardized. Neither x nor y is rescaled to fit the cloud of cases, which is left to whoever draws them. The origin need not be (0, 0): surScat standardizes its axes without weights, and an observed variable keeps its own units.

They are computed on the cases, before patterns collapses them, maxN draws a sample of them and jitter moves them, none of which changes them. They are given for the main plane and for those added by layouts. Those of "tsne", "umap" and "nmf" hold the category points alone, as a straight arrow would mean nothing on them, and get no entry when no variable of the biplot is qualitative. The mean position of the cases of a category rests on no linear reading of the plane, just as the centroid of a group does not, though it may fall where there are no cases when these lie in several areas; there fit only tells how far off the centre of the cloud that position is. \link{addAxes} adds them to its planes when their coordinates are given for every case, and \link{layoutsAlign} moves them along with their planes. A plane whose two axes cannot tell directions apart (one is constant, or they are collinear) gets none. To place planes added later, the object keeps the variables of the cases in the attribute "biplotData". The graph draws \code{$vectors} on the plane being shown: an arrow for every quantitative variable, solid if active and dashed if supplementary, all of them rescaled by the same factor to fit the cloud of cases, and a labelled marker at the position of every category, that of an MCA included. A button shows or hides them, and they are not drawn while a variable is chosen as an axis in the graph.
}

\subsection{Tables}{
\link{scatTables} returns the figures behind the graph as data frames: the centroids and means of the groups, the vectors and category points of the biplot, and the loadings of the variables on every factor extracted (the discrimination measures in an MCA or a FAMD), which the object keeps in its attribute "loadings".
}

\subsection{Planes and clusterizations from looking4clusters}{
Further planes and clusterizations can be obtained from \link{looking4clusters} with the arguments layouts and clusters. They are added to the plane and to the k-means groups that surScat draws, never put in their place: the main plane is still the one stated by type, xaxis and yaxis, and the selector of the graph offers the others next to it. looking4clusters works on the same cases as the k-means of surScat, one row each, but on the active variables as they come: the quantitative ones unstandardized (so its "pca" differs from the PCA of surScat, which standardizes them) and the qualitative ones as a matrix of 0/1 indicators (with mixed data, the quantitative ones are divided by their standard deviation, without centring, so that their units do not settle the distances). When the nodes are patterns, its results are collapsed as \link{addAxes} and \link{addClusters} collapse them; when maxN has drawn a sample, only the cases of the nodes drawn are kept. Case weights are not taken into account by looking4clusters, whose methods accept none. The same holds for the latent models clusters may also ask for: a latent profile analysis (LPA) when the active variables are quantitative, and a latent class analysis (LCA) when they are qualitative, which take the active variables as they come too, and whose classes are added in the same way. Once more than one plane is held, each one keeps the titles of its own axes in the graph (as "F1 (23.5\%)", "PC1" or "UMAP2", followed by suffix in an aligned plane), unless axesLabels is stated, which then serves for every plane.
}
}
\value{
This function creates a netCoin object and, if stated, a folder in the computer with an HTML document named index.html which contains the produced graph. This file can be directly opened with your browser and sent to a web server to work properly.

When nclusters holds "auto", the object carries an attribute "clusterIndex": a data frame with one row per number of groups weighed, holding that number (k), the value of the index (in a column named after clusterIndex) and whether it was the one chosen (optimal).
}

\usage{
surScat(data, variables=names(data), active=variables, columns=NULL,
        patterns=FALSE, vPatterns=variables, weight=NULL, seed=2020, maxN=2000,
        jitter=0, type=c("mca", "pca", "famd"), xaxis=NULL, yaxis=NULL, scaleAxes=TRUE,
        nfactors=2, critFactors=0, layouts=NULL, suffix=NULL, alignTo=NULL,
        nclusters=2, clusterOn=c("factors", "variables"), scaleClusters=NULL,
        nstart=25, clusterIndex=c("ch", "silhouette", "bic"), sortClusters=TRUE,
        clusters=NULL, force_execution=FALSE, biplot=FALSE, ...)
}
\arguments{
  \item{data}{a data frame.}
  \item{variables}{a vector of variables included in the previous data frame. Only the cases complete over all of them (and over weight) are analysed, and it defaults to every column of the data frame, which on a survey with filtered questions may leave few cases or none: it is therefore best stated. When less than half the cases are complete, a warning names the variables missing the most; when fewer than two are, it is an error.}
  \item{active}{a vector of active variables used to compute the coordinates.}
  \item{columns}{order of the columns of the resulting node data frame. NULL (default) orders them as the vPatterns variables (only when vPatterns has been explicitly stated, since it defaults to every variable), the n column of pattern counts, the active variables, the remaining ones (n is placed right after the active variables instead when the vPatterns block is empty), the k-means group columns, the ntext column and the name column, after which \link{netCoin} appends the fx and fy coordinates of the scattergram. A character vector places the columns it names first, in the stated order, and keeps every remaining column behind them in the default order, so no column is ever dropped. Such a vector may also contain the reserved names _vpattern, _actives, _others and _nclusters, which are expanded, where they are stated, into the vPatterns variables, the active variables, the variables which are neither of them, and the k-means group columns respectively. A column named twice (by itself and within a block) is kept at its first position. Names which are not a column of the node data frame are ignored with a warning.}
  \item{patterns}{if TRUE, cases sharing the same response pattern in vPatterns are collapsed into a single node, whose size represents the number of supporting cases (or the sum of their weights): a column n is added to the nodes and used as size argument of \link{netCoin} (unless another size is stated). In addition, a column ntext with an HTML description of each pattern (the values of its vPatterns variables plus its number of cases) is generated and passed as ntext argument of \link{netCoin}, unless another ntext is stated. Coordinates, k-means clustering and the eigenvalue-based factor selection are always computed case by case, exactly as when patterns=FALSE; collapsing only affects how the resulting node table is built afterwards: each pattern is plotted at the (weighted) mean position of its cases, variables outside vPatterns take their (weighted) mean if quantitative or their (weighted) mode if qualitative, and the k-means group columns list every distinct group reached by the pattern's cases, separated by "|" (a single value if all its cases share the same group). Recommended for MCA with few qualitative variables, where cases pile up on a small number of distinct positions. Automatically set to TRUE if vPatterns is stated.}
  \item{vPatterns}{a subset of variables defining the response pattern used to collapse cases when patterns=TRUE (or is implied by stating vPatterns). Defaults to variables, i.e. cases are collapsed only if they agree on every variable. Stating a subset collapses cases sharing a pattern on just those variables: the remaining variables (including active ones) and the k-means group columns are then summarized as described under patterns, and the ntext description is restricted to just the vPatterns variables.}
  \item{weight}{a numeric vector of case weights, or the name of a column of the data frame containing them (this column is then excluded from variables). Weights are used to compute the MCA or PCA coordinates (weighted category masses in MCA, weighted correlations in PCA), so the axes represent the weighted structure of the data. The k-means clustering is then computed on these weighted coordinates without further weighting. When patterns collapses cases (see patterns and vPatterns), weights are also used for the mean/mode summaries and for the case count of each pattern. Whatever is later computed over the nodes counts each one for what it weighs: the centroids and means of \code{$clusters} and \code{$clusterMeans}, the n of the centroids given by \link{scatTables} and, unless their own weights argument states otherwise, \link{layoutsDist}, \link{layoutsAlign} (the planes aligned by suffix included), \link{clusterMatch} and \link{clusterAgree}. Where there is no map from cases to patterns to work those weights out from, because the nodes are cases or maxN has drawn a sample, the object keeps them in the attribute "nodeWeight", one value per node drawn: the weight of its case or, for a pattern, the (weighted) number of its cases, which a sample of the patterns of an unweighted analysis keeps too. Axes are standardized (see scaleAxes) without weights. NULL (default) performs an unweighted analysis.}
  \item{seed}{random seed for reproducible k-means clustering, row sampling and jitter, and also for the methods of \link{looking4clusters} (see layouts and clusters), each of which starts from it. The RNG state of the session is restored on exit. Use NULL to avoid setting a seed.}
  \item{maxN}{maximum number of nodes to draw. A scattergram of more nodes than this, whether cases or patterns, is capped by drawing maxN of them at random, reproducibly for a given seed. The node table then holds that sample and nothing else, so a clusterization or a pair of coordinates computed on the whole data no longer lines up with it: \link{addClusters} and \link{addAxes} report the mismatch rather than guess, and the way to add either is to compute it on the node table of the resulting object. Raise maxN above the number of cases, or patterns, to keep them all.}
  \item{jitter}{amount of random noise added to the coordinates before plotting, expressed as a fraction of the range of each axis (e.g. .02 = 2 percent; TRUE is a shortcut for .02). It only spreads the points visually: clusters and coordinates are computed on the exact positions. It can be combined with patterns to separate patterns differing only in non active variables, and it is particularly useful when an axis holds a discrete observed variable (see xaxis and yaxis), whose few distinct values pile the cases up into columns.}
  \item{type}{Factorial type: mca for qualitative active variables, pca for quantitative active variables, and famd for active variables of both kinds (see Details). If not stated, it is chosen automatically: pca if all the active variables are quantitative, mca otherwise. famd is therefore only used when asked for.}
  \item{xaxis, yaxis}{what is plotted on the horizontal and on the vertical axis. NULL (default) plots the first and the second factor respectively. A factorial dimension can be stated as a number or as a name such as "F3" or "PC2" (any of these prefixes is accepted whatever the type of analysis), so that yaxis=3 plots the first factor against the third one. The name of a variable of the data frame plots that observed variable instead: it must be quantitative or an ordered factor, since placing a nominal variable on an axis would impose an arbitrary order on its categories. Should a column of the data frame be named like a factorial axis, the column prevails. A variable stated here does not need to be included in variables, as it is added to them: it thus takes part in the complete-cases filter and appears in the node table as an illustrative variable. It may also be an active one, although a variable is then plotted against factors it has itself helped to build. Optionally, either argument accepts a second element, TRUE or FALSE, stating whether that axis is to be standardized (see scaleAxes), as in xaxis=c("age", TRUE) or yaxis=c("F1", FALSE); c() turns such a pair into a character vector, which is read back correctly, but list("age", TRUE) is accepted as well. Note that combining an observed axis with patterns=TRUE plots each pattern at the (weighted) mean of that variable over its cases, unless the variable is itself part of vPatterns.}
  \item{scaleAxes}{if TRUE (default), the plotted factorial axes are each expressed in standard-deviation units (mean 0, sd 1), equivalent to dividing by the square root of their eigenvalue. Both MCA and PCA coordinates already have mean 0, so this only rescales their spread, making the two axes comparable and independent of how much variance/inertia they capture. Points are not bounded to any fixed range: their spread only follows the usual properties of a standardized variable. FALSE keeps the raw MCA/PCA coordinates, whose scale grows with the eigenvalue of each axis. An axis holding an observed variable (see xaxis and yaxis) is not affected: it keeps its own units, which would otherwise be lost. Both defaults can be overridden axis by axis with the second element of xaxis and yaxis.}
  \item{nfactors}{when clusterOn="factors", the maximum number of MCA/PCA factors considered for clustering (critFactors then selects how many of these are actually used, at least 1). It only affects clustering: the scattergram plot itself always uses the factors stated by xaxis and yaxis (the two first ones by default), regardless of clusterOn, nfactors or critFactors. Ignored (with a warning if set explicitly) when clusterOn="variables".}
  \item{critFactors}{when clusterOn="factors", a factor among the first nfactors is used for clustering only if its eigenvalue exceeds critFactors times the mean eigenvalue of the full factorial spectrum. This generalizes Kaiser's rule (eigenvalue above average) to MCA and FAMD, whose eigenvalues are not on the same scale as PCA's: critFactors=1 reproduces the classic Kaiser criterion in (unweighted or weighted) PCA, since the mean eigenvalue of a correlation matrix is always 1, while in MCA it adapts to the actual inertia scale of the analysis. The default, 0, applies no filtering, so all nfactors factors are used. At least one factor is always used. Ignored (with a warning if set explicitly) when clusterOn="variables".}
  \item{layouts}{dimensionality reductions computed by \link{looking4clusters} and added as further planes: any of "pca", "tsne", "cmds" (or "mds"), "nmf" and "umap", in the order they are to be offered. The plane of "pca" is offered as "cPC", its axes cPC1 and cPC2: it is computed on the covariances of the active variables as they come (or of the 0/1 indicators of qualitative ones), so it is told apart from the PCA plane surScat draws from the standardized variables. As surScat does with its own factors, the axes of "pca" and "cmds" are labelled with the percentage of variance (or inertia, over the positive eigenvalues for cmds, whose canberra distance is not euclidean) each one holds. TRUE asks for all of them. NULL (default) adds none. surScat draws no links, so the network layouts accepted by \link{netCoin} ("fo", "la"...) do not apply to it: they are ignored with a warning. tsne, nmf and umap need the packages Rtsne, NMF and uwot respectively; nmf only accepts non-negative data, so it suits the 0/1 indicators of qualitative variables, but not quantitative variables holding negative values. Unlike the factorial axes, those of tsne and umap have no meaning of their own: only the proximity between points can be read.}
  \item{suffix}{a string. Every plane added by layouts is also offered aligned by Procrustes rotation to the main plane, under its own name followed by this suffix, so that both its original and its aligned version can be seen (see \link{layoutsAlign}). NULL (default) adds no aligned plane.}
  \item{alignTo}{NULL (default), or the name or the index of the plane the planes of suffix are aligned to by Procrustes rotation, in place of the main plane, so that they are read in its orientation. The name is that of a plane as the selector shows it ("varimax 1-3", "umap"...) or of a rotation asked for in layouts ("varimax", "quartimax", "equamax"), which stands for the first pair of its components. A plane not found is warned of and the main plane is used. The plane aligned to is not repeated, and the main plane is aligned too.}
  \item{nclusters}{number of clusters for k-means (2 by default, or 0 when both xaxis and yaxis are variables of the data frame rather than factorial axes). It can be a vector, in which case one group variable is added per value, in the order stated, the last one being the main solution: the one that colors the graph and describes each case. It may also hold "auto", for the number of groups to be chosen by clusterIndex. On its own, nclusters="auto" weighs from 2 to 10 groups and keeps only the chosen solution; next to a range, as in nclusters=c("auto", 2:6), it weighs the numbers of that range and keeps a group variable for each of them, in the order stated; the chosen one, wherever it stands, is the main solution and colors the graph. Numbers of groups reaching the number of distinct cases are left out, and so is 1, which never gets a group variable of its own, as a single group is no clustering and its constant variable could not be used by any statistic of the page. A 1 stated next to "auto" is left out with a warning, except under clusterIndex="bic", whose BIC does weigh it (and appears as k=1 in the attribute "clusterIndex"): if it is the lowest, the cases are better described by no groups at all, and the graph is drawn with every case in the same color (unless color states a variable). nclusters=1 on its own makes no groups, as nclusters=0 does. The values of the index for every number of groups weighed are kept in the attribute "clusterIndex" of the resulting object (see Value). nclusters=0 makes no groups at all: the plane is drawn alone, every case takes the same color unless color states a variable, the description of each case gives only its place on the two axes, and the methods asked for by clusters are left out with a warning, as they take their numbers of groups from nclusters.}
  \item{clusterOn}{what k-means clusters on: "factors" (default) uses a selection of the MCA/PCA factorial coordinates (see nfactors and critFactors). "variables" uses the active variables instead (their dichotomized indicators for mca, their standardized values for pca, and both for famd), so groups reflect the full active variable space rather than only the extracted factors. nfactors and critFactors are ignored in this case, with a warning if they are explicitly set.}
  \item{scaleClusters}{whether the columns k-means clusters on are each standardized (mean 0, sd 1) beforehand, so that every one of them has the same say in the distances. NULL (default) decides it by what is being clustered: TRUE for factorial coordinates, and also for the active variables of a pca, which come standardized anyway; FALSE for the dichotomized indicators of an mca, alone or next to the standardized variables of a famd (clusterOn="variables"). TRUE and FALSE force it either way.

Standardizing matters because k-means weighs each column by its own spread. On raw factorial coordinates a dominant first factor cuts the groups along itself alone, and they then read as bands on a plot whose axes are standardized (see scaleAxes), which is why TRUE suits them.

Dichotomized indicators are the opposite case. Standardizing one held by a proportion p of the cases turns a "yes" into sqrt((1-p)/p) standard deviations, so a category held by 2\% of the sample weighs seven times more than a balanced one, and squared distances add up over categories: the groups end up singling out the few cases holding a rare category. Left raw, the squared distance between two cases is the number of categories they differ in, which is the usual metric for qualitative data.

Note that FALSE on factorial coordinates reproduces the behaviour of versions previous to this argument.}
  \item{nstart}{number of random starts of the k-means algorithm, 25 by default. k-means only converges to a local optimum, the one its starting centres lead to, so it is run this many times and the best of those runs is kept. A single start (nstart=1, the behaviour of versions previous to this argument) reaches a clearly worse grouping in about one out of five runs, without any sign of it. Raising it costs proportionally more computing time, which is nonetheless a small part of the whole call.}
  \item{clusterIndex}{the index by which nclusters="auto" chooses the number of groups: the one with the highest value of "ch" or "silhouette", or with the lowest value of "bic". "ch" (default) is the Calinski-Harabasz index, the between-group variance over the within-group variance, each divided by its degrees of freedom; it comes straight out of k-means, so it adds no computing time. "silhouette" is the mean silhouette width of the cases (package cluster), which compares the distance of every case to its own group with its distance to the nearest other group; it needs every distance between cases, so beyond 2000 cases it is computed on a random sample of 2000 of them. 

Both judge the groups on all the active variables, whatever space k-means clusters on (see clusterOn): standardized for type="pca", both ways, according to their kind, for type="famd", and as the 0/1 indicators of their categories for type="mca", where the squared distance between two cases is the number of categories in which they differ. That is, k-means still makes its groups on the factors by default, but the number of groups is the one that best separates the cases on everything that was measured, not only on the plane. Judged on the factors themselves, the indices would mislead: a few factors make a low-dimensional space which, short of clear-cut groups, can be cut ever finer for an ever better index, so that the largest number of groups weighed would nearly always be chosen; with qualitative variables this is worse still, as the cases pile up on a few points of the plane. A cut that only splits the plane gains nothing on the whole of the active variables. Mind that this judge tends, on the contrary, to prefer few groups, often 2, when the data hold no clear structure. With clusterOn="variables" k-means clusters and the indices judge on the same variables. Neither index takes case weights into account, as k-means does not either.

 "bic" (or "BIC") is the Bayesian information criterion of the latent model that suits the active variables (see clusters): a latent profile analysis for type="pca", estimated by package mclust, or a latent class analysis for type="mca", estimated by package poLCA. It is the usual criterion for the number of classes of such models and it may also choose a single group. The number it chooses is the one of every method, the k-means of surScat included. Should the package be missing, or the model fail for every number of groups, Calinski-Harabasz is used instead, with a warning, being the index of k-means closest to it: both rest on the within-group variance, which governs the likelihood of a mixture of spherical normal distributions, of which k-means is the limiting case. Ignored unless nclusters holds "auto".}
  \item{sortClusters}{if TRUE (default), the clusters of each k-means solution are renumbered so that group 1 is the one whose (weighted) mean on the horizontal axis is the lowest, group 2 the next one, and so on. k-means numbers its clusters after its own initialization, which is arbitrary, so this is what gives a meaning to the order of the group columns, which are ordered factors. The axis it sorts on is the one actually plotted, that is, the first factor unless xaxis states an observed variable, so that the numbering always follows what the reader sees. It applies as well when clusterOn="variables". Only the numbering changes: the partition of the cases is exactly the same. FALSE keeps the numbering produced by k-means, as previous versions did for a given seed.}
  \item{clusters}{clustering methods whose groups are added as further columns: any of "pam", "hclust" and "kmeans" of \link{looking4clusters}, the latent models "lpa" and "lca", and the community detection methods of \link{addCommunities},
by name or code, such as "louvain" or "walktrap". TRUE asks for all of the first and for the latent model that suits the active variables, provided its package is installed: a latent profile analysis (package mclust, with equal variances and no covariances, model "EEI") for type="pca", or a latent class analysis (package poLCA, estimated 5 times over from random starts, the best being kept) for type="mca". Stated by name, a latent model that does not suit the active variables, or whose package is missing, is left out with a warning; so is a number of groups for which it cannot be estimated. Their columns are named in capitals, as in "LPA(3)" or "LCA(3)". The k-means of looking4clusters is not a copy of surScat's own: it works on the active variables as they come (see the Description), not on the standardized factorial coordinates, and it is started once, whereas surScat starts its own nstart times. Only the numbers of groups stated by nclusters are kept, in the same order, and each column is named after its method and its number of groups, as in "pam(3)". pam and hclust need the packages fpc, cluster and dendextend. The communities are added just as \link{addCommunities} adds them with its default arguments, over the active variables and taking \code{seed} and \code{sortClusters}: their number of groups does not depend on nclusters, and a method which fails is left out with a warning. To state \code{k}, \code{minL} or any other argument of theirs, call \link{addCommunities} on the object instead. NULL (default) adds none.}
  \item{force_execution}{looking4clusters leaves out pam, hclust and cmds when there are more than 5000 cases, since they need the whole matrix of distances between them, and says so with a warning. TRUE computes them anyway.}
  \item{biplot}{variables to place on the planes next to the cases, kept in \code{$vectors} (see Details): FALSE (default) or NULL for none, TRUE for the active variables, or the names of any of the variables, those which are not active being treated as supplementary ones. The names must be among variables.}
  \item{...}{Any \link{netCoin} argument. color, in particular, states a column of the node table to color the cases by, in place of the main k-means solution, whose group columns are kept all the same.}
}
\references{
  Pagès, J. (2004). Analyse factorielle de données mixtes.
  \emph{Revue de Statistique Appliquée}, \bold{52}(4), 93-111.

  Escobar, M. and Martinez-Uribe, L. (2020)
  Network Coincidence Analysis: The \code{netCoin} \code{R} Package.
  \emph{Journal of Statistical Software}, \bold{93}, 1-32.
  \doi{10.18637/jss.v093.i11}.
}
\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}
\examples{
# A data frame with two variables Gender and Opinion
frame<-data.frame(Gender=c(rep("Man",3),rep("Woman",3)),
                  Opinion=c("Yes","Yes","No","No","No","Yes"))
surScat(frame) # network object

# PCA example: quantitative active variables, clustered on those variables
# (not on the two plotted PCA axes), shaped by a non-active variable
data(iris)
surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
        shape="Species", nclusters=2:3, clusterOn="variables")

# An observed variable on the horizontal axis, read against the second component,
# and the first component against the third one
surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
        xaxis="Petal.Width", shape="Species")
surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
        yaxis="PC3", shape="Species")

# The number of groups chosen by the Calinski-Harabasz index among 2 to 6, keeping
# every solution, and the values of the index
S <- surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
             shape="Species", nclusters=c("auto", 2:6))
S
attr(S, "clusterIndex")

# The active variables and a supplementary one on the plane, and on that of its
# varimax rotation
V <- surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
             shape="Species", layouts="varimax",
             biplot=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width", "Species"))
V$vectors
V$vectors$PCA$items

# Mixed data: four quantitative variables and a qualitative one, all of them active
M <- surScat(iris, type="famd", shape="Species", biplot=TRUE)
scatTables(M, "loadings")

# Further planes and clusterizations from looking4clusters: the PCA of the raw (not
# standardized) variables and a UMAP, each also aligned to the main plane (suffix),
# and the kmeans, pam and hclust groups of looking4clusters for the same numbers of
# groups as the k-means of surScat
\donttest{
if(requireNamespace("uwot", quietly=TRUE) && requireNamespace("fpc", quietly=TRUE) &&
   requireNamespace("cluster", quietly=TRUE) && requireNamespace("dendextend", quietly=TRUE)) {
  surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
          shape="Species", nclusters=2:3, layouts=c("pca", "umap"), clusters=TRUE,
          suffix="'")
}

# Qualitative active variables: looking4clusters works on their 0/1 indicators,
# which suit nmf. clusters may also name only some of its methods.
data(ess)
if(requireNamespace("Rtsne", quietly=TRUE) && requireNamespace("NMF", quietly=TRUE) &&
   requireNamespace("fpc", quietly=TRUE) && requireNamespace("cluster", quietly=TRUE) &&
   requireNamespace("dendextend", quietly=TRUE)) {
  surScat(ess, variables=c("Gender", "Age", "Social participation",
                           "Political participation"),
          weight="cweight", patterns=TRUE, nclusters=3,
          layouts=c("tsne", "nmf", "mds"), clusters=c("hclust", "kmeans"), suffix="*")
}

# Latent profiles (LPA) of the quantitative active variables, next to the k-means
# groups, for 2 to 4 profiles
if(requireNamespace("mclust", quietly=TRUE)) {
  P <- surScat(iris, active=c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"),
               shape="Species", nclusters=2:4, clusters="lpa")
  P
  table(P$nodes$Species, P$nodes[["LPA(3)"]])
}

# Latent classes (LCA) of the qualitative active variables, their number chosen by the
# BIC of the latent class model among 1 to 4, which then sets that of k-means too
# (one class adds no group variable, but the BIC weighs it)
if(requireNamespace("poLCA", quietly=TRUE)) {
  L <- surScat(ess, variables=c("Gender", "Age", "Social participation",
                                "Political participation"),
               weight="cweight", patterns=TRUE, nclusters=c("auto", 1:4),
               clusterIndex="bic", clusters="lca")
  L
  attr(L, "clusterIndex")
}
}
}

