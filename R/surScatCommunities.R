## communityAlgorithms ----
# The community detection methods addCommunities offers, keyed by the same two-letter code
# the community argument of netCoin takes, so that both name them alike. The full name is
# what the cluster column is called, in the "method(k)" style the other clusterizations of a
# scattergram follow, so that a louvain of five groups reads "louvain(5)".
# maxNodes is how large a network each one can still be asked about. A case-by-case
# network of cases holds one node per case, that is thousands of them, and the cost of
# these methods does not grow alike: cluster_louvain answers on thousands in seconds, while
# cluster_optimal is exponential and gives up inside igraph well below a thousand. The cap
# is stated per method so that the refusal names a number the method can actually meet,
# rather than letting igraph fail deep inside with a message about none of this.
# random marks the four which draw on the random number generator, and so answer differently
# on the same network from one run to the next: louvain, leiden and label propagation sweep the
# nodes in a random order, and spinglass anneals from a random state. The other five are determinate.
# Only these four need the seed, but it is set for all of them alike, since a method may be
# given the generator by igraph for a reason this list does not know about.
# fun takes the network and the similarities of its links. Edge betweenness is the one which
# leaves them out: igraph reads its weights as distances, the reverse of what a similarity
# says, and picks the cut of its tree with the same weights, so no transformation of them is
# right for both.
communityAlgorithms <- list(
  ed = list(name="edgeBetweenness", maxNodes=300, random=FALSE,
            fun=function(g, w) igraph::cluster_edge_betweenness(g, weights=NULL)),
  fa = list(name="fastGreedy",      maxNodes=Inf,  random=FALSE,
            fun=function(g, w) igraph::cluster_fast_greedy(g, weights=w)),
  la = list(name="labelProp",       maxNodes=Inf,  random=TRUE,
            fun=function(g, w) igraph::cluster_label_prop(g, weights=w)),
  ld = list(name="leiden",          maxNodes=Inf,  random=TRUE,
            fun=function(g, w) igraph::cluster_leiden(g, objective_function="modularity",
                                                      weights=w)),
  le = list(name="leadingEigen",    maxNodes=Inf,  random=FALSE,
            fun=function(g, w) igraph::cluster_leading_eigen(g, weights=w)),
  lo = list(name="louvain",         maxNodes=Inf,  random=TRUE,
            fun=function(g, w) igraph::cluster_louvain(g, weights=w)),
  op = list(name="optimal",         maxNodes=100,  random=FALSE,
            fun=function(g, w) igraph::cluster_optimal(g, weights=w)),
  sp = list(name="spinglass",       maxNodes=2000, random=TRUE,
            fun=function(g, w) igraph::cluster_spinglass(g, weights=w)),
  wa = list(name="walktrap",        maxNodes=Inf,  random=FALSE,
            fun=function(g, w) igraph::cluster_walktrap(g, weights=w))
)


## communityCode ----
# Reduce one community method to its two-letter code, accepting the code itself ("lo"), the
# igraph name ("louvain", "cluster_louvain", "fast_greedy"), the name this file gives it or
# an unambiguous beginning of that name ("walk"). Matching on the first two letters alone
# would read "leiden" as leading eigenvector. "leiden_eigen" is still taken for the latter,
# as the help of netCoin used to call it so. Unlike the congloControl of
# rD3plot, which warns and falls back to no communities at all, an unreadable method stops:
# it was asked for by name and dropping it silently would leave the caller with fewer
# columns than requested and no clue why.
communityCode <- function(method) {
  if(!is.character(method) || length(method) != 1 || is.na(method))
    stop("each community method must be a single name")
  key <- gsub("_", "", sub("^cluster_", "", tolower(method)))
  if(key %in% names(communityAlgorithms)) return(key)
  if(key == "leideneigen") return("le")
  full <- vapply(communityAlgorithms, function(a) tolower(a$name), character(1))
  found <- pmatch(key, full)
  if(!is.na(found)) return(names(full)[found])
  stop("\"", method, "\" is not a community detection method. Available: ",
       paste0(names(communityAlgorithms), " (", vapply(communityAlgorithms,
              function(a) a$name, character(1)), ")", collapse=", "))
}


## communityClusters ----
# Tell apart, among the methods the argument clusters of surScat names, those of community
# detection, which addCommunities runs, from the rest, which l4cClusters reads. Answers their
# codes and what is left, the latter untouched.
communityClusters <- function(clusters) {
  if(!is.character(clusters)) return(list(codes=character(0), rest=clusters))
  others <- c(l4cMethods, "lpa", "lca")
  codes <- vapply(clusters, function(m)
    if(tolower(m) %in% others) NA_character_
    else tryCatch(communityCode(m), error=function(e) NA_character_),
    character(1), USE.NAMES=FALSE)
  list(codes=unique(codes[!is.na(codes)]), rest=clusters[is.na(codes)])
}


## surScatCommunitiesAdd ----
# Add to a scattergram the communities the argument clusters of surScat asks for, just as a
# call to addCommunities would. A method which fails is reported and left out, so that it does
# not cost the scattergram: they are asked for all at once, which builds the network a single
# time, and one by one only when that fails.
surScatCommunitiesAdd <- function(scatObj, codes, seed=NULL, sort=TRUE) {
  add <- function(obj, community)
    addCommunities(obj, community=community, seed=seed, sort=sort)
  together <- tryCatch(add(scatObj, codes), error=function(e) NULL)
  if(!is.null(together)) return(together)
  for(code in codes)
    scatObj <- tryCatch(add(scatObj, code), error=function(e) {
      warning("clusters: ", communityAlgorithms[[code]]$name, " left out: ", conditionMessage(e),
              call.=FALSE)
      scatObj
    })
  scatObj
}


## calinskiHarabasz ----
# The between-group over the within-group variance of the rows of X, each divided by its degrees
# of freedom, as surScat weighs its numbers of groups. NA when it is not defined: fewer than two
# groups, or as many groups as rows.
calinskiHarabasz <- function(X, groups) {
  n <- length(groups)
  g <- match(groups, unique(groups))
  k <- max(0L, g)
  if(k < 2 || n <= k) return(NA_real_)
  means <- rowsum(X, g)/tabulate(g, k)
  total <- sum(sweep(X, 2, colMeans(X))^2)
  within <- sum((X - means[g, , drop=FALSE])^2)
  ((total - within)/(k-1))/(within/(n-k))
}


## lumpCommunities ----
# Gather into one residual group the communities holding fewer cases than minSize, read as a
# proportion of the cases when below 1 and as a count of them otherwise. A correlation
# network of cases leaves isolated nodes behind, and each of them comes out of igraph as a
# community of its own, so without this a scattergram of three readable groups reports
# dozens and runs into maxGroups.
# maxCommunities caps how many groups come out of all this, by size rather than by rule: what
# minSize cannot foresee is how many communities will clear it, and a legend has room for so
# many. The two criteria gather into the same residual group, and a community falling to
# either of them ends up there.
# Answers the renumbered assignments, the number of the residual group (NA when every
# community was large enough) and what was gathered, for the message to the caller.
lumpCommunities <- function(membership, minSize, maxCommunities=NULL) {
  n <- length(membership)
  # Read as a proportion, the threshold falls to one on few cases, and a threshold of one
  # gathers nothing, since every community holds at least one case. That is where the
  # isolated cases are most of them, so the proportional reading keeps a floor of two: a
  # community of a single case is not a group. An outright count is taken as it is, so that
  # minSize=1 still means that every community is to be kept apart.
  # Both readings round up, so that a community of fewer cases than minSize is gathered
  # whatever minSize is: truncating a count instead kept communities of two on minSize=2.9.
  threshold <- if(minSize < 1) max(2L, as.integer(ceiling(minSize*n))) else as.integer(ceiling(minSize))
  sizes <- table(membership)
  big   <- names(sizes)[sizes >= threshold]
  if(!length(big))
    stop("every community holds fewer than ", threshold, " cases, so all of them would be ",
         "gathered into the residual group. Lower minSize, or make the network denser, by ",
         "lowering minL or raising k, so that its communities are larger.")

  # Big ones first, by decreasing size; sort=TRUE renumbers them by coordinate afterwards
  ordered <- names(sort(sizes[big], decreasing=TRUE))
  nSmall  <- length(sizes) - length(big)

  # The cap counts the groups of the legend, the residual one among them: asked for five with
  # something left over, four communities are kept apart and the fifth group is the residual.
  # Nothing is cut when the groups already fit, so a cap of five over four communities and no
  # residual leaves the four alone rather than making a fifth group out of nothing. The cut
  # runs over the communities minSize already found large enough, which reach this point
  # sorted by decreasing size, so what it drops is always the smallest of them.
  nRanked <- 0L
  if(!is.null(maxCommunities) && length(ordered) + (nSmall > 0L) > maxCommunities) {
    keep    <- as.integer(maxCommunities) - 1L
    nRanked <- length(ordered) - keep
    ordered <- ordered[seq_len(keep)]
  }

  map <- stats::setNames(seq_along(ordered), ordered)
  out <- unname(map[as.character(membership)])
  lumped <- is.na(out)
  restNum <- NA_integer_
  if(any(lumped)) {
    restNum <- length(ordered) + 1L
    out[lumped] <- restNum
  }
  list(clusters = out,
       rest     = restNum,
       nGroups  = max(out),
       nLumped  = sum(lumped),
       nSmall   = nSmall,
       nRanked  = nRanked,
       threshold= threshold)
}


## neighbourNetwork ----
# Network of shared nearest neighbours between cases. Each case takes as neighbours the k most
# like it by measure, and two cases are linked by the Jaccard index of their neighbourhoods,
# those below 1/15 left out, as Seurat does.
#
# The nodes are the distinct rows of D, the profiles of answers: in a survey many cases answer
# alike, and case by case they would have only their copies for neighbours. So k counts
# profiles, each link weighs the cases it joins, and the links among identical cases are a loop
# on their node, which gives the modularity the network of cases would have. Every profile as
# near as the k-th counts as a neighbour, so that ties are not settled by the order of the data.
# A profile with no likeness to speak of (at the average on every variable for the cosine,
# constant for a correlation) is left isolated.
#
# Answers the network and the node standing for every case.
neighbourNetwork <- function(D, k, measure="cosine") {
  D <- as.matrix(D)
  key <- do.call(paste, c(as.data.frame(round(D, 8)), sep="\r"))
  first <- !duplicated(key)
  profile <- match(key, key[first])
  U <- D[first, , drop=FALSE]
  m <- nrow(U)
  f <- tabulate(profile, m)
  if(m < 3) stop("at least three different profiles of answers are needed to take neighbours")
  if(k > m-1) {
    warning("k=", k, " exceeds the ", m-1, " other profiles of answers there are, so every ",
            "profile takes all of them as neighbours. Lower k.", call.=FALSE)
    k <- m-1
  }

  # distances between profiles, whose order is all that matters
  if(measure == "euclidean") d <- as.matrix(stats::dist(U))
  else if(measure == "kendall") d <- 1 - suppressWarnings(stats::cor(t(U), method="kendall"))
  else {
    if(measure == "spearman") U <- t(apply(U, 1, rank))
    if(measure != "cosine") U <- U - rowMeans(U) # a correlation is the cosine of centred rows
    size <- sqrt(rowSums(U^2))
    flat <- size <= 1e-12
    d <- 1 - tcrossprod(U/ifelse(flat, 1, size))
    d[flat, ] <- NA
    d[, flat] <- NA
  }
  d[is.na(d)] <- Inf
  diag(d) <- Inf
  A <- d <= apply(d, 1, function(x) sort(x, partial=k)[k]) + 1e-8 & is.finite(d)

  N <- A*1
  diag(N) <- 1
  common <- tcrossprod(N)
  size <- rowSums(N)
  W <- common/(outer(size, size, "+") - common)
  W[W < 1/15] <- 0
  W <- W*outer(f, f)

  nodes <- sprintf(paste0("%0", nchar(m), "d"), seq_len(m))
  at <- which(W > 0 & upper.tri(W), arr.ind=TRUE)
  edges <- data.frame(from=nodes[at[,1]], to=nodes[at[,2]], value=W[at])
  same <- which(f > 1)
  if(length(same))
    edges <- rbind(edges, data.frame(from=nodes[same], to=nodes[same],
                                     value=f[same]*(f[same]-1)/2))
  list(g=igraph::graph_from_data_frame(edges, directed=FALSE, vertices=data.frame(name=nodes)),
       profile=profile)
}


## addCommunities ----
# Add to a scattergram one cluster column per community detection method, taken from the
# network of similarities between its cases.
#
# The cases are compared with one another over the variables, and a link joins two cases which
# are alike: those above a threshold, minL, or each case and its k nearest. The communities of that network are then a grouping of cases, of the same shape as
# any other clusterization, and reach the node table through addClusters.
#
# The likeness is by default the cosine of the angle between the two cases, each variable
# centred on its mean and, with scale, divided by its standard deviation: two cases are alike
# when they depart from the average case in the same directions. A case is not centred on its
# own mean, as a correlation between cases would do. That mean changes when some variables are
# reversed and not others, and with it every similarity, so that the communities would hang on
# which end of each scale happens to be coded high.
#
# scatObj: a netCoin object returned by surScat
# data: the data frame the scattergram was drawn from. NULL takes the active variables of the
#       cases surScat analysed, which the object keeps in the attribute "communityData"
# variables: the variables the cases are compared over. NULL takes the active ones
# community: one or several methods, by code ("lo") or by name ("louvain")
# scale: divide each variable by its standard deviation before comparing the cases. On by
#        default, since over variables of unlike ranges the widest would settle the likeness
# method: how alike two cases are: "cosine", a correlation between them, or "euclidean", a
#         distance, which only neighbours can be taken by
# k: how many neighbours each case is linked with, instead of the threshold. See neighbourNetwork
# minSize: communities below this are gathered into a residual group. See lumpCommunities
# maxCommunities: how many groups may come out at most, the residual one among them. NULL
#                 leaves as many as clear minSize. See lumpCommunities
# maxNodes: how large a network a method may be asked about, overriding the ceiling each one
#           carries. NULL keeps those; a number waits for a method past what it can bear
# weight: passed to addClusters, where it weighs the mean coordinate each group is sorted by,
#         those of surScat by default. It does not weigh the similarities between cases
# seed: the random seed the methods are run from, so that a scattergram comes out the same
#       twice. 2020 as in surScat; NULL leaves the generator alone. See below
# nominal: which of the variables are nominal, each to enter as one indicator column per
#          category. It is the caller who says so: a labelled vector may as well hold a
#          scale as a nominal variable, and nothing in it tells them apart. MCA and FAMD
#          scattergrams are the exception, as surScat has already taken variables as nominal
# Every column added gets a row in the attribute "communityIndex", to compare methods and k
addCommunities <-function(scatObj, data=NULL, variables=NULL, community="lo",
                           scale=TRUE, method=c("cosine", "pearson", "kendall", "spearman", "euclidean"),
                           criteria="value", minL=0.3, maxL=Inf, pairwise=FALSE,
                           minSize=0.01, maxCommunities=NULL, name=NULL, sort=TRUE, weight=NULL,
                           maxGroups=25, maxNodes=NULL, seed=2020, nominal=NULL, k=NULL) {
  if(!inherits(scatObj, "netCoin"))
    stop("scatObj must be a netCoin object returned by surScat")
  held <- attr(scatObj, "communityData")
  if(is.null(data) && is.null(held))
    stop("data must be the data frame the scattergram was drawn from: this object does not ",
         "keep its cases")
  # The methods passed in the place of data, as in addCommunities(S, c("lo", "wa")), would
  # otherwise be read as a variable of one column and stop far away with a message about it
  if(!is.null(data) && !is.data.frame(data) && !is.matrix(data)) {
    if(is.character(data) && all(!is.na(data)) &&
       all(vapply(data, function(m) !inherits(try(communityCode(m), silent=TRUE),
                                               "try-error"), logical(1))))
      stop("data must be the data frame the scattergram was drawn from; the methods go in ",
           "community, as in addCommunities(scatObj, community=c(\"",
           paste(data, collapse="\", \""), "\"))")
    stop("data must be the data frame the scattergram was drawn from")
  }
  if(length(minSize) != 1 || is.na(minSize) || minSize <= 0)
    stop("minSize must be a proportion of the cases (below 1) or a count of them (1 or more)")
  if(!is.null(maxCommunities)) {
    if(length(maxCommunities) != 1 || !is.numeric(maxCommunities) || is.na(maxCommunities) ||
       maxCommunities < 2)
      stop("maxCommunities must be a count of two groups or more, the residual one among ",
           "them, or NULL to leave as many groups as clear minSize")
    # A cap of five and a half groups is a cap of five: unlike minSize, which rounds up so
    # that a community smaller than it is always gathered, a bound on a count of groups is
    # only honoured by rounding down
    maxCommunities <- as.integer(maxCommunities)
  }
  measures <- c("cosine", "pearson", "kendall", "spearman", "euclidean")
  measure <- measures[pmatch(tolower(method[1]), measures)]
  if(!is.null(k)) {
    if(length(k) != 1 || !is.numeric(k) || is.na(k) || k < 1 || k != round(k))
      stop("k must be a whole number of neighbours, 1 or more, or NULL to link the cases by minL")
    if(!missing(minL) || !missing(maxL) || !missing(criteria))
      stop("k links each case with its nearest neighbours, while minL, maxL and criteria ",
           "select the links by a threshold: state one way or the other")
  }
  # netCorr knows two more correlations, which only a threshold can select by
  if(is.na(measure) && (!is.null(k) || is.na(pmatch(tolower(method[1]), c("partial", "dcor")))))
    stop("\"", method[1], "\" is not an available method: ", paste(measures, collapse=", "))
  if(is.null(k) && identical(measure, "euclidean"))
    stop("a distance has no threshold to link the cases by: state k, the number of ",
         "neighbours of each")
  # The default of minL is a similarity. Read as a probability it would ask for p values of
  # at least 0.3 among those below maxL, leaving out the very links which are wanted
  if(missing(minL) && grepl("^p($|\\()", tolower(criteria[1]))) minL <- 0
  # A cosine has no statistic of its own to select the links by
  cosine <- identical(measure, "cosine")
  if(cosine && tolower(criteria[1]) != "value")
    stop("the cosine of two cases has no significance test, so criteria must be \"value\". ",
         "State method=\"pearson\" to select the links by \"", criteria[1], "\".")

  # Four of the methods draw on the random number generator, so without a seed the same
  # call answers differently from one run to the next: the communities move, their sizes
  # move with them, and which of them minSize gathers moves too, which reads as if minSize
  # itself were behaving erratically. The generator is left as it was found, as surScat
  # leaves it, so that seeding a scattergram does not seed whatever the caller does next.
  if(!is.null(seed)) {
    if(length(seed) != 1 || !is.numeric(seed) || is.na(seed))
      stop("seed must be a single number, or NULL to leave the random state as it is")
    if(exists(".Random.seed", envir=globalenv())) {
      oldseed <- get(".Random.seed", envir=globalenv())
      on.exit(assign(".Random.seed", oldseed, envir=globalenv()), add=TRUE)
    } else {
      # Only set.seed creates it, and the call may stop before reaching that
      on.exit(if(exists(".Random.seed", envir=globalenv(), inherits=FALSE))
                rm(".Random.seed", envir=globalenv()), add=TRUE)
    }
  }

  codes <- vapply(community, communityCode, character(1), USE.NAMES=FALSE)
  if(anyDuplicated(codes))
    stop("community holds the same method more than once: ",
         paste(unique(codes[duplicated(codes)]), collapse=", "))

  # The active variables are taken from the object when data is not stated, and are the default
  # ones when data holds them all. fromObject tells that the caller left it to the object what
  # to compare, and so how to read it
  fromObject <- is.null(data)
  if(fromObject) {
    data <- held$data
    if(is.null(variables)) variables <- names(data)
    outside <- setdiff(variables, names(data))
    if(length(outside))
      stop("the object keeps the active variables of the scattergram only, so data must be ",
           "stated to compare the cases over: ", paste(outside, collapse=", "))
  } else {
    data <- as.data.frame(data)
    if(is.null(variables)) {
      fromObject <- !is.null(held) && all(names(held$data) %in% names(data))
      variables <- if(fromObject) names(held$data) else names(data)
    }
  }
  missingVars <- setdiff(variables, names(data))
  if(length(missingVars))
    stop("variables not found in data: ", paste(missingVars, collapse=", "))
  # An MCA takes its active variables as categories, so they are compared as such, ordered
  # factors apart, which keep their order. When the caller states the variables of data, only
  # those which would otherwise be refused are taken as nominal
  if(is.null(nominal) && isTRUE(held$type %in% c("mca", "famd"))) {
    isNominal <- vapply(variables, function(v) {
      x <- data[[v]]
      if(is.ordered(x)) return(FALSE)
      is.factor(x) || is.character(x) || is.logical(x) ||
        # and so are those the analysis took as categories: every active one of an MCA, the
        # qualitative ones of a FAMD
        (fromObject && v %in% names(held$data) &&
           (held$type == "mca" || !is.numeric(held$data[[v]])))
    }, logical(1))
    nominal <- variables[isNominal]
  }
  if(!is.null(nominal) && (!is.character(nominal) || anyNA(nominal)))
    stop("nominal must hold names of variables")
  strangers <- setdiff(nominal, variables)
  if(length(strangers))
    stop("nominal names variables which are not among variables: ",
         paste(strangers, collapse=", "))
  if(length(variables) < 3)
    stop("the cases are compared over the variables, so at least three of them are needed, ",
         "and many more for the likeness of two cases to say much")

  # Each variable as a number, in the same spirit as the axes of surScat: an ordered factor
  # is read by its level order. A variable named in nominal has none to read, so it is made
  # a factor here, a labelled one taking its categories from its labels, and is given one
  # column per category further on. An unordered factor left out of nominal stops
  D <- data[, variables, drop=FALSE]
  D <- as.data.frame(lapply(stats::setNames(variables, variables), function(v) {
    x <- D[[v]]
    if(v %in% nominal)
      return(if(inherits(x, "haven_labelled")) haven::as_factor(x) else factor(x))
    if(is.ordered(x)) return(as.numeric(x))
    if(is.factor(x) || is.character(x) || is.logical(x))
      stop(v, " is a nominal variable, so comparing the cases over it would impose an ",
           "arbitrary order on its categories. Name it in nominal, or turn it into an ",
           "ordered factor or a numeric variable.")
    x <- unclass(x) # labelled vectors keep their underlying codes
    if(!is.numeric(x))
      stop(v, " must be numeric or an ordered factor to compare the cases over it")
    as.numeric(x)
  }))
  # The cases surScat analysed, which it records: it also leaves out those with no weight or
  # no value on a variable placed on an axis, which this function cannot tell from data. Data
  # of another number of rows, filtered by the caller or from an object of an earlier version,
  # keep the cases complete over the variables
  used <- attr(scatObj, "usedCases")
  if(!is.null(used) && length(used) == nrow(D)) {
    D <- D[used, , drop=FALSE]
    incomplete <- variables[vapply(D, anyNA, logical(1))]
    if(length(incomplete))
      stop("these variables have missing values among the cases of the scattergram, so ",
           "those cases cannot be compared over them: ", paste(incomplete, collapse=", "))
  } else D <- D[complete.cases(D), , drop=FALSE]

  # Line the cases up with the nodes that were drawn. Three shapes reach this point: nodes
  # that are the cases themselves, nodes that are patterns of them (addClusters collapses the
  # case-level communities afterwards), and nodes that are a sample drawn by maxN.
  nNodes  <- nrow(scatObj$nodes)
  idx     <- attr(scatObj, "caseToPattern")
  sampled <- attr(scatObj, "sampledNodes")
  from    <- attr(scatObj, "sampledFrom")
  if(!is.null(sampled)) {
    # maxN capped the nodes. Which cases they are is recorded, so the network can be built on
    # them rather than on the whole file, and nothing has to be guessed. That only holds when
    # the nodes were cases: a sample of patterns cannot be traced back to the cases behind it,
    # since the map that would do it is not kept once a sample is drawn.
    if(!identical(as.integer(from), nrow(D)))
      stop("the ", nNodes, " nodes are a sample of ", from, " patterns, not of the ", nrow(D),
           " complete cases of data, so which cases each node stands for is no longer ",
           "recorded and the communities cannot be lined up with them. Raise maxN in surScat ",
           "so that every pattern is drawn, or drop patterns.")
    D <- D[sampled, , drop=FALSE]
  } else if(!is.null(idx)) {
    if(length(idx) != nrow(D))
      stop("data holds ", nrow(D), " complete cases but the scattergram was drawn from ",
           length(idx), ". Pass the same data frame and the same variables surScat was given.")
  } else if(nrow(D) != nNodes) {
    stop("data holds ", nrow(D), " complete cases but the scattergram has ", nNodes,
         " nodes. Pass the same data frame and the same variables surScat was given.",
         sampledNote(scatObj))
  }
  if(nrow(D) < 3) stop("at least three cases are needed to build a network of them")
  # the groups are sorted by their weighted means, as surScat sorts its own
  if(is.null(weight) && !is.null(held$weight)) {
    caseWeight <- if(is.null(sampled)) held$weight else held$weight[sampled]
    if(length(caseWeight) == nrow(D)) weight <- caseWeight
  }

  # Standardizing first puts every variable on one footing; without it the variable of widest
  # range settles the likeness. The cosine needs each variable centred even without scale.
  #
  # A nominal variable enters as the indicators of its categories, one column each, so that
  # which category is first makes no difference: a single 0/1 column would not do, since
  # reversing a variable changes the correlations between cases (not their cosines, which
  # the indicators leave as they are all the same). When standardizing, the
  # indicators are centred and divided all by the same figure, the one which makes their
  # variances add up to one, so that the variable weighs as a numeric one does, however many
  # categories it has, and its rare categories do not take over, as they would if each
  # indicator were standardized by itself.
  if(scale) {
    constant <- vapply(D, function(x) length(unique(x)) < 2, logical(1))
    if(any(constant))
      stop("these variables take a single value across the cases, so they cannot be ",
           "standardized: ", paste(variables[constant], collapse=", "),
           ". Drop them, or set scale=FALSE.")
  }
  D <- do.call(cbind, lapply(D, function(x) {
    if(!is.factor(x))
      return(if(scale) (x - mean(x))/stats::sd(x) else if(cosine) x - mean(x) else x)
    x <- droplevels(x) # a category no case holds would be a column of zeros
    indicators <- outer(as.integer(x), seq_len(nlevels(x)), "==")*1
    if(!scale && !cosine) return(indicators)
    centred <- sweep(indicators, 2, colMeans(indicators))
    if(!scale) return(centred)
    centred/sqrt(sum(apply(indicators, 2, stats::var)))
  }))

  # The nodes of the network are the cases, named by their position among the ones drawn,
  # padded so that the names read in order
  cases <- sprintf(paste0("%0", nchar(nrow(D)), "d"), seq_len(nrow(D)))
  profile <- NULL # the node standing for every case, when the nodes are not the cases
  if(!is.null(k)) {
    net <- neighbourNetwork(D, k, measure)
    g <- net$g
    profile <- net$profile
  } else if(cosine) {
    # a case at the average on every variable points nowhere, and is like no other
    size <- sqrt(rowSums(D^2))
    unit <- D/ifelse(size > 1e-12, size, 1)
    unit[size <= 1e-12, ] <- 0
    S <- tcrossprod(unit)
    S[S > 1] <- 1
    S[S < minL | S > maxL] <- 0
    dimnames(S) <- list(cases, cases)
    g <- igraph::graph_from_adjacency_matrix(S, mode="undirected", weighted="value", diag=FALSE)
  } else {
    # Transposed, each case is a column and netCorr correlates the columns
    tD <- as.data.frame(t(as.matrix(D)))
    names(tD) <- cases
    N <- netCorr(tD, method=method[1], criteria=criteria, minL=minL, maxL=maxL,
                 pairwise=pairwise, linkBipolar=FALSE)
    g <- toIgraph(N)
  }
  if(is.null(profile) && igraph::vcount(g) != nrow(D))
    stop("the network came back with ", igraph::vcount(g), " nodes for ",
         nrow(D), " cases") # not reachable through the arguments; guards a silent misalignment

  # Each link keeps its cosine or correlation in value, not in the weight attribute igraph
  # would read by itself, so it is handed to the methods. A negative one has no meaning for
  # them, so the network is then left unweighted rather than letting igraph fail deep inside
  # with a message about the graph.
  w <- if("value" %in% igraph::edge_attr_names(g)) igraph::E(g)$value else NULL
  if(!is.null(w) && any(w < 0)) {
    warning("the network holds links of negative similarity, which the community methods ",
            "cannot weigh, so the communities were found without weighing them. Raise minL ",
            "above 0 to keep only links of positive correlation.", call.=FALSE)
    w <- NULL
  }

  ids <- igraph::V(g)$name # membership comes in this order, which need not be the node order
  reports <- character(0)
  ranked  <- FALSE
  indices <- NULL # one row per column added
  for(code in codes) {
    algo <- communityAlgorithms[[code]]
    limit <- if(is.null(maxNodes)) algo$maxNodes else maxNodes
    if(igraph::vcount(g) > limit)
      stop(algo$name, " does not answer on a network of ", igraph::vcount(g),
           " nodes; it bears ", limit, ". Choose one of ",
           paste(vapply(communityAlgorithms[vapply(communityAlgorithms,
                 function(a) is.infinite(a$maxNodes), logical(1))],
                 function(a) a$name, character(1)), collapse=", "),
           ", cap the nodes with maxN in surScat, or raise maxNodes to wait for it anyway.")

    if(code == "sp" && !igraph::is_connected(g))
      stop("spinglass needs a connected network, and this one falls into ",
           igraph::count_components(g), " components, ", sum(igraph::degree(g) == 0),
           " of them isolated. Lower minL, raise k or choose another method.")

    # Seeded once per method rather than once for the call, so that each method answers the
    # same whichever others were asked for alongside it: otherwise a method would inherit
    # whatever state the ones before it had left, and adding a method to community would
    # move the communities of the ones after it.
    if(!is.null(seed)) set.seed(seed)
    comm <- tryCatch(algo$fun(g, w), error=function(e)
      stop(algo$name, " could not find communities in this network: ", conditionMessage(e),
           if(sum(igraph::degree(g) == 0)) paste0(" It holds ", sum(igraph::degree(g) == 0),
           " isolated cases, which some methods refuse. Lower minL so that fewer cases are ",
           "left without links, or choose another method."), call.=FALSE))

    memb <- igraph::membership(comm)
    # that of the partition the method found, on the network it was given
    modularity <- igraph::modularity(g, as.integer(memb), weights=w)
    memb <- as.integer(memb[match(ids, names(memb))]) # back to the order of the cases
    if(!is.null(profile)) memb <- memb[profile] # each case takes that of its profile
    lump <- lumpCommunities(memb, minSize, maxCommunities)

    # The column is named in the "method(k)" style the rest of the scattergram follows, so
    # that addOneCluster reads its prefix off the name and the legend says "Louvain: 1"
    own <- paste0(algo$name, "(", lump$nGroups, ")")
    column <- if(is.null(name)) own else if(length(codes) > 1) paste0(name, ".", own) else name

    # Padded to a fixed width, so that the character ordering addClusters puts the values
    # through keeps them in numeric order and the residual group stays the last of them
    codesOut <- sprintf(paste0("%0", nchar(lump$nGroups), "d"), lump$clusters)
    frame <- data.frame(codesOut, stringsAsFactors=FALSE, check.names=FALSE)
    names(frame) <- column

    held0 <- names(scatObj$nodes)
    scatObj <- addClusters(scatObj, frame, sort=sort, weight=weight,
                           maxGroups=maxGroups, rest=lump$rest)
    added <- setdiff(names(scatObj$nodes), held0)
    if(length(added)) { # none when maxGroups has skipped it
      grouped <- if(is.na(lump$rest)) rep(TRUE, length(lump$clusters)) else lump$clusters != lump$rest
      indices <- rbind(indices, data.frame(
        column     = added,
        method     = algo$name,
        k          = if(is.null(k)) NA_real_ else k,
        minL       = if(is.null(k)) minL else NA_real_,
        groups     = lump$nGroups,
        residual   = sum(!grouped),
        modularity = modularity,
        ch         = calinskiHarabasz(D[grouped, , drop=FALSE], lump$clusters[grouped]),
        stringsAsFactors = FALSE))
    }

    # Which of the two criteria gathered what, since the way out differs: minSize is lowered,
    # maxCommunities is raised, and the caller cannot tell which is in his way from a count
    if(lump$nLumped) {
      why <- c(if(lump$nSmall)  paste0(lump$nSmall, " of fewer than ", lump$threshold, " cases"),
               if(lump$nRanked) paste0(lump$nRanked, " past the ", maxCommunities-1L, " largest"))
      reports <- c(reports, paste0(column, ": ", lump$nSmall + lump$nRanked, " communities (",
                   paste(why, collapse=", "), "), ", lump$nLumped, " cases in all"))
      ranked  <- ranked || lump$nRanked > 0L
    }
  }

  if(length(reports))
    message("Gathered into the residual group -- ", paste(reports, collapse="; "), ". Set ",
            if(ranked) "minSize=1 and maxCommunities=NULL " else "minSize=1 ",
            "to keep every community apart.")

  # the rows of earlier calls are kept, as long as their columns are
  earlier <- attr(scatObj, "communityIndex")
  if(!is.null(earlier))
    earlier <- earlier[earlier$column %in% setdiff(names(scatObj$nodes), indices$column), , drop=FALSE]
  indices <- rbind(earlier, indices)
  if(!is.null(indices)) rownames(indices) <- NULL
  attr(scatObj, "communityIndex") <- indices

  return(scatObj)
}
