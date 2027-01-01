## surScat and the factor analysis of mixed data ----
# The factor analysis of mixed data (FAMD; Pagès, 2004) is a principal component analysis of a
# table holding the quantitative variables standardized and, for every category of the
# qualitative ones, its 0/1 indicator less its proportion p, divided by sqrt(p). A quantitative
# variable thus has an inertia of 1, and a qualitative one of its number of categories less 1,
# and every factor makes the most of the sum of the squared correlations of the former and the
# correlation ratios of the latter. With quantitative variables only it is the PCA, and with
# qualitative ones only the MCA, whose eigenvalues it holds multiplied by the number of
# variables (and whose coordinates, by the square root of it). surScat does not even come here
# in those two cases: it runs its own pca or mca, so that both give exactly the same results.


## famdData ----
# The tables surScat needs of a data frame of complete cases, whose numeric columns are the
# quantitative variables and whose remaining ones are taken as qualitative:
#   coded:   the table the analysis decomposes, as described above.
#   grouped: the standardized quantitative variables next to the 0/1 indicators of the
#            qualitative ones, as k-means takes them with clusterOn="variables": the squared
#            distance between two cases then counts the categories they differ in, as in mca,
#            and a quantitative variable weighs 2 on average, much as a qualitative one does.
#   raw:     what looking4clusters gets: the quantitative variables divided by their standard
#            deviation and not centred, so that their units do not settle the distances and
#            none turns negative (nmf needs it so), next to the indicators.
#   dims:    the number of dimensions of coded, that is, of eigenvalues which need not be 0.
# weight: that of every case, NULL for none. It enters the means, the standard deviations and
# the proportions of the analysis.
famdData <- function(data, weight=NULL) {
  n  <- nrow(data)
  pw <- if(is.null(weight)) rep(1/n, n) else weight/sum(weight)
  blocks <- lapply(names(data), function(v) {
    x <- data[[v]]
    if(is.numeric(x)) {
      centred <- x - sum(pw*x)
      s <- sqrt(sum(pw*centred^2))
      if(!isTRUE(s > 0))
        stop("the active variable ", v, " is constant, so it cannot be standardized", call.=FALSE)
      std <- matrix(centred/s, dimnames=list(NULL, v))
      list(coded=std, grouped=std, raw=matrix(x/stats::sd(x), dimnames=list(NULL, v)), dims=1)
    } else {
      x <- droplevels(as.factor(x))
      G <- outer(as.integer(x), seq_len(nlevels(x)), "==")*1
      colnames(G) <- paste(v, levels(x), sep=":")
      p <- colSums(G*pw)
      G <- G[, p > 0, drop=FALSE] # a category held only by cases of no weight takes no part
      p <- p[p > 0]
      list(coded=sweep(sweep(G, 2, p), 2, sqrt(p), "/"), grouped=G, raw=G, dims=ncol(G)-1)
    }
  })
  bind <- function(part) do.call(cbind, lapply(blocks, `[[`, part))
  list(coded=bind("coded"), grouped=bind("grouped"), raw=bind("raw"),
       dims=min(sum(pw > 0)-1, sum(vapply(blocks, `[[`, numeric(1), "dims"))))
}


## layoutFamd ----
# The principal coordinates of the cases on the first nfactors factors, named "F1", "F2"...,
# with the eigenvalues of all the dims dimensions in the attribute "eigenvalues".
# coded and dims: as famdData gives them.
layoutFamd <- function(coded, nfactors, dims, weight=NULL) {
  n  <- nrow(coded)
  pw <- if(is.null(weight)) rep(1/n, n) else weight/sum(weight)
  s  <- svd(coded*sqrt(pw), nu=0)
  # projected from the right singular vectors, which holds for cases of no weight as well
  ff <- coded %*% s$v[, seq_len(nfactors), drop=FALSE]
  colnames(ff) <- paste0("F", seq_len(nfactors))
  attr(ff, "eigenvalues") <- s$d[seq_len(dims)]^2
  ff
}
