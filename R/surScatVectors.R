## surScat and the biplot of its variables ----
# $vectors places the variables on the planes of a scattergram, so that they can be read next
# to the cases. It is a named list with one entry per plane, named as currentLayouts names it
# (the vectors depend on the plane alone, unlike the centroids of $clusters, which also
# depend on a clusterization). Each entry is list(origin, items):
#   origin: the (weighted) centroid of the cases on the plane, from which every item is read.
#           It need not be (0,0): the axes surScat standardizes are centred without weights,
#           and an observed variable on an axis keeps its own units.
#   items:  one row per quantitative variable (type "vector") and per category of the
#           qualitative ones (type "point"), with the columns variable, category ("" for a
#           vector), type, role ("active" or "supplementary"), x, y, fit and n.
# For a vector, (x, y) are the coefficients of the (weighted) regression of the standardized
# variable on the two coordinates drawn, so that its value for a case is approximated by the
# inner product of (x, y) and the position of the case from origin. On the plane of two
# principal components in standard-deviation units they are the loadings, and on that of the
# raw components the eigenvectors. For a point, (x, y) is the (weighted) mean position of the
# cases holding the category, from origin: on the first plane of an MCA in standard-deviation
# units, its principal coordinates (up to the way the axes are standardized). fit is the
# share of the variance of the variable (of the 0/1 indicator of the category) that the
# plane accounts for, and n the (weighted) cases.
# Neither x nor y is rescaled to the cloud: that is a matter for whoever draws them.
# They are computed on the cases, one row each, which surScat keeps in the attribute
# "biplotData" as list(data, role, weight), so that planes added later get theirs.

# Planes whose coordinates are not a linear reading of the variables get the category points
# alone: a straight arrow means nothing on tsne or umap, and those of nmf would be its own
# factor matrices, whereas the mean position of the cases of a category rests on no such
# reading, as the centroid of a group does not. Their fit is still worked out as on any plane,
# so it only tells how far off the centre of the cloud that mean lies.
nonLinearPlanes <- c("tsne", "umap", "nmf")


## biplotData ----
# The variables of the biplot, case by case: active ones of an MCA are qualitative whatever
# they hold; any other (those of a FAMD included) is quantitative when the table of the cases (B) holds it as a number,
# and qualitative otherwise.
biplotData <- function(B, variables, active, type, weight=NULL) {
  data <- lapply(setNames(variables, variables), function(v) {
    x <- B[[v]]
    if(is.numeric(x) && !(type == "mca" && v %in% active)) as.numeric(x)
    else droplevels(as.factor(x))
  })
  list(data=as.data.frame(data, check.names=FALSE, optional=TRUE),
       role=ifelse(variables %in% active, "active", "supplementary"),
       weight=weight)
}


## planeVectors ----
# The entry of $vectors of one plane.
# Z: the coordinates of the cases on it, a two-column matrix with one row per case.
# bd: the variables, as biplotData gives them. weight: that of every case, NULL for none.
# pointsOnly: leave the vectors out, as on the planes of nonLinearPlanes.
# NULL is returned when the two axes cannot tell directions apart (one is constant, or they
# are collinear), and when there is no item to give.
planeVectors <- function(Z, bd, weight=bd$weight, pointsOnly=FALSE) {
  Z <- as.matrix(Z)
  if(nrow(Z) != nrow(bd$data))
    stop("planeVectors: the plane must hold one row per case")
  w  <- if(is.null(weight)) rep(1, nrow(Z)) else as.numeric(weight)
  ok <- is.finite(Z[,1]) & is.finite(Z[,2]) & is.finite(w)
  if(sum(w[ok]) <= 0) return(NULL)
  Z  <- Z[ok, 1:2, drop=FALSE]
  w  <- w[ok]
  pw <- w/sum(w)
  origin <- unname(colSums(Z*pw))
  Zc <- sweep(Z, 2, origin)
  G  <- crossprod(Zc, Zc*pw)
  s  <- sqrt(diag(G))
  # the inverse of G is taken through the correlation of the two axes, which stays well
  # conditioned however different their units are
  if(any(!is.finite(s)) || any(s <= 1e-12*pmax(1, abs(origin)))) return(NULL)
  R <- G/outer(s, s)
  if(1 - R[1,2]^2 < 1e-10) return(NULL)
  Ginv <- solve(R)/outer(s, s)

  item <- function(variable, category, type, role, xy, fit, n)
    data.frame(variable=variable, category=category, type=type, role=role,
               x=xy[1], y=xy[2], fit=min(1, max(0, fit)), n=n, stringsAsFactors=FALSE)

  items <- list()
  for(j in seq_along(bd$data)) {
    v    <- names(bd$data)[j]
    role <- bd$role[j]
    x    <- bd$data[[j]][ok]
    if(is.numeric(x)) {
      if(pointsOnly) next
      m   <- sum(pw*x)
      # standardized as surScat standardizes the active variables of its pca
      sdx <- if(is.null(weight)) stats::sd(x) else sqrt(sum(pw*(x - m)^2))
      if(!isTRUE(sdx > 0)) next # a constant variable has no direction
      x   <- (x - m)/sdx
      cz  <- colSums(Zc*(pw*x))
      b   <- as.vector(Ginv %*% cz)
      items[[length(items)+1]] <- item(v, "", "vector", role, b, sum(cz*b)/sum(pw*x^2), sum(w))
    } else {
      for(category in levels(x)) {
        has <- !is.na(x) & x == category
        p   <- sum(pw[has])
        if(p <= 0 || p >= 1 - 1e-12) next # held by none or by all: it tells nothing apart
        g <- unname(colSums(Zc[has, , drop=FALSE]*pw[has])/p)
        items[[length(items)+1]] <- item(v, category, "point", role, g,
                                         p/(1-p)*sum(g*(Ginv %*% g)), sum(w[has]))
      }
    }
  }
  if(!length(items)) return(NULL)
  items <- do.call(rbind, items)
  rownames(items) <- NULL
  list(origin=origin, items=items)
}


## transformVectors ----
# An entry of $vectors once its plane has gone through the affine map
# z' = (z - from) %*% M + to, as layoutsAlign lays one plane over another. The origin moves
# as a case does, and the points as the differences between cases do. The coefficients of the
# vectors go the other way round, so that their inner product with the cases stays what it
# was: under a rotation both turn alike, but not when an axis is stretched. fit and n hold.
transformVectors <- function(v, M, from, to) {
  v$origin <- as.vector((v$origin - from) %*% M) + to
  xy  <- cbind(v$items$x, v$items$y)
  pts <- v$items$type == "point"
  out <- xy
  out[pts, ]  <- xy[pts, , drop=FALSE] %*% M
  out[!pts, ] <- xy[!pts, , drop=FALSE] %*% t(solve(M))
  v$items$x <- out[,1]
  v$items$y <- out[,2]
  v
}


## netCoinVectors ----
# $vectors out of a named list of entries, those which are NULL left out
netCoinVectors <- function(x) {
  x <- x[!vapply(x, is.null, NA)]
  if(!length(x)) return(NULL)
  structure(x, class=c("netCoinVectors","list"))
}


## print.netCoinVectors ----
# Like $clusters, $vectors only states what it covers when printed.
print.netCoinVectors <- function(x, ...) {
  items <- do.call(rbind, lapply(unclass(x), function(v) v$items))
  items <- items[!duplicated(items[, c("variable","category")]), , drop=FALSE]
  nv <- sum(items$type == "vector")
  np <- sum(items$type == "point")
  cat("<netCoin biplot>", nv, if(nv == 1) "vector" else "vectors", "and",
      np, if(np == 1) "category point" else "category points",
      "on", length(x), if(length(x) == 1) "plane" else "planes", "\n")
  cat("Planes:", paste(names(x), collapse=", "), "\n")
  invisible(x)
}
