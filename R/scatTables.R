## the loadings of surScat ----
# surScat keeps in the attribute "loadings" how its variables relate to every factor it has
# extracted, not only to the two plotted: the plane alone cannot tell it, and the scores of
# the other factors are not kept in the object. It is list(type, table, variance, rotated):
#   table:    of a pca, the (weighted) correlation of every quantitative variable with every
#             component, and h2, the share of its variance they account for between them.
#             Of an mca, which has no loadings, and of a famd, the discrimination measures:
#             the correlation ratio (eta squared) of every qualitative variable on every
#             factor, and the squared correlation for a quantitative one.
#   variance: the eigenvalue and the percentage of variance (or inertia) of every factor, as
#             the axes of the graph are labelled.
#   rotated:  the loadings after every rotation asked for in layouts, named after it.
# bd: the active variables and those of the biplot, case by case, as biplotData gives them.
factorLoadings <- function(ff, bd, eig, pctvar, type, weight=NULL) {
  k <- ncol(ff)
  variance <- data.frame(solution=toupper(type), factor=colnames(ff), eigenvalue=eig[seq_len(k)],
                         percent=pctvar[seq_len(k)], cumulative=cumsum(pctvar[seq_len(k)]),
                         stringsAsFactors=FALSE)
  table <- if(type == "pca") correlationTable(ff, bd, weight)
           else discriminationTable(ff, bd, weight)
  list(type=type, table=table, variance=variance, rotated=list())
}


# The correlations of the quantitative variables of bd with the columns of scores
correlationTable <- function(scores, bd, weight=NULL) {
  num <- vapply(bd$data, is.numeric, NA)
  r <- corr(as.matrix(bd$data[, num, drop=FALSE]), as.matrix(scores), weight=weight)
  data.frame(variable=names(bd$data)[num], role=bd$role[num], r, h2=rowSums(r^2),
             row.names=NULL, check.names=FALSE, stringsAsFactors=FALSE)
}


discriminationTable <- function(scores, bd, weight=NULL) {
  w  <- if(is.null(weight)) rep(1, nrow(scores)) else weight
  pw <- w/sum(w)
  Fc <- sweep(scores, 2, colSums(scores*pw))
  total <- colSums(Fc^2*pw)
  eta <- t(vapply(bd$data, function(x) {
    if(is.numeric(x)) return(as.vector(corr(as.matrix(x), scores, weight=weight))^2)
    between <- numeric(ncol(Fc))
    for(category in levels(x)) {
      has <- !is.na(x) & x == category
      p <- sum(pw[has])
      if(p > 0) between <- between + colSums(Fc[has, , drop=FALSE]*pw[has])^2/p
    }
    between/total
  }, numeric(ncol(Fc))))
  colnames(eta) <- colnames(scores)
  data.frame(variable=names(bd$data), role=bd$role, eta,
             row.names=NULL, check.names=FALSE, stringsAsFactors=FALSE)
}


# solutions: as rotationAxes attaches them, one list(scores, pct) per rotation
rotatedLoadings <- function(loadings, solutions, bd, weight=NULL) {
  for(rot in names(solutions)) {
    scores <- solutions[[rot]]$scores
    pct    <- solutions[[rot]]$pct
    loadings$rotated[[rot]] <- correlationTable(scores, bd, weight)
    loadings$variance <- rbind(loadings$variance,
      data.frame(solution=rot, factor=colnames(scores), eigenvalue=NA_real_, percent=pct,
                 cumulative=cumsum(pct), stringsAsFactors=FALSE))
  }
  loadings
}


## scatTables ----
# The figures behind a scattergram of surScat, as data frames: the centroids of its groups on
# every plane and their means on the variables, the vectors and category points of its biplot,
# and the loadings of its variables on the factors.
scatTables <- function(x, what=c("centroids", "means", "vectors", "points", "loadings"),
                       planes=NULL) {
  if(!inherits(x, "netCoin"))
    stop("x must be a netCoin object, such as those of surScat")
  stated <- !missing(what)
  what <- match.arg(what, several.ok=TRUE)

  held <- if(length(x$layouts) || all(c("fx","fy") %in% names(x$nodes)))
            names(currentLayouts(x)) else character(0)
  if(is.null(planes)) planes <- held
  else {
    if(is.numeric(planes) && all(planes %in% seq_along(held))) planes <- held[planes]
    if(!is.character(planes) || !all(planes %in% held))
      stop("planes must hold names or indices of the planes of x: ", toString(held))
  }

  stack <- function(l) {
    out <- do.call(rbind, unname(l))
    if(!is.null(out)) rownames(out) <- NULL
    out
  }
  out <- list()
  absent <- character(0) # why what was asked for is not there
  cols <- intersect(attr(x, "clusterColumns"), names(x$nodes))

  if("centroids" %in% what) {
    found <- list()
    if(length(cols) && length(x$clusters)) {
      w <- layoutWeights(x, NULL, nrow(x$nodes), "scatTables")$w
      for(cl in cols) {
        size <- colSums(groupWeights(x, cl, w)) # what each group weighs in its centroid
        for(plane in planes) {
          m <- x$clusters[[paste0(cl, ".", plane)]]
          if(!is.null(m))
            found[[length(found)+1]] <- data.frame(clusterization=cl, plane=plane,
              group=rownames(m), x=m[,1], y=m[,2], n=unname(size[rownames(m)]),
              stringsAsFactors=FALSE)
        }
      }
    }
    out$centroids <- stack(found)
    if(is.null(out$centroids)) absent["centroids"] <- "x holds no groups"
  }

  if("means" %in% what) {
    found <- lapply(intersect(cols, names(x$clusterMeans)), function(cl) {
      m <- x$clusterMeans[[cl]]
      d <- cbind(data.frame(clusterization=cl, group=rownames(m), stringsAsFactors=FALSE),
                 as.data.frame(m))
      names(d) <- make.unique(c("clusterization", "group", colnames(m)))
      d
    })
    out$means <- stack(found)
    if(is.null(out$means))
      absent["means"] <- "x holds no groups, or no numeric variable to average"
  }

  if(any(c("vectors", "points") %in% what)) {
    entries <- unclass(x$vectors)[intersect(planes, names(x$vectors))]
    items <- stack(lapply(names(entries), function(plane) {
      d <- entries[[plane]]$items
      d$ox <- rep(entries[[plane]]$origin[1], nrow(d))
      d$oy <- rep(entries[[plane]]$origin[2], nrow(d))
      cbind(plane=rep(plane, nrow(d)), d, stringsAsFactors=FALSE)
    }))
    pick <- function(type, columns) {
      d <- items[items$type == type, , drop=FALSE]
      if(!length(d) || !nrow(d)) return(NULL)
      if(type == "point") { # in the coordinates of the plane, as the centroids are
        d$x <- d$x + d$ox
        d$y <- d$y + d$oy
      }
      d <- d[, columns]
      rownames(d) <- NULL
      d
    }
    if(!is.null(items)) {
      if("vectors" %in% what)
        out$vectors <- pick("vector", c("plane", "variable", "role", "x", "y", "fit"))
      if("points" %in% what)
        out$points <- pick("point", c("plane", "variable", "category", "role", "x", "y", "fit", "n"))
      if(!is.null(out$vectors) || !is.null(out$points))
        out$origins <- data.frame(plane=names(entries),
                                  x=vapply(entries, function(v) v$origin[1], 0),
                                  y=vapply(entries, function(v) v$origin[2], 0),
                                  row.names=NULL, stringsAsFactors=FALSE)
    }
    for(part in intersect(c("vectors", "points"), what))
      if(is.null(out[[part]]))
        absent[part] <- if(!length(x$vectors)) "x holds no biplot: see the biplot argument of surScat"
                        else paste0("no biplot ", part, " on the planes asked for")
  }

  if("loadings" %in% what) {
    l <- attr(x, "loadings")
    if(is.null(l))
      absent["loadings"] <- "x holds no loadings: build it with surScat (again, if it comes from an earlier version)"
    else {
      if(l$type == "pca") {
        out$loadings <- l$table
        for(rot in names(l$rotated)) out[[paste0("loadings.", rot)]] <- l$rotated[[rot]]
      } else out$discrimination <- l$table
      out$variance <- l$variance
    }
  }

  # what a bare call leaves out goes without saying; what was asked for by name does not
  if(stated && length(absent))
    for(part in names(absent)) warning("no ", part, ": ", absent[[part]], call.=FALSE)

  structure(out, class=c("scatTables", "list"))
}


## print.scatTables ----
print.scatTables <- function(x, digits=3, ...) {
  titles <- c(
    centroids="Centroids of the groups on each plane (n: weight of each group in them)",
    means="Means of the groups on the numeric variables",
    vectors="Biplot vectors (coefficients, read from the origin of each plane)",
    points="Category points (coordinates on each plane)",
    origins="Origin of the biplot on each plane",
    loadings="Loadings (correlations of the variables with the components)",
    discrimination="Discrimination measures (eta squared; squared correlation if quantitative)",
    variance="Eigenvalues and percentage of variance or inertia")
  if(!length(x)) cat("<scatTables>: nothing to show\n")
  for(i in seq_along(x)) {
    name  <- names(x)[i]
    title <- if(startsWith(name, "loadings."))
               paste("Loadings after the", sub("loadings.", "", name, fixed=TRUE), "rotation")
             else titles[[name]]
    d <- x[[i]]
    num <- vapply(d, is.numeric, NA)
    d[num] <- lapply(d[num], round, digits)
    cat(if(i > 1) "\n", title, "  [$", name, "]\n", sep="")
    print(d, row.names=FALSE)
  }
  invisible(x)
}
