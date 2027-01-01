# netCoin 2.1.58

* `surScat()` has a new `type="famd"`, the factor analysis of mixed data of
  Pagès (2004), for quantitative and qualitative active variables together,
  with or without weights. With variables of one kind only it is exactly the
  PCA or the MCA. The default `type` does not change.
* The coordinates of the MCA of `surScat()` are now the usual principal
  coordinates, whose variance on each factor is its eigenvalue; before, they
  were divided by the square root of the number of active variables. Only plots
  with `scaleAxes=FALSE` change.

# netCoin 2.1.57

* New function `semCoin()` draws any `lavaan` model with one group and one
  level, confirmatory factor analyses included: loadings, regressions and
  covariances, with factors above their indicators. Nodes can be dragged, and
  their initial positions keep the texts from overlapping.
* `semCoin()` and `pathCoin()` also take a model syntax with its `data` (or
  `sample.cov` and `sample.nobs`), and fit it with `lavaan::sem()`.
* `pathCoin()` now draws the variables in columns from causes to effects, with
  the coefficient written on each link, its size as width and its sign as color.
  The default `estimates` now start with `"beta"`, which is the one written.
* `pathCoin()` now writes in the note every measure asked for in
  `fitMeasures`; before, only chi-square, CFI and RMSEA were written.
* `pathCoin()` no longer leaves a stray `.</p>` in the note when
  `fitMeasures` is `NULL`.
* `pathCoin()` now refuses multigroup models, whose groups were drawn on top
  of one another, and says so when a model has no regressions.

# netCoin 2.1.56

* `addCommunities()` no longer needs `data`: a `surScat()` object keeps the
  active variables of its cases, so `addCommunities(S)` is enough. `data` is
  only needed to compare the cases over other variables.
* The default `variables` of `addCommunities()` are now the active ones,
  instead of every column of `data`. Calls which relied on that default to
  compare illustrative variables too must now state `variables`.
* On a scattergram drawn by MCA, `addCommunities()` takes the nominal variables
  as such without naming them in `nominal`.
* `addCommunities()` now sorts the communities with the weights of `surScat()`
  unless `weight` is stated.
* `addCommunities()` now records, in the attribute `"communityIndex"`, the
  number of groups, the residual cases, the modularity and the
  Calinski-Harabasz index of every column it adds, to compare methods and
  values of `k`.
* The argument `clusters` of `surScat()` now also takes community detection
  methods, as in `clusters="louvain"`.

# netCoin 2.1.55

* `addCommunities()` has a new argument, `k`, to link each case with its `k`
  nearest neighbours (shared nearest neighbours) instead of using the threshold
  `minL`. `method` says how likeness is measured, now also `"euclidean"`.
* `addCommunities()` now compares the cases by the cosine of their
  standardized values (`method="cosine"`), so that reversing a variable no
  longer changes the communities. `method="pearson"` gives the former
  correlation between cases.
* `addCommunities()` now weights the links by their similarity; before, the
  networks were taken as unweighted. Edge betweenness stays unweighted, since
  `igraph` reads its weights as distances. Communities may differ from those of
  earlier versions.
* The default `minL` of `addCommunities()` goes down from 0.95 to 0.3: in
  simulated data the groups were recovered much better, and fewer cases are
  left isolated. With `criteria="p"` it is now 0, instead of leaving the
  network empty.
* `addCommunities()` now refuses edge betweenness above 300 cases (it was
  2000), since the denser networks make it very slow. `maxNodes` overrides it.
* `addCommunities()` has a new argument, `nominal`, to include nominal
  variables, which were refused. Each category gets an indicator column, and the
  columns of a variable weigh together as one numeric variable. Labelled
  variables named there are read by their labels.
* `addCommunities()` no longer fails when `surScat()` left out cases with a
  missing weight or a missing value on an axis variable.
* `addCommunities()` no longer reads `"leiden"` as leading eigenvector, asks
  for three variables at least, and gives clearer errors for `spinglass` on
  disconnected networks.
* `caring()` no longer fails when `surScat` has clusters and only two variables.
* `netCoin()` and `addCommunities()` now offer the Leiden method, as `"leiden"`
  (`"ld"`). Before, `netCoin(community="leiden")` ran leading eigenvector
  without notice. The help calls the latter `"leading_eigen"`, not
  `"leiden_eigen"`, which is still accepted. `igraph` 1.2.7 or later is needed.

# netCoin 2.1.54

* `pathCoin()` now works with any path model of `lavaan`. The nodes are the
  variables in the regressions, observed or latent. Before, the links of latent variables
  were lost in models mixing both types.
* `pathCoin()` no longer fails when a model with observed variables is fitted
  from a covariance matrix.
* The help of `pathCoin()` has new examples (observed variables, covariance
  input, mixed models, node labels and filtering) and explains that `nodes`
  also works as a filter.
* `surScat()` with the `dir` argument now writes the page once the object is
  complete, so that it includes the biplot vectors, the centroids and the added
  planes.
* The help of `surScat()` now describes how the graph draws the biplot vectors.

# netCoin 2.1.53

* `coocur()`: the attributes of the returned `cooc` object have changed.
  The old `n` (total sum of occurrences) is now `o`, and the old `m` (sum of
  the row maxima) has been removed. `n` is now the number of rows with at least
  one occurrence in any column (as in `coin(subsample = TRUE)`), and the new
  attribute `rows` is the number of rows of the data.
* `coocur()` now gives default names (`X1`, `X2`, ...) to the columns when the
  input has none; before, it failed with "No variables left".
* `coin()` and `coocur()` now raise a warning, with the range of frequencies
  found, instead of printing "No variables left" and returning `NULL` silently.
