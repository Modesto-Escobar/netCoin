# netCoin (2.1.54)

* `pathCoin()` now works with any `lavaan` model. The nodes are the variables
  in the regressions, observed or latent. Before, the links of latent variables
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

# netCoin (2.1.53)

* `coocur()`: the attributes of the returned `cooc` object have changed.
  The old `n` (total sum of occurrences) is now `o`, and the old `m` (sum of
  the row maxima) has been removed. `n` is now the number of rows with at least
  one occurrence in any column (as in `coin(subsample = TRUE)`), and the new
  attribute `rows` is the number of rows of the data.
* `coocur()` now gives default names (`X1`, `X2`, ...) to the columns when the
  input has none; before, it failed with "No variables left".
* `coin()` and `coocur()` now raise a warning, with the range of frequencies
  found, instead of printing "No variables left" and returning `NULL` silently.
