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
