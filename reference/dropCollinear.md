# Removes exactly collinear columns from a model matrix

Identifies and removes columns of a model matrix that are linearly
dependent on other columns, as used by
[`dlmtree()`](https://danielmork.github.io/dlmtree/reference/dlmtree.md)
before fitting fixed effects.

## Usage

``` r
dropCollinear(Z, tol = 1e-07)
```

## Arguments

- Z:

  a model matrix with column names (e.g. from
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html))

- tol:

  tolerance for detecting linear dependence, passed to
  [`qr()`](https://rdrr.io/r/base/qr.html)

## Value

A list with elements:

- Z:

  the model matrix with collinear columns removed, columns kept in their
  original order

- dropped:

  character vector of the names of removed columns

## Details

dropCollinear

Constant columns are handled first: all-zero columns are removed, and
only the first nonzero constant column (typically the intercept) is
retained. Remaining non-constant columns are scaled to unit norm, and
are centered when an intercept-like constant column is present
(centering is then rank-preserving). Rank is determined by a pivoted QR
decomposition of this standardized matrix itself, rather than its cross
product, so that the check does not depend on covariate units or offsets
(e.g. a calendar year covariate is not mistaken for a copy of the
intercept). Only the rank check uses the standardized matrix; the
returned matrix contains the original, unscaled columns.

## Examples

``` r
d <- data.frame(a = rnorm(10), b = rnorm(10))
d$c <- d$a + d$b
dropCollinear(model.matrix(~ a + b + c, d))$dropped  # "c"
#> [1] "c"
```
