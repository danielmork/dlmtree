# Replaces single-level categorical variables in a model frame

Replaces factor, character, or logical variables that take fewer than
two distinct values with a constant numeric column, so that
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) can be
called on the model frame.

## Usage

``` r
fixSingleLevel(mf, tf)
```

## Arguments

- mf:

  a model frame (e.g. from
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html))

- tf:

  the terms object used to create `mf`, used to identify the response
  column

## Value

The model frame `mf` with single-level categorical variables replaced by
constant numeric columns.

## Details

fixSingleLevel

Subsetting data can leave a categorical covariate with a single observed
level, which causes
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) to fail
with "contrasts can be applied only to factors with 2 or more levels".
Such a variable is constant and carries no information beyond the
intercept. Replacing it with a column of ones allows the model matrix to
be built; the resulting column (and any interactions that become
duplicates of other columns) is then removed by
[`dropCollinear()`](https://danielmork.github.io/dlmtree/reference/dropCollinear.md)
and reported as a dropped collinear covariate. In a model without an
intercept the constant column is retained and acts as the intercept. The
response variable is never modified.

## Examples

``` r
d <- data.frame(y = rnorm(5), x = rnorm(5), f = factor(rep("a", 5)))
tf <- terms(y ~ x + f)
mf <- fixSingleLevel(model.frame(tf, d), tf)
model.matrix(tf, mf)
#>   (Intercept)         x f
#> 1           1 0.1807301 1
#> 2           1 1.2630884 1
#> 3           1 0.8022713 1
#> 4           1 0.2431233 1
#> 5           1 0.6143092 1
#> attr(,"assign")
#> [1] 0 1 2
```
