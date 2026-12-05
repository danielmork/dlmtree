# Aligns a prediction model matrix with fitted coefficients

Matches the columns of a model matrix built from new data to the fixed
effect coefficients of a fitted model, as used by
[`predict.hdlm()`](https://danielmork.github.io/dlmtree/reference/predict.md)
and
[`predict.hdlmm()`](https://danielmork.github.io/dlmtree/reference/predict.md).

## Usage

``` r
alignPredictZ(z, gamma, dropped)
```

## Arguments

- z:

  model matrix built from `new.data`

- gamma:

  matrix of fixed effect posterior draws, with one named column per
  covariate (the `gamma` element of a fitted model)

- dropped:

  character vector of covariates dropped when fitting the model (the
  `droppedCovar` element of a fitted model)

## Value

A model matrix with columns matching `colnames(gamma)`.

## Details

alignPredictZ

Columns of `z` that were removed from the fitted model by
[`dropCollinear()`](https://danielmork.github.io/dlmtree/reference/dropCollinear.md)
are removed with a warning, since they have no corresponding
coefficient. The remaining columns are reordered to match
`colnames(gamma)`. An error is raised if any fitted coefficient has no
matching column in `z` (for example, when `new.data` is missing a factor
level present in the original data).
