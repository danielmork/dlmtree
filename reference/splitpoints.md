# Determines split points for continuous modifiers

Method for determining split points for continuous modifiers

## Usage

``` r
splitpoints(object, var, round = NULL)
```

## Arguments

- object:

  An object of class 'hdlm', 'hdlmm'

- var:

  The name of a continuous variable for which the split points will be
  reported

- round:

  The number of decimal places to round the variable (var) to. No
  rounding occurs if round=NULL (default) For positive integer values of
  round, the variable will be rounded and split points will be reported
  at the resulting level

## Value

A data frame with split points and the probability that a split point
was \>= that split point value

## Details

splitpoints

## Examples

``` r
# \donttest{
# Split points with HDLM 
D <- sim.hdlmm(sim = "B", n = 1000)
fit <- dlmtree(y ~ ., 
               data = D$dat,
               exposure.data = D$exposures,
               dlm.type = "linear",
               family = "gaussian",
               het = TRUE)
#> Preparing data...
#> 
#> Running shared HDLM:
#> Burn-in % complete 
#> [0--------25--------50--------75--------100]
#>  ''''''''''''''''''''''''''''''''''''''''''
#> MCMC iterations (est time: 4 seconds)
#> [0--------25--------50--------75--------100]
#>  ''''''''''''''''''''''''''''''''''''''''''
#> Compiling results...
splitpoints(fit, var = "mod_num", round = 2)
#>    location proportion
#> 1     -1.67 0.06524318
#> 2     -1.25 0.03795967
#> 3     -1.03 0.06820878
#> 4     -0.88 0.04329775
#> 5     -0.75 0.03202847
#> 6     -0.59 0.03440095
#> 7     -0.47 0.03143535
#> 8     -0.33 0.03736655
#> 9     -0.20 0.03321471
#> 10    -0.05 0.16725979
#> 11     0.04 0.11803084
#> 12     0.18 0.04685647
#> 13     0.28 0.03380783
#> 14     0.42 0.04389087
#> 15     0.56 0.04863582
#> 16     0.75 0.03855279
#> 17     0.89 0.04804270
#> 18     1.11 0.03914591
#> 19     1.35 0.03143535
#> 20     1.66 0.00118624
splitpoints(fit, var = "mod_scale", round = 2)
#>    location  proportion
#> 1      0.05 0.057523676
#> 2      0.10 0.051911610
#> 3      0.15 0.038933707
#> 4      0.21 0.064188004
#> 5      0.25 0.044896528
#> 6      0.30 0.035776920
#> 7      0.35 0.042090495
#> 8      0.39 0.046650298
#> 9      0.44 0.134338828
#> 10     0.49 0.032970887
#> 11     0.53 0.035426166
#> 12     0.58 0.043844265
#> 13     0.63 0.068747808
#> 14     0.68 0.047351806
#> 15     0.73 0.031217117
#> 16     0.78 0.043844265
#> 17     0.83 0.066994037
#> 18     0.87 0.062784988
#> 19     0.92 0.047702561
#> 20     0.95 0.002806033
# }
```
