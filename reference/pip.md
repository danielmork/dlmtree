# Calculates posterior inclusion probabilities (PIPs) for modifiers in HDLM & HDLMM

Method for calculating posterior inclusion probabilities (PIPs) for
modifiers in HDLM & HDLMM

## Usage

``` r
pip(object, type = 1)
```

## Arguments

- object:

  An object of class dlmtree.

- type:

  Type=1 indicates single modifier PIPs. Type=2 indicates joint modifier
  PIPs for two modifiers.

## Value

numeric vector of PIPs named with modifiers (type=1) or data.frame of
PIPs with the following columns (type=2):

- var1:

  first modifier of joint modifiers

- var2:

  second modifier of joint modifiers

- pip:

  joint PIPs for the two modifiers

## Details

pip

## Examples

``` r
# \donttest{
# Posterior inclusion probability with HDLM 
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
pip(fit)
#>   mod_num   mod_bin mod_scale        c1        c2        c3        c4        c5 
#>     1.000     0.040     1.000     0.055     0.065     0.105     0.065     0.095 
#>        b1        b2        b3        b4        b5 
#>     0.085     0.085     0.045     0.065     0.065 
pip(fit, type = 2)
#>          var1      var2   pip
#> 3     mod_num mod_scale 1.000
#> 27  mod_scale   mod_num 1.000
#> 1     mod_num   mod_num 0.765
#> 29  mod_scale mod_scale 0.755
#> 34  mod_scale        c5 0.065
#> 94         c5 mod_scale 0.065
#> 8     mod_num        c5 0.055
#> 92         c5   mod_num 0.055
#> 32  mod_scale        c3 0.045
#> 38  mod_scale        b4 0.045
#> 68         c3 mod_scale 0.045
#> 146        b4 mod_scale 0.045
#> 6     mod_num        c3 0.040
#> 12    mod_num        b4 0.040
#> 66         c3   mod_num 0.040
#> 144        b4   mod_num 0.040
#> 10    mod_num        b2 0.035
#> 33  mod_scale        c4 0.035
#> 81         c4 mod_scale 0.035
#> 99         c5        c5 0.035
#> 118        b2   mod_num 0.035
#> 9     mod_num        b1 0.030
#> 13    mod_num        b5 0.030
#> 35  mod_scale        b1 0.030
#> 105        b1   mod_num 0.030
#> 107        b1 mod_scale 0.030
#> 157        b5   mod_num 0.030
#> 4     mod_num        c1 0.025
#> 11    mod_num        b3 0.025
#> 31  mod_scale        c2 0.025
#> 40         c1   mod_num 0.025
#> 55         c2 mod_scale 0.025
#> 131        b3   mod_num 0.025
#> 7     mod_num        c4 0.020
#> 16    mod_bin mod_scale 0.020
#> 28  mod_scale   mod_bin 0.020
#> 30  mod_scale        c1 0.020
#> 36  mod_scale        b2 0.020
#> 42         c1 mod_scale 0.020
#> 73         c3        c5 0.020
#> 75         c3        b2 0.020
#> 79         c4   mod_num 0.020
#> 97         c5        c3 0.020
#> 120        b2 mod_scale 0.020
#> 123        b2        c3 0.020
#> 39  mod_scale        b5 0.015
#> 45         c1        c3 0.015
#> 69         c3        c1 0.015
#> 71         c3        c3 0.015
#> 100        c5        b1 0.015
#> 112        b1        c5 0.015
#> 159        b5 mod_scale 0.015
#> 5     mod_num        c2 0.010
#> 21    mod_bin        c5 0.010
#> 37  mod_scale        b3 0.010
#> 44         c1        c2 0.010
#> 52         c1        b5 0.010
#> 53         c2   mod_num 0.010
#> 56         c2        c1 0.010
#> 76         c3        b3 0.010
#> 85         c4        c4 0.010
#> 86         c4        c5 0.010
#> 88         c4        b2 0.010
#> 93         c5   mod_bin 0.010
#> 98         c5        c4 0.010
#> 101        c5        b2 0.010
#> 124        b2        c4 0.010
#> 125        b2        c5 0.010
#> 133        b3 mod_scale 0.010
#> 136        b3        c3 0.010
#> 160        b5        c1 0.010
#> 17    mod_bin        c1 0.005
#> 19    mod_bin        c3 0.005
#> 23    mod_bin        b2 0.005
#> 24    mod_bin        b3 0.005
#> 41         c1   mod_bin 0.005
#> 47         c1        c5 0.005
#> 50         c1        b3 0.005
#> 58         c2        c3 0.005
#> 60         c2        c5 0.005
#> 63         c2        b3 0.005
#> 64         c2        b4 0.005
#> 67         c3   mod_bin 0.005
#> 70         c3        c2 0.005
#> 89         c4        b3 0.005
#> 95         c5        c1 0.005
#> 96         c5        c2 0.005
#> 102        c5        b3 0.005
#> 115        b1        b3 0.005
#> 116        b1        b4 0.005
#> 119        b2   mod_bin 0.005
#> 128        b2        b3 0.005
#> 132        b3   mod_bin 0.005
#> 134        b3        c1 0.005
#> 135        b3        c2 0.005
#> 137        b3        c4 0.005
#> 138        b3        c5 0.005
#> 139        b3        b1 0.005
#> 140        b3        b2 0.005
#> 142        b3        b4 0.005
#> 148        b4        c2 0.005
#> 152        b4        b1 0.005
#> 154        b4        b3 0.005
#> 2     mod_num   mod_bin 0.000
#> 14    mod_bin   mod_num 0.000
#> 15    mod_bin   mod_bin 0.000
#> 18    mod_bin        c2 0.000
#> 20    mod_bin        c4 0.000
#> 22    mod_bin        b1 0.000
#> 25    mod_bin        b4 0.000
#> 26    mod_bin        b5 0.000
#> 43         c1        c1 0.000
#> 46         c1        c4 0.000
#> 48         c1        b1 0.000
#> 49         c1        b2 0.000
#> 51         c1        b4 0.000
#> 54         c2   mod_bin 0.000
#> 57         c2        c2 0.000
#> 59         c2        c4 0.000
#> 61         c2        b1 0.000
#> 62         c2        b2 0.000
#> 65         c2        b5 0.000
#> 72         c3        c4 0.000
#> 74         c3        b1 0.000
#> 77         c3        b4 0.000
#> 78         c3        b5 0.000
#> 80         c4   mod_bin 0.000
#> 82         c4        c1 0.000
#> 83         c4        c2 0.000
#> 84         c4        c3 0.000
#> 87         c4        b1 0.000
#> 90         c4        b4 0.000
#> 91         c4        b5 0.000
#> 103        c5        b4 0.000
#> 104        c5        b5 0.000
#> 106        b1   mod_bin 0.000
#> 108        b1        c1 0.000
#> 109        b1        c2 0.000
#> 110        b1        c3 0.000
#> 111        b1        c4 0.000
#> 113        b1        b1 0.000
#> 114        b1        b2 0.000
#> 117        b1        b5 0.000
#> 121        b2        c1 0.000
#> 122        b2        c2 0.000
#> 126        b2        b1 0.000
#> 127        b2        b2 0.000
#> 129        b2        b4 0.000
#> 130        b2        b5 0.000
#> 141        b3        b3 0.000
#> 143        b3        b5 0.000
#> 145        b4   mod_bin 0.000
#> 147        b4        c1 0.000
#> 149        b4        c3 0.000
#> 150        b4        c4 0.000
#> 151        b4        c5 0.000
#> 153        b4        b2 0.000
#> 155        b4        b4 0.000
#> 156        b4        b5 0.000
#> 158        b5   mod_bin 0.000
#> 161        b5        c2 0.000
#> 162        b5        c3 0.000
#> 163        b5        c4 0.000
#> 164        b5        c5 0.000
#> 165        b5        b1 0.000
#> 166        b5        b2 0.000
#> 167        b5        b3 0.000
#> 168        b5        b4 0.000
#> 169        b5        b5 0.000
# }
```
