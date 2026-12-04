# Environmental variance, variance control and homozygosity

Statistics recorded during
[`evolve()`](https://diogro.github.io/evomod2/reference/evolve.md) (from
evomod2 0.3.0 on):

## Usage

``` r
environmental_variances(pop)

homozygosity(pop)

canalizer_values(pop)
```

## Arguments

- pop:

  an `evomod_population`.

## Value

A data frame, or for `canalizer_values()` a list of two matrices.

## Details

- `environmental_variances()`: for each trait, the mean environmental
  variance of the population (`Ve`, the mean over individuals of
  `env_sd^2 * s^2`, or `env_sd^2` without
  [`variance_control()`](https://diogro.github.io/evomod2/reference/variance_control.md)
  loci), next to the phenotypic variance `P`. With variance-control
  loci, also the mean (`m_mean`) and variance (`m_var`) of their value
  `m` (the same for every trait unless `per_trait = TRUE`).

- `homozygosity()`: the fraction of loci whose two alleles are
  identical, for the architecture's loci (`trait_loci`) and the
  variance-control loci (`variance_loci`, `NA` without them). With
  continuous allelic effects two alleles are identical only when they
  are copies of one allele, so in lines founded from a population with
  no identical alleles this tracks the inbreeding coefficient F (new
  mutations aside).

- `canalizer_values()`: for the current population, the value `m` of the
  variance-control loci of every individual (`m`, `k x n`) and the scale
  of its environmental effect on each trait (`scale`, `traits x n`).

## See also

[`variance_control()`](https://diogro.github.io/evomod2/reference/variance_control.md),
[`found_lines()`](https://diogro.github.io/evomod2/reference/found_lines.md).

## Examples

``` r
model <- evomod_model(additive(10, 1), mutation(0.01, 0.1), env_sd = 1,
                      environment = variance_control(5, rate = 0.01, sd = 0.2))
pop <- evolve(model, stabilizing(20, omega = 5), n = 100, seed = 1)
tail(environmental_variances(pop))
#>    generation  trait       Ve         P       m_mean      m_var
#> 16         15 trait1 1.026845 1.0036762 -0.009570101 0.07683010
#> 17         16 trait1 1.064827 1.1067286  0.035406506 0.05576442
#> 18         17 trait1 1.064086 0.8786706  0.026806852 0.07432629
#> 19         18 trait1 1.053599 1.1805203  0.016624667 0.07376634
#> 20         19 trait1 1.110661 0.9634164  0.074889295 0.06085784
#> 21         20 trait1 1.133527 1.1351416  0.098909199 0.05310864
tail(homozygosity(pop))
#>    generation trait_loci variance_loci
#> 16         15      0.771         0.700
#> 17         16      0.778         0.696
#> 18         17      0.750         0.716
#> 19         18      0.719         0.678
#> 20         19      0.680         0.680
#> 21         20      0.678         0.630
str(canalizer_values(pop))
#> List of 2
#>  $ m    : num [1, 1:100] 0.1768 0.0536 0.328 0.4255 0.4988 ...
#>  $ scale: num [1, 1:100] 1.09 1.03 1.18 1.24 1.28 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr "trait1"
#>   .. ..$ : NULL
```
