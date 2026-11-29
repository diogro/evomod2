# Pleiotropic vector mutation

A mutation model for
[`additive()`](https://diogro.github.io/evomod2/reference/architectures.md)
(and
[`multilinear()`](https://diogro.github.io/evomod2/reference/architectures.md))
architectures in which the size and the direction of an allele's effect
vector mutate separately, so the pattern of pleiotropy of an allele can
change more slowly than the size of its effect (Draghi & Wagner 2008).
Write an allele's effect as \\e = r u\\, with \\u\\ a unit vector.

## Usage

``` r
pleiotropic_mutation(rate_size, sd_size, rate_direction, sd_direction)
```

## Arguments

- rate_size, rate_direction:

  mutation probabilities per allele per generation for the size and the
  direction of the effect.

- sd_size:

  standard deviation of size mutations.

- sd_direction:

  standard deviation of the perturbation of the unit direction, per
  trait.

## Value

An `evomod_mutation` object.

## Details

- A **size mutation** (probability `rate_size` per allele per
  generation) adds \\\mathrm{Normal}(0, s_r^2)\\ to \\r\\, keeping the
  direction (if \\r\\ changes sign, the vector reverses).

- A **direction mutation** (probability `rate_direction`) replaces \\u\\
  by \\(u + \delta) / \lVert u + \delta \rVert\\, with \\\delta \sim
  \mathrm{Normal}(0, s_u^2 I)\\, keeping the size. For small
  `sd_direction` the root mean square angle turned is about
  `sd_direction * sqrt(traits - 1)` radians.

An allele with no effect (\\e = 0\\, the reference allele when
`init_sd = 0`) has no direction: a size mutation gives it a direction
drawn uniformly on the sphere, and a direction mutation leaves it
unchanged. Start populations with `init_sd > 0` to give every allele a
direction (uniform on the sphere, since the initial effects are
isotropic normal draws).

Setting `rate_direction = 0` keeps every allele's direction for ever (up
to sign), so selection can only sort existing directions; large
`sd_direction` makes every direction mutation a fresh, uniform
direction.

## References

Draghi, J. & Wagner, G. P. (2008). Evolution of evolvability in a
developmental model. *Evolution* 62, 301-315.

## Examples

``` r
# direction changes ten times more slowly than size
m <- evomod_model(additive(loci = 50, traits = 4),
                  pleiotropic_mutation(rate_size = 1e-4, sd_size = sqrt(0.1),
                                       rate_direction = 1e-5, sd_direction = sqrt(0.1)),
                  init_sd = 0.1, env_sd = 1)
```
