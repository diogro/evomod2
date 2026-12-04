# Life cycles

- `wright_fisher()` (the default): discrete generations. Every
  generation, each individual mutates and the whole population is
  replaced by `n` offspring of parents drawn with probability
  proportional to fitness. Sire and dam are drawn independently, so an
  individual can mate with itself (probability about `1/n`); with
  `selfing = FALSE` the dam is always a different individual.

- `moran()`: overlapping generations. A generation is `n` birth-death
  events; at each event a random individual dies and is replaced by the
  offspring of two parents drawn with probability proportional to
  fitness (they can be the same individual, as in `wright_fisher()`).
  The offspring mutates with the model's per-generation rates, so the
  mutational input per generation is the same as with `wright_fisher()`.
  Drift per generation is about twice as strong as with
  `wright_fisher()` at the same `n`.

## Usage

``` r
wright_fisher(selfing = TRUE)

sib_mating(pairs = 1)

selfing(parents = 1)

moran()

viability_selection(mates = 2, offspring_per_mate = 2)
```

## Arguments

- selfing:

  if `FALSE`, an individual never mates with itself.

- pairs:

  number of breeding pairs per generation.

- parents:

  number of selfing parents per generation.

- mates:

  number of males each female mates with.

- offspring_per_mate:

  number of offspring per female and male.

## Value

An `evomod_life_cycle` object, for
[`evomod_model()`](https://diogro.github.io/evomod2/reference/evomod_model.md).

## Details

- `viability_selection()`: the life cycle of Jones, Arnold & Burger
  (2003, 2004, 2014). Half the population is female; each female mates
  with `mates` males drawn at random (males can mate many times) and has
  `offspring_per_mate` offspring with each. Zygotes mutate, survive with
  probability equal to their fitness (absolute, `W(z) <= 1`), and `n`
  adults are drawn at random from the survivors (if fewer than `n`
  survive, survivors are resampled to keep `n`). `n` must be even. With
  the defaults (2 mates, 2 offspring each), the effective population
  size is about `n`, as with `wright_fisher()`.

- `sib_mating()`: discrete generations of full-sib mating, the usual way
  of making inbred lines. Every generation, each individual mutates and
  `pairs` pairs of distinct parents are drawn with probability
  proportional to fitness; the `n` offspring are shared among the pairs
  (offspring `i` comes from pair `i` modulo `pairs`). With `pairs = 1`
  all members of a generation are full sibs, and the inbreeding
  coefficient follows \\F_t = (1 + 2 F\_{t-1} + F\_{t-2}) / 4\\.

- `selfing()`: discrete generations of self-fertilization. Every
  generation, each individual mutates and `parents` individuals are
  drawn with probability proportional to fitness; each produces its
  share of the `n` offspring by selfing. With `parents = 1` (single-seed
  descent), \\F_t = 1 - (1 - F_0) / 2^t\\.

Statistics are recorded, and directional or fluctuating optima move,
between generations.
[`found_lines()`](https://diogro.github.io/evomod2/reference/found_lines.md)
uses `sib_mating()` or `selfing()` to make many inbred lines from one
population.

## Examples

``` r
moran()
#> $type
#> [1] "moran"
#> 
#> attr(,"class")
#> [1] "evomod_life_cycle"
sib_mating()
#> $type
#> [1] "sib_mating"
#> 
#> $pairs
#> [1] 1
#> 
#> attr(,"class")
#> [1] "evomod_life_cycle"
wright_fisher(selfing = FALSE)
#> $type
#> [1] "wright_fisher"
#> 
#> $selfing
#> [1] FALSE
#> 
#> attr(,"class")
#> [1] "evomod_life_cycle"
```
