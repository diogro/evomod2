# Found inbred lines from a population

Samples founders from a population and runs each set through a new life
cycle, usually
[`sib_mating()`](https://diogro.github.io/evomod2/reference/life_cycles.md)
or
[`selfing()`](https://diogro.github.io/evomod2/reference/life_cycles.md),
to make many inbred lines, as in the classical experiments that compare
the phenotypic variance of inbred lines with that of an outbred base
population.

## Usage

``` r
found_lines(
  pop,
  lines,
  size,
  regimes,
  life_cycle = sib_mating(),
  record_every = 1,
  seed = NULL,
  cores = 1
)

line_variances(x)

line_summary(x)

# S3 method for class 'evomod_lines'
print(x, ...)
```

## Arguments

- pop:

  an `evomod_population` (the base population).

- lines:

  number of lines.

- size:

  number of individuals per line in every generation.

- regimes:

  a regime or a list of regimes, see
  [regimes](https://diogro.github.io/evomod2/reference/regimes.md);
  often
  [`drift()`](https://diogro.github.io/evomod2/reference/regimes.md) or
  [`stabilizing()`](https://diogro.github.io/evomod2/reference/regimes.md).

- life_cycle:

  the life cycle of the lines, see
  [life_cycles](https://diogro.github.io/evomod2/reference/life_cycles.md).

- record_every:

  record statistics every this many generations.

- seed:

  optional seed passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before founding.

- cores:

  number of processes for
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html) (1:
  no parallelism; more than 1 does not work on Windows).

- x:

  an `evomod_lines` object.

- ...:

  unused.

## Value

`found_lines()`: an `evomod_lines` object, a list with `lines` (the line
populations), `base` (the generation of `pop` at founding), `size` and
`life_cycle`. `line_variances()` and `line_summary()`: data frames.

## Details

Each line starts from `size` individuals drawn at random, without
replacement, from `pop` (founders keep their genomes and phenotypes),
and inherits the model, generation count and optimum of `pop`; only the
life cycle changes. Each line then evolves through `regimes` with its
own records, which start with the founders. Every line gets its own
seed, drawn from R's generator after `set.seed(seed)`, so results do not
depend on `cores`.

- `line_variances()`: one row per line, recorded generation and trait,
  with the line's trait mean (`mean_z`), phenotypic (`P`), genetic (`G`)
  and mean environmental (`Ve`) variances, the homozygosity of the
  architecture's and of the variance-control loci, and, with
  variance-control loci, the mean of `m`.

- `line_summary()`: per generation and trait, averages over lines of the
  within-line variances (`P_within`, `G_within`, `Ve_within`), the
  variance among line means (`among`), the mean homozygosities and the
  number of lines.

## See also

[`homozygosity()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md),
[`environmental_variances()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md).

## Examples

``` r
model <- evomod_model(additive(10, 1), mutation(0.01, 0.1), env_sd = 1, init_sd = 0.3,
                      environment = variance_control(5, rate = 0.01, sd = 0.1,
                                                     init_sd = 0.3, dominance = 0.2))
base <- evolve(model, stabilizing(50, omega = 5), n = 200, seed = 1)
lines <- found_lines(base, lines = 20, size = 10, regimes = drift(10), seed = 2)
line_summary(lines)
#>    generation  trait  P_within   G_within Ve_within     among
#> 1          50 trait1 1.1210944 0.98003188 0.1554556 0.1862805
#> 2          51 trait1 0.7491979 0.63695122 0.1407577 0.6940896
#> 3          52 trait1 0.8330146 0.52251841 0.2017162 0.8553421
#> 4          53 trait1 0.5852906 0.34084602 0.1702209 1.0229412
#> 5          54 trait1 0.6860760 0.39878427 0.2113117 0.9464224
#> 6          55 trait1 0.3898020 0.28131616 0.2062448 1.6716272
#> 7          56 trait1 0.4745784 0.29416276 0.2245217 1.7453065
#> 8          57 trait1 0.3205305 0.14136769 0.2252295 1.5450237
#> 9          58 trait1 0.3309550 0.13140477 0.2181668 1.4789795
#> 10         59 trait1 0.3288875 0.06977155 0.2280297 1.8207180
#> 11         60 trait1 0.3306422 0.10355067 0.2165356 2.0074812
#>    homozygosity_trait homozygosity_variance lines
#> 1              0.0780                 0.085    20
#> 2              0.0930                 0.104    20
#> 3              0.2925                 0.370    20
#> 4              0.4045                 0.449    20
#> 5              0.5350                 0.562    20
#> 6              0.5960                 0.643    20
#> 7              0.6635                 0.689    20
#> 8              0.7300                 0.720    20
#> 9              0.8020                 0.746    20
#> 10             0.8110                 0.807    20
#> 11             0.8120                 0.839    20
```
