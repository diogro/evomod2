# Changelog

## evomod2 0.3.1

- **Breaking:** `variance_control(scale = "linear")` now means an
  environmental variance that is linear in `m`:
  `s = sqrt(max(0, 1 + m))`, so the variance is
  `env_sd^2 * max(0, 1 + m)`. This scale has no curvature, so only
  dominance makes inbreeding change the mean environmental variance.
- The scale that 0.3.0 called `"linear"` (`s = max(0, 1 + m)`, variance
  `env_sd^2 * max(0, 1 + m)^2`) is now `scale = "quadratic"`. Code that
  used `scale = "linear"` in 0.3.0 must switch to `"quadratic"` to get
  the same results. The default, `"exponential"`, is unchanged.

## evomod2 0.3.0

Genetic control of the environmental variance, and inbred lines.

- [`variance_control()`](https://diogro.github.io/evomod2/reference/variance_control.md):
  loci whose genotype sets the environmental variance of an individual,
  `z = x + env_sd * s(m) * e`, with an exponential or a linear scale,
  one value for all traits or one per trait, any dominance between
  alleles, and their own mutation rate. Pass it to
  `evomod_model(..., environment = )`. Their alleles are the last
  columns of the genomes; the analysis functions use only the
  architecture’s loci.
- New life cycles:
  [`sib_mating()`](https://diogro.github.io/evomod2/reference/life_cycles.md)
  (full-sib mating) and
  [`selfing()`](https://diogro.github.io/evomod2/reference/life_cycles.md);
  `wright_fisher(selfing = FALSE)` forbids self-fertilization.
- [`found_lines()`](https://diogro.github.io/evomod2/reference/found_lines.md)
  founds many inbred lines from a population, with
  [`line_variances()`](https://diogro.github.io/evomod2/reference/found_lines.md)
  and
  [`line_summary()`](https://diogro.github.io/evomod2/reference/found_lines.md)
  for the variance within and among lines.
- New recorded statistics: the mean environmental variance, the
  homozygosity of the architecture’s and of the variance-control loci,
  and the mean and variance of the variance-control value; read them
  with
  [`environmental_variances()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md)
  and
  [`homozygosity()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md).
  [`canalizer_values()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md)
  gives the variance-control value of every individual.
- Models that use none of these features give exactly the results of
  0.2.0 (tested against stored runs).

## evomod2 0.2.0

- [`pleiotropic_mutation()`](https://diogro.github.io/evomod2/reference/pleiotropic_mutation.md):
  the size and the direction of a locus’s effect vector mutate
  separately.

## evomod2 0.1.0

First version.

- Genetic architectures: additive, multilinear epistasis (one tensor for
  all pairs of loci, or one per pair), the binary ontogenetic matrix of
  Melo & Marroig (2015) and the contribution matrix of do O & Whitlock
  (2023).
- Mutation as a random walk or house of cards; unlinked loci or a
  genetic map.
- Wright-Fisher, Moran and viability-selection life cycles.
- Selection regimes, including corridor selection and a fluctuating
  optimum.
- Analysis of the recorded populations: genic and linkage-disequilibrium
  decomposition of G (shuffle-based), mutational and additive
  covariance, and matrix statistics.
- Vignettes reproducing Melo & Marroig (2015) and Jones, Bürger & Arnold
  (2014), and on fluctuating environments, architectures and mutation
  models.
- Validation against the Julia port (EvoMod.Sim).
