# Changelog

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
