# evomod2

Individual-based simulations of the evolution of genetic architecture in
multivariate quantitative traits. Genotype-phenotype maps can be
additive, multilinear epistatic (one tensor shared by all pairs of loci,
or one per pair), a binary ontogenetic matrix (Melo & Marroig 2015) or a
contribution matrix (do O & Whitlock 2023); mutation can be a random
walk or house of cards; loci can be unlinked or on a genetic map;
populations can have discrete generations, overlapping generations,
separate sexes with viability selection, full-sib mating or selfing; the
environmental variance can be under genetic control; and the optimum can
be stable, move steadily or fluctuate. The analysis tools split G into
its pleiotropic and linkage disequilibrium parts and its additive and
epistatic parts, and measure the mutational covariance matrix M. The
simulation engine is written in C++ (Rcpp + RcppArmadillo); everything
is driven from R.

Documentation and articles: <https://diogro.github.io/evomod2/>.

evomod2 extends the model of Melo & Marroig (2015, *PNAS*
[10.1073/pnas.1322632112](https://doi.org/10.1073/pnas.1322632112)). The
Julia package [EvoMod.jl](https://github.com/diogro/EvoMod.jl) has an
implementation of the same engine in Julia (`EvoMod.Sim`, same function
names), used for prototyping new models and for cross-checking this
package.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("diogro/evomod2")
```

A C++ compiler is needed (Xcode command line tools on macOS, Rtools on
Windows).

## Usage

A model combines a genetic architecture, a mutation model, environmental
noise, recombination and a life cycle. A population then evolves through
a list of selection regimes.

``` r

library(evomod2)

# pairwise multilinear epistasis between 50 loci affecting 2 traits
eps <- array(0, c(2, 2, 2))
eps[1, 1, 1] <- 0.05            # positive directional epistasis on trait 1
model <- evomod_model(
  architecture = multilinear(loci = 50, traits = 2, epsilon = eps),
  mutation = mutation(rate = 0.005, cov = 0.05),
  env_sd = 1
)

pop <- evolve(model, n = 1000, record_every = 20, seed = 1,
              regimes = list(stabilizing(2000, omega = 20),
                             directional(2000, delta_theta = c(0.005, 0), omega = 20)))

plot(pop)                 # mean genotypic values and optima
plot(pop, "variances")    # additive genetic variances
trait_means(pop)          # recorded statistics as data frames
variances(pop)
g_matrices(pop)           # G matrices by generation

pop <- evolve(pop, stabilizing(500, omega = 20))   # continue the same population
```

The other components are chosen the same way, for example:

``` r

evomod_model(
  architecture = multilinear(20, 2, epsilon = pairwise_epsilon(20, 2, sd = 1)),  # one tensor per pair of loci
  mutation = hoc_mutation(rate = 0.0005, cov = 0.2),          # house of cards
  env_sd = 1,
  recombination = genetic_map(chromosomes = 2, length = 0.5),
  life_cycle = viability_selection(mates = 2, offspring_per_mate = 2))
fluctuating(5000, every = 10, step = 0.2, omega = 1, structure = list(1:2, 3:4))
```

### Genic and linkage disequilibrium parts of G

For architectures where genotypic values are sums of allele effects
([`additive()`](https://diogro.github.io/evomod2/reference/architectures.md),
[`binary_b()`](https://diogro.github.io/evomod2/reference/architectures.md)),
G splits into a genic part, the G expected without linkage
disequilibrium (twice the sum over loci of the covariance of allele
effects), and the part due to linkage disequilibrium between loci:

``` r

model <- evomod_model(additive(loci = 50, traits = 4), mutation(0.0005, 0.2), env_sd = 0.8,
                      recombination = genetic_map(chromosomes = 2, length = 0.5))
pop <- evolve(model, stabilizing(2000, omega = 10), n = 1000, record_every = 50, seed = 1)
g_decomposition(pop)           # G, genic and ld for the current population
g_matrices(pop, "ld")          # the LD part at every recorded generation
```

Pleiotropy shows up in the genic part (one allele affecting several
traits), while correlations built by selection between loci show up in
the LD part (see Melo, Marroig & Wolf 2019 for this decomposition of
genetic covariance and its evolutionary consequences).

For any architecture, including
[`multilinear()`](https://diogro.github.io/evomod2/reference/architectures.md),
the split can be estimated by shuffling alleles among individuals at
each locus, which removes associations between loci but keeps allele
frequencies (as in do O & Whitlock 2023):

``` r

g_decomposition(pop, method = "shuffle", shuffles = 20)
```

### Additive and epistatic parts of G

With epistasis, part of G is not additive.
[`additive_covariance()`](https://diogro.github.io/evomod2/reference/additive_covariance.md)
estimates the additive genetic covariance by least squares, from the
state of every locus, for any architecture; `G - additive` is the
epistatic part:

``` r

additive_covariance(pop)       # G, additive and nonadditive
```

### Mutational covariance

[`mutational_covariance()`](https://diogro.github.io/evomod2/reference/mutational_covariance.md)
applies single mutations to genomes drawn from the population and
measures their effects on genotypic values. It returns the mean effect,
the covariance of the effects of one mutation, and the mutational
(co)variance input per generation, `M`. With epistasis or a binary B
matrix, mutational effects depend on the genetic background, so `M`
itself evolves:

``` r

mutational_covariance(pop, n = 10000)
```

### Matrix statistics

[`avg_corr()`](https://diogro.github.io/evomod2/reference/avg_corr.md)
(average correlations within and between modules, and their ratio),
[`autonomy()`](https://diogro.github.io/evomod2/reference/matrix_statistics.md)
and
[`mean_autonomy()`](https://diogro.github.io/evomod2/reference/matrix_statistics.md)
(Hansen & Houle 2008),
[`eigen_variance()`](https://diogro.github.io/evomod2/reference/matrix_statistics.md)
(proportion of variance per principal component), and
[`mean_fitness()`](https://diogro.github.io/evomod2/reference/statistics.md)
and
[`local_effects()`](https://diogro.github.io/evomod2/reference/genomes.md)
for the population itself.

### Documentation

- [`vignette("evomod2")`](https://diogro.github.io/evomod2/articles/evomod2.md):
  getting started, models, regimes, recorded statistics, G
  decomposition.
- [`vignette("architectures")`](https://diogro.github.io/evomod2/articles/architectures.md):
  binary B, additive and multilinear architectures; epistasis; linkage
  and the genic/LD parts of G.
- [`vignette("mutation-models")`](https://diogro.github.io/evomod2/articles/mutation-models.md):
  random walk and house of cards mutation (`persistence`,
  [`hoc_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md)):
  neutral equilibria, stabilizing selection and a moving optimum.
- [`vignette("melo-marroig-2015")`](https://diogro.github.io/evomod2/articles/melo-marroig-2015.md):
  reproducing the simulations of Melo & Marroig (2015), with results of
  a full run.
- [`vignette("jones-burger-arnold-2014")`](https://diogro.github.io/evomod2/articles/jones-burger-arnold-2014.md):
  reproducing Jones, Bürger & Arnold (2014) on the evolution of the
  mutational matrix M under epistasis, with results of a full run.
- [`vignette("fluctuating-environments")`](https://diogro.github.io/evomod2/articles/fluctuating-environments.md):
  the claims of do O & Whitlock
  2023. about fluctuating optima, tested on four genetic architectures,
        with results of a full run.
- Command-line examples in
  `system.file("examples", package = "evomod2")`:
  `corridor_selection.R`, `corridor_linkage.R`, `melo_marroig_2015.R`,
  `fluctuating_environments.R`, `jones_burger_arnold_2014.R`.

All of them are also on the website,
<https://diogro.github.io/evomod2/>, or install with
`remotes::install_github("diogro/evomod2", build_vignettes = TRUE)` to
get them locally.

### The model

- **Genomes**: each allele carries an effect vector in trait space; the
  effect of a locus, \\Y_l\\, is the sum of its two alleles. Effects are
  measured from the reference genotype (all effects zero), where new
  populations start unless `init_sd > 0`.
- **Architectures**:
  - [`additive()`](https://diogro.github.io/evomod2/reference/architectures.md):
    \\x = \sum_l Y_l\\.
  - [`multilinear()`](https://diogro.github.io/evomod2/reference/architectures.md):
    \\x = S + \sum\_{i\<j} \varepsilon(Y_i, Y_j)\\ with \\S = \sum_l
    Y_l\\ and a traits × traits × traits tensor \\\varepsilon\\ shared
    by all pairs of loci (Hansen & Wagner 2001;
    [`random_epsilon()`](https://diogro.github.io/evomod2/reference/random_epsilon.md)),
    or a different tensor for every pair of loci (Jones, Bürger & Arnold
    2014;
    [`pairwise_epsilon()`](https://diogro.github.io/evomod2/reference/pairwise_epsilon.md)).
  - [`contribution_matrix()`](https://diogro.github.io/evomod2/reference/architectures.md):
    the model of do O & Whitlock (2023), \\x = C a\\ with weight genes
    \\a\\ and contribution genes \\C\\ as separate loci, used with
    [`contribution_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md).
  - [`binary_b()`](https://diogro.github.io/evomod2/reference/architectures.md):
    the model of Melo & Marroig (2015). Each allele has a scalar effect
    \\y\\ and a column of a binary matrix \\B\\ saying which traits it
    affects, \\x = B y\\. Used with
    [`binary_b_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md),
    which mutates \\y\\ and the entries of \\B\\ separately
    (`b_mutation = "random"` reproduces the B mutation of the published
    simulations, which changed entries at half the nominal rate).

  [`local_effects()`](https://diogro.github.io/evomod2/reference/genomes.md)
  gives each locus’s effect in the background of the rest of the genome.
- **Phenotypes**: \\z = x + e\\, \\e \sim N(0, \sigma_e^2 I)\\ with
  \\\sigma_e\\ = `env_sd`. With
  `evomod_model(..., environment = variance_control())`, extra loci set
  the scale of the environmental effect: \\z = x + \sigma_e\\ s(m) \odot
  e\\, where \\m\\ is the value of the variance-control loci and \\s(m)
  = e^{m/2}\\ (environmental variance \\\sigma_e^2 e^m\\) or \\\max(0,
  1 + m)\\. A locus with alleles \\a_1, a_2\\ adds \\2\[(1 - h)\min(a_1,
  a_2) + h\max(a_1, a_2)\]\\ to \\m\\, so dominance \\h \< 0.5\\ makes
  alleles that raise the variance partially recessive (Hill & Mulder
  2010; Wagner, Booth & Bagheri-Chaichian 1997).
  [`environmental_variances()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md)
  and
  [`canalizer_values()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md)
  read the results.
- **Life cycle**: discrete generations
  ([`wright_fisher()`](https://diogro.github.io/evomod2/reference/life_cycles.md),
  the default) or overlapping generations
  ([`moran()`](https://diogro.github.io/evomod2/reference/life_cycles.md):
  a generation is \\n\\ birth-death events, each replacing a random
  individual by the offspring of two parents drawn in proportion to
  fitness), or the life cycle of Jones et al.
  ([`viability_selection()`](https://diogro.github.io/evomod2/reference/life_cycles.md):
  separate sexes, females mating with several males, viability selection
  on zygotes); `evomod_model(..., life_cycle = moran())`. For
  inbreeding,
  [`sib_mating()`](https://diogro.github.io/evomod2/reference/life_cycles.md)
  (full-sib mating) and
  [`selfing()`](https://diogro.github.io/evomod2/reference/life_cycles.md);
  `wright_fisher(selfing = FALSE)` forbids self-fertilization.
- **Inbred lines**:
  [`found_lines()`](https://diogro.github.io/evomod2/reference/found_lines.md)
  samples founders from a population and runs many lines under a new
  life cycle;
  [`line_summary()`](https://diogro.github.io/evomod2/reference/found_lines.md)
  gives the variances within and among lines, and
  [`homozygosity()`](https://diogro.github.io/evomod2/reference/environmental_statistics.md)
  tracks inbreeding.
- **Mutation**: each allele mutates with probability `rate` per
  generation
  ([`mutation()`](https://diogro.github.io/evomod2/reference/mutation.md)
  adds a multivariate normal vector with covariance `cov`;
  [`binary_b_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md)
  and
  [`contribution_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md)
  have their own rates for each kind of gene). A mutation replaces an
  allele’s effect \\e\\ by \\\rho\\ e + \delta\\, with \\\rho\\ =
  `persistence` and \\\delta\\ a fresh draw; `persistence = 1` (default)
  is a random walk, `0` the house of cards model
  ([`hoc_mutation()`](https://diogro.github.io/evomod2/reference/mutation.md)),
  for every architecture.
  [`pleiotropic_mutation()`](https://diogro.github.io/evomod2/reference/pleiotropic_mutation.md)
  mutates the size and the direction of an allele’s effect vector
  separately, at their own rates (Draghi & Wagner 2008), so the pattern
  of pleiotropy can change more slowly than the size of the effects.
- **Recombination**: loci are unlinked by default.
  `genetic_map(chromosomes, length)` places loci evenly along
  chromosomes (Haldane map function), and `linkage(rates)` sets the
  recombination fraction between each pair of neighbouring loci; pass
  either as `evomod_model(..., recombination = )`.
- **Regimes**:
  [`drift()`](https://diogro.github.io/evomod2/reference/regimes.md),
  [`stabilizing()`](https://diogro.github.io/evomod2/reference/regimes.md),
  [`directional()`](https://diogro.github.io/evomod2/reference/regimes.md)
  (the optimum moves steadily) and
  [`fluctuating()`](https://diogro.github.io/evomod2/reference/regimes.md)
  (the optimum jumps up or down every few generations, all traits
  together, independently, or in blocks; do O & Whitlock 2023).
- **Each generation**: the optimum moves (directional and fluctuating
  regimes), fitness \\w = \exp(-\tfrac{1}{2} (z - \theta)^\top
  \Omega^{-1} (z - \theta))\\ is computed, and the life cycle produces
  the next generation: with
  [`wright_fisher()`](https://diogro.github.io/evomod2/reference/life_cycles.md),
  every individual mutates and \\n\\ offspring are produced from parents
  drawn with probability proportional to fitness; with
  [`moran()`](https://diogro.github.io/evomod2/reference/life_cycles.md),
  \\n\\ birth-death events; with
  [`viability_selection()`](https://diogro.github.io/evomod2/reference/life_cycles.md),
  matings, zygotes surviving with probability \\w\\, and regulation back
  to \\n\\. Offspring inherit alleles through the model’s recombination.
- **Random numbers** come from R’s generator:
  [`set.seed()`](https://rdrr.io/r/base/Random.html) or `seed` makes
  runs reproducible, and continuing a population gives the same result
  as a single run.

## Extending evomod2

The engine is a set of C++ components declared in `src/evomod.h`:

| Interface | Role | Implementations |
|----|----|----|
| `Architecture` | genome → genotypic value, local effects | `Additive`, `Multilinear`, `MultilinearPairwise`, `BinaryB`, `ContributionMatrix` |
| `Mutation` | changes allelic effects | `GaussianMutation`, `BinaryBMutation`, `ContributionMutation` |
| `Fitness` | phenotypes → log fitness | `GaussianFitness` |
| `Recombination` | parents → offspring genome | `FreeRecombination`, `LinkageMap` |
| `Environment` | genome → scale of the environmental effect | `VarianceControl` |

Regimes and life cycles are handled in the generation loop
(`evolve_cpp()` in `src/simulate.cpp`).

To add, for example, a new architecture:

1.  Derive a class from `Architecture` in `src/evomod.h` and implement
    `genotypic_value()` and
    [`local_effects()`](https://diogro.github.io/evomod2/reference/genomes.md)
    in `src/components.cpp`.
2.  Add a case to `make_architecture()` that builds it from the list the
    R constructor returns.
3.  Write the R constructor in `R/architecture.R`, returning
    `structure(list(type = "<name>", loci, traits, state_rows, mutation_type, ...), class = "evomod_architecture")`.
    `state_rows` is the number of rows of a genome (one column per
    allele): `traits` for an effect vector per allele, `traits + 1` for
    [`binary_b()`](https://diogro.github.io/evomod2/reference/architectures.md).
    `mutation_type` is the mutation model the architecture works with;
    if the genome needs a special starting state, add it to
    `init_genomes()`.
4.  Add tests in `tests/testthat/` (compare with an explicit, slow R
    version of the same map), and, for new models, prototype and
    cross-check against EvoMod.jl.

[DEVELOPMENT.md](https://diogro.github.io/evomod2/DEVELOPMENT.md)
describes the generation loop, the interfaces, random numbers, building
and testing in more detail, and
[AGENTS.md](https://diogro.github.io/evomod2/AGENTS.md) summarises how
to use the package for AI coding agents.

## Validation

The scripts in `validation/` run matching simulations in evomod2 and in
another implementation, and compare replicate means of G matrices and
trait means:

``` sh
# against EvoMod.Sim, the Julia implementation of evomod2: additive and
# multilinear models, binary B with Moran, contribution matrix with a
# fluctuating optimum, pairwise epistasis with viability selection, house of
# cards on a genetic map
Rscript validation/cross_check.R path/to/EvoMod.jl 100 8
# binary B model against the original C code (lem-usp/evomod, c-gsl; needs GSL)
Rscript validation/cross_check_c.R path/to/evomod/c-gsl 100 8
```

`EvoMod.Sim` has the same components and function names as evomod2,
written again in Julia with another random number generator, so models
can be prototyped in Julia and each implementation checks the other. The
C code is an independent implementation of the binary B model.

The C code moves the optimum after each generation and skips the first
directional step, so under directional selection its trait means lag
evomod2’s by about two generations of optimum movement.

## References

### Models implemented

- **Binary B matrix:** Wagner, G. P. (1989). Multivariate
  mutation-selection balance with constrained pleiotropic effects.
  *Genetics*, 122(1), 223-234.
  [doi:10.1093/genetics/122.1.223](https://doi.org/10.1093/genetics/122.1.223);
  Melo, D., & Marroig, G. (2015). Directional selection can drive the
  evolution of modularity in complex traits. *PNAS*, 112(2), 470-475.
  [doi:10.1073/pnas.1322632112](https://doi.org/10.1073/pnas.1322632112)
- **Multilinear epistasis:** Hansen, T. F., & Wagner, G. P. (2001).
  Modeling genetic architecture: a multilinear theory of gene
  interaction. *Theoretical Population Biology*, 59(1), 61-86.
  [doi:10.1006/tpbi.2000.1508](https://doi.org/10.1006/tpbi.2000.1508);
  Hermisson, J., Hansen, T. F., & Wagner, G. P. (2003). Epistasis in
  polygenic traits and the evolution of genetic architecture under
  stabilizing selection. *The American Naturalist*, 161(5), 708-734.
  [doi:10.1086/374204](https://doi.org/10.1086/374204)
- **Additive pleiotropic mutation, random epistasis between pairs of
  loci, and the
  [`viability_selection()`](https://diogro.github.io/evomod2/reference/life_cycles.md)
  life cycle:** Jones, A. G., Arnold, S. J., & Bürger, R. (2003).
  Stability of the G-matrix in a population experiencing pleiotropic
  mutation, stabilizing selection, and genetic drift. *Evolution*,
  57(8), 1747-1760.
  [doi:10.1554/02-631](https://doi.org/10.1554/02-631); Jones, A. G.,
  Arnold, S. J., & Bürger, R. (2004). Evolution and stability of the
  G-matrix on a landscape with a moving optimum. *Evolution*, 58(8),
  1639-1654. [doi:10.1554/03-651](https://doi.org/10.1554/03-651);
  Jones, A. G., Bürger, R., & Arnold, S. J. (2014). Epistasis and
  natural selection shape the mutational architecture of complex traits.
  *Nature Communications*, 5, 3709.
  [doi:10.1038/ncomms4709](https://doi.org/10.1038/ncomms4709)
- **Contribution matrix and fluctuating optima:** do O, I., &
  Whitlock, M. C. (2023). The evolution of genetic covariance and
  modularity as a result of multigenerational environmental fluctuation.
  *Evolution Letters*, 7(6), 457-466.
  [doi:10.1093/evlett/qrad048](https://doi.org/10.1093/evlett/qrad048)
- **House of cards mutation:** Kingman, J. F. C. (1978). A simple model
  for the balance between selection and mutation. *Journal of Applied
  Probability*, 15(1), 1-12.
  [doi:10.2307/3213231](https://doi.org/10.2307/3213231); Turelli, M.
  (1984). Heritable genetic variation via mutation-selection balance:
  Lerch’s zeta meets the abdominal bristle. *Theoretical Population
  Biology*, 25(2), 138-193.
  [doi:10.1016/0040-5809(84)90017-0](https://doi.org/10.1016/0040-5809(84)90017-0);
  Zeng, Z.-B., & Cockerham, C. C. (1993). Mutation models and
  quantitative genetic variation. *Genetics*, 133(3), 729-736.
  [doi:10.1093/genetics/133.3.729](https://doi.org/10.1093/genetics/133.3.729)
- **Genetic map:** Haldane, J. B. S. (1919). The combination of linkage
  values and the calculation of distances between the loci of linked
  factors. *Journal of Genetics*, 8(4), 299-309.

### Results reproduced in the vignettes

- Melo & Marroig (2015),
  [`vignette("melo-marroig-2015")`](https://diogro.github.io/evomod2/articles/melo-marroig-2015.md)
- Jones, Bürger & Arnold (2014),
  [`vignette("jones-burger-arnold-2014")`](https://diogro.github.io/evomod2/articles/jones-burger-arnold-2014.md)
- do O & Whitlock (2023),
  [`vignette("fluctuating-environments")`](https://diogro.github.io/evomod2/articles/fluctuating-environments.md)

### Theory and statistics

- **Response to selection and drift of multivariate traits:** Lande, R.
  (1976). Natural selection and random genetic drift in phenotypic
  evolution. *Evolution*, 30(2), 314-334.
  [doi:10.1111/j.1558-5646.1976.tb00911.x](https://doi.org/10.1111/j.1558-5646.1976.tb00911.x);
  Lande, R. (1979). Quantitative genetic analysis of multivariate
  evolution, applied to brain: body size allometry. *Evolution*, 33(1),
  402-416. [doi:10.2307/2407630](https://doi.org/10.2307/2407630)
- **Pleiotropy and linkage disequilibrium (genic and LD parts of G):**
  Bulmer, M. G. (1971). The effect of selection on genetic variability.
  *The American Naturalist*, 105(943), 201-211.
  [doi:10.1086/282718](https://doi.org/10.1086/282718); Melo, D.,
  Marroig, G., & Wolf, J. B. (2019). Genomic perspective on multivariate
  variation, pleiotropy, and evolution. *Journal of Heredity*, 110(4),
  479-493.
  [doi:10.1093/jhered/esz011](https://doi.org/10.1093/jhered/esz011)
- **Evolvability and autonomy:** Hansen, T. F., & Houle, D. (2008).
  Measuring and comparing evolvability and constraint in multivariate
  characters. *Journal of Evolutionary Biology*, 21(5), 1201-1219.
  [doi:10.1111/j.1420-9101.2008.01573.x](https://doi.org/10.1111/j.1420-9101.2008.01573.x)
- **Modularity:** Melo, D., Porto, A., Cheverud, J. M., & Marroig, G.
  (2016). Modularity: genes, development, and evolution. *Annual Review
  of Ecology, Evolution, and Systematics*, 47, 463-486.
  [doi:10.1146/annurev-ecolsys-121415-032409](https://doi.org/10.1146/annurev-ecolsys-121415-032409)
