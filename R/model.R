#' Mutation models
#'
#' * `mutation()`: for [additive()] and [multilinear()] architectures;
#'   `hoc_mutation()` is the house of cards version (`persistence = 0`). Each
#'   allele mutates with probability `rate` per generation; a mutation adds a
#'   draw from a multivariate normal with mean zero and covariance `cov` to the
#'   allele's effect vector.
#' * `contribution_mutation()`: for [contribution_matrix()]. Each allele of
#'   a weight gene mutates with probability `rate_weight`, each allele of a
#'   contribution gene with `rate_contribution`; a mutation adds
#'   `Normal(0, sd)` to the allele's value.
#' * `binary_b_mutation()`: for [binary_b()]. Each allele's effect `y`
#'   mutates with probability `rate`, adding `Normal(0, sd)`; each entry of `B`
#'   mutates with probability `rate_b`. With `b_mutation = "flip"` (the
#'   default, and the current C code) a mutated entry always changes; with
#'   `"random"` it gets a random value, 0 or 1, so it changes half of the time,
#'   as in the C code used for the simulations of Melo & Marroig (2015).
#'
#' @param rate mutation probability per allele per generation.
#' @param cov mutational covariance matrix (traits x traits), or a single
#'   number \eqn{s}{s}, meaning \eqn{s^2 I}{s^2 times the identity}.
#' @param persistence how much of the old effect a mutation keeps: the new
#'   effect is \eqn{\rho e + \delta}{persistence * old + draw}, with \eqn{\rho}{rho} =
#'   `persistence`, \eqn{e}{e} the old effect and \eqn{\delta}{delta} a fresh draw. 1 (the default) is a random walk,
#'   where mutational effects accumulate; 0 is the house of cards model
#'   (Kingman 1978; Turelli 1984), where a mutation replaces the effect with a
#'   fresh draw unrelated to it; values in between give a regression towards
#'   the reference genotype (Zeng & Cockerham 1993). For [binary_b()] it applies
#'   to `y`.
#' @param sd standard deviation of mutations in `y`.
#' @param rate_b mutation probability per entry of `B` per generation.
#' @param b_mutation `"random"` or `"flip"`, see above.
#' @return An `evomod_mutation` object.
#' @examples
#' mutation(rate = 0.005, cov = 0.05)
#' hoc_mutation(rate = 0.005, cov = 0.5)   # house of cards
#' binary_b_mutation(rate = 0.0005, sd = 0.2, rate_b = 0.0001)
#' mutation(rate = 0.005, cov = matrix(c(1, 0.5, 0.5, 1), 2) * 0.01)
#' @export
mutation <- function(rate, cov, persistence = 1) {
  if (!is.numeric(rate) || length(rate) != 1 || rate < 0 || rate > 1)
    stop("`rate` must be a probability", call. = FALSE)
  check_persistence(persistence)
  structure(list(type = "gaussian", rate = rate, cov = cov, persistence = persistence),
            class = "evomod_mutation")
}

#' @rdname mutation
#' @export
hoc_mutation <- function(rate, cov) mutation(rate, cov, persistence = 0)

check_persistence <- function(persistence) {
  if (!is.numeric(persistence) || length(persistence) != 1 || persistence < 0 || persistence > 1)
    stop("`persistence` must be a number between 0 and 1", call. = FALSE)
}

#' @rdname mutation
#' @param rate_weight,rate_contribution mutation probability per allele per
#'   generation of weight genes and of contribution genes.
#' @export
contribution_mutation <- function(rate_weight, rate_contribution, sd, persistence = 1) {
  check_persistence(persistence)
  for (r in list(rate_weight, rate_contribution))
    if (!is.numeric(r) || length(r) != 1 || r < 0 || r > 1)
      stop("mutation rates must be probabilities", call. = FALSE)
  if (!is.numeric(sd) || length(sd) != 1 || sd < 0)
    stop("`sd` must be a non-negative number", call. = FALSE)
  structure(list(type = "contribution", rate_weight = rate_weight,
                 rate_contribution = rate_contribution, sd = sd, persistence = persistence),
            class = "evomod_mutation")
}

#' @rdname mutation
#' @export
binary_b_mutation <- function(rate, sd, rate_b, b_mutation = c("flip", "random"),
                              persistence = 1) {
  b_mutation <- match.arg(b_mutation)
  check_persistence(persistence)
  for (r in list(rate, rate_b))
    if (!is.numeric(r) || length(r) != 1 || r < 0 || r > 1)
      stop("`rate` and `rate_b` must be probabilities", call. = FALSE)
  if (!is.numeric(sd) || length(sd) != 1 || sd < 0)
    stop("`sd` must be a non-negative number", call. = FALSE)
  structure(list(type = "binary_b", rate = rate, sd = sd, rate_b = rate_b,
                 b_mutation = b_mutation, random_state = b_mutation == "random",
                 persistence = persistence),
            class = "evomod_mutation")
}

#' Pleiotropic vector mutation
#'
#' A mutation model for [additive()] (and [multilinear()]) architectures in
#' which the size and the direction of an allele's effect vector mutate
#' separately, so the pattern of pleiotropy of an allele can change more
#' slowly than the size of its effect (Draghi & Wagner 2008). Write an
#' allele's effect as \eqn{e = r u}{e = r u}, with \eqn{u}{u} a unit vector.
#'
#' * A **size mutation** (probability `rate_size` per allele per generation)
#'   adds \eqn{\mathrm{Normal}(0, s_r^2)}{Normal(0, sd_size^2)} to \eqn{r}{r},
#'   keeping the direction (if \eqn{r}{r} changes sign, the vector reverses).
#' * A **direction mutation** (probability `rate_direction`) replaces
#'   \eqn{u}{u} by \eqn{(u + \delta) / \lVert u + \delta \rVert}{normalise(u + delta)},
#'   with \eqn{\delta \sim \mathrm{Normal}(0, s_u^2 I)}{delta ~ Normal(0, sd_direction^2 I)},
#'   keeping the size. For small `sd_direction` the root mean square angle
#'   turned is about `sd_direction * sqrt(traits - 1)` radians.
#'
#' An allele with no effect (\eqn{e = 0}{e = 0}, the reference allele when
#' `init_sd = 0`) has no direction: a size mutation gives it a direction drawn
#' uniformly on the sphere, and a direction mutation leaves it unchanged. Start
#' populations with `init_sd > 0` to give every allele a direction (uniform on
#' the sphere, since the initial effects are isotropic normal draws).
#'
#' Setting `rate_direction = 0` keeps every allele's direction for ever (up to
#' sign), so selection can only sort existing directions; large
#' `sd_direction` makes every direction mutation a fresh, uniform direction.
#'
#' @param rate_size,rate_direction mutation probabilities per allele per
#'   generation for the size and the direction of the effect.
#' @param sd_size standard deviation of size mutations.
#' @param sd_direction standard deviation of the perturbation of the unit
#'   direction, per trait.
#' @return An `evomod_mutation` object.
#' @references Draghi, J. & Wagner, G. P. (2008). Evolution of evolvability in a
#'   developmental model. *Evolution* 62, 301-315.
#' @examples
#' # direction changes ten times more slowly than size
#' m <- evomod_model(additive(loci = 50, traits = 4),
#'                   pleiotropic_mutation(rate_size = 1e-4, sd_size = sqrt(0.1),
#'                                        rate_direction = 1e-5, sd_direction = sqrt(0.1)),
#'                   init_sd = 0.1, env_sd = 1)
#' @export
pleiotropic_mutation <- function(rate_size, sd_size, rate_direction, sd_direction) {
  for (r in list(rate_size, rate_direction))
    if (!is.numeric(r) || length(r) != 1 || is.na(r) || r < 0 || r > 1)
      stop("`rate_size` and `rate_direction` must be probabilities", call. = FALSE)
  for (s in list(sd_size, sd_direction))
    if (!is.numeric(s) || length(s) != 1 || is.na(s) || s < 0)
      stop("`sd_size` and `sd_direction` must be non-negative numbers", call. = FALSE)
  structure(list(type = "pleiotropic_vector", rate_size = rate_size, sd_size = sd_size,
                 rate_direction = rate_direction, sd_direction = sd_direction),
            class = "evomod_mutation")
}

#' Life cycles
#'
#' * `wright_fisher()` (the default): discrete generations. Every generation,
#'   each individual mutates and the whole population is replaced by `n`
#'   offspring of parents drawn with probability proportional to fitness.
#'   Sire and dam are drawn independently, so an individual can mate with
#'   itself (probability about `1/n`); with `selfing = FALSE` the dam is
#'   always a different individual.
#' * `moran()`: overlapping generations. A generation is `n` birth-death
#'   events; at each event a random individual dies and is replaced by the
#'   offspring of two parents drawn with probability proportional to fitness
#'   (they can be the same individual, as in `wright_fisher()`). The offspring
#'   mutates with the model's per-generation rates, so the mutational input per
#'   generation is the same as with `wright_fisher()`. Drift per generation is
#'   about twice as strong as with `wright_fisher()` at the same `n`.
#'
#' * `viability_selection()`: the life cycle of Jones, Arnold & Burger
#'   (2003, 2004, 2014). Half the population is female; each female mates with
#'   `mates` males drawn at random (males can mate many times) and has
#'   `offspring_per_mate` offspring with each. Zygotes mutate, survive with
#'   probability equal to their fitness (absolute, `W(z) <= 1`), and `n`
#'   adults are drawn at random from the survivors (if fewer than `n` survive,
#'   survivors are resampled to keep `n`). `n` must be even. With the defaults
#'   (2 mates, 2 offspring each), the effective population size is about `n`,
#'   as with `wright_fisher()`.
#'
#' * `sib_mating()`: discrete generations of full-sib mating, the usual way
#'   of making inbred lines. Every generation, each individual mutates and
#'   `pairs` pairs of distinct parents are drawn with probability proportional
#'   to fitness; the `n` offspring are shared among the pairs (offspring `i`
#'   comes from pair `i` modulo `pairs`). With `pairs = 1` all members of a
#'   generation are full sibs, and the inbreeding coefficient follows
#'   \eqn{F_t = (1 + 2 F_{t-1} + F_{t-2}) / 4}{F_t = (1 + 2 F_(t-1) + F_(t-2)) / 4}.
#' * `selfing()`: discrete generations of self-fertilization. Every
#'   generation, each individual mutates and `parents` individuals are drawn
#'   with probability proportional to fitness; each produces its share of the
#'   `n` offspring by selfing. With `parents = 1` (single-seed descent),
#'   \eqn{F_t = 1 - (1 - F_0) / 2^t}{F_t = 1 - (1 - F_0) / 2^t}.
#'
#' Statistics are recorded, and directional or fluctuating optima move,
#' between generations. [found_lines()] uses `sib_mating()` or `selfing()` to
#' make many inbred lines from one population.
#'
#' @param selfing if `FALSE`, an individual never mates with itself.
#' @param mates number of males each female mates with.
#' @param offspring_per_mate number of offspring per female and male.
#' @param pairs number of breeding pairs per generation.
#' @param parents number of selfing parents per generation.
#'
#' @return An `evomod_life_cycle` object, for [evomod_model()].
#' @examples
#' moran()
#' sib_mating()
#' wright_fisher(selfing = FALSE)
#' @name life_cycles
NULL

#' @rdname life_cycles
#' @export
wright_fisher <- function(selfing = TRUE) {
  if (!is.logical(selfing) || length(selfing) != 1 || is.na(selfing))
    stop("`selfing` must be TRUE or FALSE", call. = FALSE)
  structure(list(type = "wright_fisher", selfing = selfing), class = "evomod_life_cycle")
}

#' @rdname life_cycles
#' @export
sib_mating <- function(pairs = 1) {
  check_count(pairs, "pairs")
  structure(list(type = "sib_mating", pairs = as.integer(pairs)), class = "evomod_life_cycle")
}

#' @rdname life_cycles
#' @export
selfing <- function(parents = 1) {
  check_count(parents, "parents")
  structure(list(type = "selfing", parents = as.integer(parents)), class = "evomod_life_cycle")
}

#' @rdname life_cycles
#' @export
moran <- function() structure(list(type = "moran"), class = "evomod_life_cycle")

#' @rdname life_cycles
#' @export
viability_selection <- function(mates = 2, offspring_per_mate = 2) {
  check_count(mates, "mates")
  check_count(offspring_per_mate, "offspring_per_mate")
  if (mates * offspring_per_mate < 2)
    stop("each female needs at least 2 offspring (mates x offspring_per_mate)", call. = FALSE)
  structure(list(type = "viability_selection", mates = as.integer(mates),
                 offspring_per_mate = as.integer(offspring_per_mate)),
            class = "evomod_life_cycle")
}

#' Loci that control the environmental variance
#'
#' Adds loci whose genotype sets the environmental variance of an
#' individual, as in models of genetic control of environmental variance
#' (Hill & Mulder 2010) and of the evolution of environmental canalization
#' (Wagner, Booth & Bagheri-Chaichian 1997). Pass the result to
#' [evomod_model()] as `environment`. The phenotype becomes
#' \deqn{z = x + \sigma_e\, s(m) \odot e, \quad e \sim N(0, I),}{z = x + env_sd * s(m) * e,  e ~ N(0, I),}
#' where \eqn{m}{m} is the value of the variance-control loci and \eqn{s}{s} is
#' applied trait by trait:
#'
#' * `scale = "exponential"`: \eqn{s = e^{m/2}}{s = exp(m / 2)}, so the
#'   environmental variance is \eqn{\sigma_e^2 e^m}{env_sd^2 exp(m)}. Convex in
#'   \eqn{m}{m}, so inbreeding raises the mean environmental variance even
#'   without dominance.
#' * `scale = "linear"`: \eqn{s = \sqrt{\max(0, 1 + m)}}{s = sqrt(max(0, 1 + m))},
#'   so the environmental variance is
#'   \eqn{\sigma_e^2 \max(0, 1 + m)}{env_sd^2 max(0, 1 + m)}. Linear in
#'   \eqn{m}{m} (while \eqn{m > -1}{m > -1}), so only dominance makes inbreeding change the mean
#'   environmental variance. Use it to isolate the effect of dominance.
#' * `scale = "quadratic"`: \eqn{s = \max(0, 1 + m)}{s = max(0, 1 + m)}, so the
#'   environmental variance is
#'   \eqn{\sigma_e^2 \max(0, 1 + m)^2}{env_sd^2 max(0, 1 + m)^2}. Convex in
#'   \eqn{m}{m}. Before version 0.3.1 this scale was called `"linear"`.
#'
#' Each locus has two alleles with values \eqn{a_1, a_2}{a1, a2}; it contributes
#' \eqn{2[(1 - h) \min(a_1, a_2) + h \max(a_1, a_2)]}{2 ((1 - h) min(a1, a2) + h max(a1, a2))}
#' to \eqn{m}{m}, with \eqn{h}{h} = `dominance` (componentwise when `per_trait`).
#' With `h = 0.5` this is \eqn{a_1 + a_2}{a1 + a2} (additive). With `h < 0.5`
#' alleles that raise the environmental variance are partially recessive, so
#' inbreeding, which exposes them as homozygotes, raises it.
#'
#' Each allele mutates with probability `rate` per generation; a mutation
#' replaces its value \eqn{a}{a} by \eqn{\rho a + \delta}{persistence * a + delta},
#' with \eqn{\delta \sim N(0, \mathrm{sd}^2)}{delta ~ Normal(0, sd^2)} (per trait when `per_trait`).
#'
#' In the genomes ([genomes()]) the variance-control loci come after the
#' architecture's loci: the last `2 * loci` columns. Each allele uses the first
#' row (or the first `traits` rows when `per_trait`); the other rows stay
#' zero. Under a genetic map the variance-control loci are placed after the
#' architecture's loci; [linkage()] can place them anywhere. The architecture,
#' its mutation model, [genotypic_values()], [g_decomposition()],
#' [additive_covariance()] and [mutational_covariance()] only use the
#' architecture's loci.
#'
#' @param loci number of variance-control loci.
#' @param scale `"exponential"`, `"linear"` or `"quadratic"`, see above.
#' @param per_trait if `TRUE`, one value of \eqn{m}{m} per trait; if `FALSE`
#'   (the default), one value that scales every trait.
#' @param dominance dominance coefficient \eqn{h}{h} of the allele with the
#'   larger value (0.5: additive).
#' @param rate mutation probability per allele per generation.
#' @param sd standard deviation of mutations.
#' @param persistence as in [mutation()]: 1 (random walk) to 0 (house of cards).
#' @param init_sd standard deviation of allele values in a new population.
#' @return An `evomod_environment` object, for [evomod_model()].
#' @references Hill, W. G., & Mulder, H. A. (2010). Genetic analysis of
#'   environmental variation. *Genetics Research*, 92(5-6), 381-395.
#'   \doi{10.1017/S0016672310000546}
#'
#'   Wagner, G. P., Booth, G., & Bagheri-Chaichian, H. (1997). A population
#'   genetic theory of canalization. *Evolution*, 51(2), 329-347.
#'   \doi{10.1111/j.1558-5646.1997.tb02420.x}
#' @examples
#' model <- evomod_model(additive(loci = 20, traits = 2), mutation(0.005, 0.1),
#'                       env_sd = 1,
#'                       environment = variance_control(loci = 5, rate = 0.005, sd = 0.2,
#'                                                      dominance = 0.25))
#' pop <- evolve(model, stabilizing(50, omega = 5), n = 100, seed = 1)
#' environmental_variances(pop)
#' @export
variance_control <- function(loci, scale = c("exponential", "linear", "quadratic"),
                             per_trait = FALSE,
                             dominance = 0.5, rate, sd, persistence = 1, init_sd = 0) {
  scale <- match.arg(scale)
  check_count(loci, "loci")
  if (!is.logical(per_trait) || length(per_trait) != 1 || is.na(per_trait))
    stop("`per_trait` must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(dominance) || length(dominance) != 1 || is.na(dominance) ||
      dominance < 0 || dominance > 1)
    stop("`dominance` must be a number between 0 and 1", call. = FALSE)
  if (!is.numeric(rate) || length(rate) != 1 || is.na(rate) || rate < 0 || rate > 1)
    stop("`rate` must be a probability", call. = FALSE)
  for (v in list(sd, init_sd))
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 0)
      stop("`sd` and `init_sd` must be non-negative numbers", call. = FALSE)
  check_persistence(persistence)
  structure(list(type = "variance_control", loci = as.integer(loci), scale = scale,
                 per_trait = per_trait, dominance = dominance, rate = rate, sd = sd,
                 persistence = persistence, init_sd = init_sd),
            class = "evomod_environment")
}

#' Simulation model
#'
#' Combines a genetic architecture, a mutation model, recombination and
#' environmental noise.
#'
#' @param architecture an architecture, see [architectures].
#' @param mutation a mutation model matching the architecture, see [mutation()].
#' @param recombination how loci are inherited, see [recombination]; free
#'   recombination by default.
#' @param life_cycle [wright_fisher()] (discrete generations, the default),
#'   [moran()] (overlapping generations) or [viability_selection()] (separate
#'   sexes and viability selection, Jones et al.).
#' @param env_sd standard deviation of environmental effects \eqn{e}{e} in
#'   \eqn{z = x + e}{z = x + e}.
#' @param init_sd standard deviation of allelic effects in a new population
#'   (`y` for [binary_b()]); 0 (the default) starts every individual at the
#'   reference genotype.
#' @param environment `NULL` (the default: the environmental variance is the
#'   same for every individual), or [variance_control()] loci, which make the
#'   environmental variance depend on the genotype.
#' @return An `evomod_model` object.
#' @examples
#' model <- evomod_model(additive(loci = 50, traits = 2),
#'                       mutation(rate = 0.005, cov = 0.05), env_sd = 1)
#' @export
evomod_model <- function(architecture, mutation, env_sd = 0, init_sd = 0,
                         recombination = free_recombination(), life_cycle = wright_fisher(),
                         environment = NULL) {
  if (!inherits(life_cycle, "evomod_life_cycle"))
    stop("`life_cycle` must be created with wright_fisher(), moran(), viability_selection(), ",
         "sib_mating() or selfing()", call. = FALSE)
  if (!inherits(architecture, "evomod_architecture"))
    stop("`architecture` must be created with additive(), multilinear(), ...", call. = FALSE)
  if (!inherits(mutation, "evomod_mutation"))
    stop("`mutation` must be created with mutation()", call. = FALSE)
  p <- architecture$traits
  mutation_family <- if (mutation$type == "pleiotropic_vector") "gaussian" else mutation$type
  if (mutation_family != architecture$mutation_type)
    stop("the ", architecture$type, " architecture needs ",
         switch(architecture$mutation_type, binary_b = "binary_b_mutation()",
                contribution = "contribution_mutation()",
                "mutation() or pleiotropic_mutation()"),
         call. = FALSE)
  if (mutation$type == "contribution") mutation$weight_loci <- architecture$genes
  if (mutation$type == "gaussian") {
    cov <- mutation$cov
    if (length(cov) == 1 && !is.matrix(cov)) cov <- diag(cov^2, p)
    cov <- as.matrix(cov)
    if (!identical(dim(cov), c(p, p)) || !isSymmetric(unname(cov)))
      stop("mutational `cov` must be a symmetric ", p, " x ", p, " matrix", call. = FALSE)
    if (any(eigen(cov, symmetric = TRUE, only.values = TRUE)$values <= 0))
      stop("mutational `cov` must be positive definite", call. = FALSE)
    mutation$cov <- cov
  }
  env_loci <- 0L
  if (!is.null(environment)) {
    if (!inherits(environment, "evomod_environment"))
      stop("`environment` must be NULL or created with variance_control()", call. = FALSE)
    environment$k <- if (environment$per_trait) p else 1L
    if (environment$k > architecture$state_rows)
      stop("per_trait = TRUE needs genomes with at least one row per trait; the ",
           architecture$type, " architecture has ", architecture$state_rows, call. = FALSE)
    env_loci <- environment$loci
  }
  recombination <- resolve_recombination(recombination, architecture$loci + env_loci)
  structure(list(architecture = architecture, mutation = mutation,
                 recombination = recombination, life_cycle = life_cycle,
                 env_sd = env_sd, init_sd = init_sd, traits = p,
                 loci = architecture$loci, environment = environment,
                 env_loci = as.integer(env_loci)),
            class = "evomod_model")
}

#' @export
print.evomod_model <- function(x, ...) {
  cat("<evomod model>\n")
  cat("  architecture:", x$architecture$type, "-", x$loci, "loci,", x$traits, "traits\n")
  mu <- x$mutation
  if (mu$type == "pleiotropic_vector") {
    cat("  mutation:     pleiotropic vector, size rate", mu$rate_size, "(sd", mu$sd_size,
        "), direction rate", mu$rate_direction, "(sd", mu$sd_direction, ") per allele\n")
  } else {
    pers <- if (is.null(mu$persistence)) 1 else mu$persistence
    cat("  mutation:     rate", mu$rate, "per allele,",
        if (pers == 1) "random walk" else if (pers == 0) "house of cards" else
          paste("persistence", pers), "\n")
  }
  r <- x$recombination
  cat("  recombination:", if (r$type == "free") "free" else
      if (r$map_type == "genetic_map") paste(r$chromosomes, "chromosome(s) of", r$length, "Morgans")
      else "linkage map", "\n")
  cat("  life cycle:  ", if (is.null(x$life_cycle)) "wright_fisher" else x$life_cycle$type, "\n")
  cat("  env_sd:      ", x$env_sd, "  init_sd:", x$init_sd, "\n")
  e <- x$environment
  if (!is.null(e))
    cat("  variance control:", e$loci, "loci,", e$scale, "scale,",
        if (e$per_trait) "one value per trait," else "one value for all traits,",
        "dominance", e$dominance, "\n")
  invisible(x)
}
