# Seeded runs used to check that models without the features added in 0.3.0
# give exactly the same numbers as version 0.2.0. `reference_runs()` is
# sourced by test-reference.R; the stored results in reference-0.2.0.rds were
# made with evomod2 0.2.0 installed:
#
#   Rscript -e 'library(evomod2); source("tests/testthat/reference-runs.R");
#               saveRDS(reference_runs(), "tests/testthat/reference-0.2.0.rds")'

reference_runs <- function() {
  summarise <- function(pop) list(alleles = genomes(pop), x = pop$x, z = pop$z,
                                  theta = pop$theta, records = pop$records)
  eps <- array(0, c(2, 2, 2)); eps[1, 1, 1] <- 0.05
  runs <- list(
    additive_wf = evolve(
      evomod_model(additive(10, 2), mutation(0.01, 0.1), env_sd = 1, init_sd = 0.1,
                   recombination = genetic_map(2, 0.5)),
      list(stabilizing(20, omega = 5), directional(10, delta_theta = c(0.05, 0), omega = 5)),
      n = 40, record_every = 5, seed = 1),
    multilinear_moran = evolve(
      evomod_model(multilinear(8, 2, epsilon = eps), mutation(0.01, 0.1), env_sd = 0.5,
                   init_sd = 0.1, life_cycle = moran()),
      stabilizing(20, omega = 5), n = 40, record_every = 5, seed = 2),
    pairwise_viability = evolve(
      evomod_model(multilinear(6, 2, epsilon = pairwise_epsilon(6, 2, sd = 0.1)),
                   mutation(0.01, 0.1), env_sd = 1, init_sd = 0.1,
                   life_cycle = viability_selection()),
      stabilizing(15, omega = 5), n = 40, record_every = 5, seed = 3),
    binary_b_hoc = evolve(
      evomod_model(binary_b(8, 3), binary_b_mutation(0.01, 0.1, 0.005, persistence = 0),
                   env_sd = 0.8, init_sd = 0.2),
      list(drift(5), stabilizing(15, omega = 5)), n = 40, record_every = 5, seed = 4),
    contribution_fluctuating = evolve(
      evomod_model(contribution_matrix(2), contribution_mutation(0.01, 0.01, 0.1),
                   env_sd = 0.5, init_sd = 0.05),
      fluctuating(20, every = 4, step = 0.2, omega = 5), n = 40, record_every = 5, seed = 5),
    pleiotropic_wf = evolve(
      evomod_model(additive(8, 3), pleiotropic_mutation(0.01, 0.1, 0.01, 0.2), env_sd = 1),
      stabilizing(20, omega = 5), n = 40, record_every = 5, seed = 6)
  )
  lapply(runs, summarise)
}
