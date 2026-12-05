# Value of the variance-control loci computed in R, for genomes `g`
# (rows x alleles x individuals) whose last 2 * loci columns are the
# variance-control alleles.
naive_m <- function(g, loci, k, h) {
  cols <- dim(g)[2] - 2 * loci + seq_len(2 * loci)
  vapply(seq_len(dim(g)[3]), function(i) {
    e <- g[seq_len(k), cols, i, drop = FALSE]
    m <- numeric(k)
    for (l in seq_len(loci)) {
      a1 <- e[, 2 * l - 1, 1]; a2 <- e[, 2 * l, 1]
      m <- m + 2 * ((1 - h) * pmin(a1, a2) + h * pmax(a1, a2))
    }
    m
  }, numeric(k))
}

test_that("variance_control() validates its arguments", {
  expect_error(variance_control(0, rate = 0.1, sd = 0.1), "loci")
  expect_error(variance_control(3, rate = 2, sd = 0.1), "probability")
  expect_error(variance_control(3, rate = 0.1, sd = -1), "non-negative")
  expect_error(variance_control(3, rate = 0.1, sd = 0.1, dominance = 1.5), "between 0 and 1")
  expect_error(variance_control(3, scale = "log", rate = 0.1, sd = 0.1))
  expect_error(evomod_model(additive(5, 2), mutation(0.01, 0.1), environment = list()),
               "variance_control")
  # per_trait needs one genome row per trait; contribution_matrix() has one
  expect_error(evomod_model(contribution_matrix(2), contribution_mutation(0.01, 0.01, 0.1),
                            environment = variance_control(2, rate = 0.1, sd = 0.1,
                                                           per_trait = TRUE)),
               "one row per trait")
})

test_that("the scale of the environmental effect matches an R computation", {
  for (scale in c("exponential", "linear", "quadratic")) for (per_trait in c(FALSE, TRUE))
    for (h in c(0, 0.25, 0.5, 1)) {
      vc <- variance_control(3, scale = scale, per_trait = per_trait, dominance = h,
                             rate = 0.2, sd = 0.3, init_sd = 0.4)
      model <- evomod_model(additive(4, 2), mutation(0.05, 0.1), env_sd = 1, init_sd = 0.1,
                            environment = vc)
      pop <- evolve(model, drift(3), n = 25, seed = 7)
      k <- if (per_trait) 2 else 1
      m <- matrix(naive_m(genomes(pop), 3, k, h), k)
      cv <- canalizer_values(pop)
      label <- paste(scale, per_trait, h)
      expect_equal(cv$m, m, label = label)
      s <- switch(scale, exponential = exp(m / 2), linear = sqrt(pmax(1 + m, 0)),
                  quadratic = pmax(1 + m, 0))
      if (!per_trait) s <- rbind(s, s, deparse.level = 0)
      expect_equal(unname(cv$scale), s, label = label)
      # rows of the variance-control alleles past k stay zero
      g <- genomes(pop)
      if (k < dim(g)[1]) expect_true(all(g[-seq_len(k), 9:14, ] == 0))
    }
})

test_that("recorded Ve is the population mean of env_sd^2 s^2", {
  vc <- variance_control(4, per_trait = TRUE, rate = 0.1, sd = 0.2, init_sd = 0.3,
                         dominance = 0.3)
  model <- evomod_model(additive(5, 2), mutation(0.01, 0.1), env_sd = 1.5, init_sd = 0.1,
                        environment = vc)
  pop <- evolve(model, stabilizing(6, omega = 5), n = 50, record_every = 3, seed = 2)
  r <- pop$records
  last <- length(r$generation)
  cv <- canalizer_values(pop)
  expect_equal(r$mean_ve[, last], 1.5^2 * rowMeans(cv$scale^2), ignore_attr = TRUE)
  expect_equal(r$mean_m[, last], rowMeans(cv$m))
  expect_equal(r$var_m[, last], apply(cv$m, 1, stats::var))
  ve <- environmental_variances(pop)
  expect_named(ve, c("generation", "trait", "Ve", "P", "m_mean", "m_var"))
  expect_equal(nrow(ve), 2 * last)
})

test_that("a population of one genotype has phenotypic variance env_sd^2 s^2", {
  loci <- 2
  model <- evomod_model(additive(3, 1), mutation(0, 0.1), env_sd = 0.8,
                        environment = variance_control(loci, rate = 0, sd = 0.1))
  n <- 20000
  initial <- array(0, c(1, 2 * (3 + loci), n))
  initial[1, 7:10, ] <- 0.3          # m = 2 * loci * 0.3 = 1.2
  pop <- evolve(model, drift(1), n = n, seed = 3, initial = initial)
  expected <- 0.8^2 * exp(1.2)
  expect_equal(pop$records$mean_ve[1, ], rep(expected, 2))
  expect_equal(drop(pop$records$P[1, 1, ]), rep(expected, 2), tolerance = 0.05)
  expect_equal(drop(pop$records$G[1, 1, ]), c(0, 0))
})

test_that("trait statistics use only the architecture's loci", {
  vc <- variance_control(3, rate = 0.1, sd = 0.2, init_sd = 0.5)
  arch <- additive(6, 2)
  model <- evomod_model(arch, mutation(0.02, 0.1), env_sd = 1, init_sd = 0.2, environment = vc)
  pop <- evolve(model, stabilizing(5, omega = 5), n = 40, seed = 4)
  g <- genomes(pop)
  expect_equal(dim(g), c(2, 2 * 9, 40))
  expect_equal(genotypic_values(pop), pop$x)
  expect_equal(genotypic_values(arch, g[, 1:12, ]), pop$x)
  expect_equal(local_effects(pop), local_effects(arch, g[, 1:12, 1]))
  expect_equal(mutational_covariance(pop, n = 100)$expected_mutations, 0.02 * 12)
  expect_equal(dim(additive_covariance(pop)$additive), c(2, 2))
  expect_equal(dim(g_decomposition(pop)$genic), c(2, 2))
})

test_that("variance-control loci recombine and can be placed on a map", {
  vc <- variance_control(2, rate = 0.1, sd = 0.2, init_sd = 0.5)
  model <- evomod_model(additive(4, 1), mutation(0.02, 0.1), env_sd = 1, init_sd = 0.2,
                        environment = vc, recombination = genetic_map(2, 0.5))
  expect_equal(length(model$recombination$rates), 4 + 2 - 1)
  expect_error(evomod_model(additive(4, 1), mutation(0.02, 0.1), environment = vc,
                            recombination = linkage(rep(0.5, 3))))
  pop <- evolve(model, drift(3), n = 20, seed = 5)
  expect_equal(dim(genomes(pop)), c(1, 12, 20))
})

test_that("selection on the phenotype lowers the environmental variance", {
  vc <- variance_control(10, rate = 0.01, sd = 0.1, init_sd = 0.3)
  model <- evomod_model(additive(10, 1), mutation(0.01, 0.05), env_sd = 1, environment = vc)
  sel <- evolve(model, stabilizing(40, omega = 1), n = 500, seed = 6)
  neutral <- evolve(model, drift(40), n = 500, seed = 6)
  m_sel <- environmental_variances(sel)$m_mean
  m_neu <- environmental_variances(neutral)$m_mean
  expect_equal(m_sel[1], m_neu[1])
  expect_lt(tail(m_sel, 1), m_sel[1] - 0.5)
  expect_lt(abs(tail(m_neu, 1) - m_neu[1]), 0.5)
})

test_that("environmental variance mutates as specified", {
  # with persistence 0 a mutated allele is redrawn from Normal(0, sd^2); with
  # rate 1 about 1 - 1/e of the alleles mutate every generation (mutations
  # fall on random alleles), so after 10 generations nearly all are redrawn
  vc <- variance_control(50, rate = 1, sd = 0.2, persistence = 0)
  model <- evomod_model(additive(2, 1), mutation(0, 0.1), env_sd = 1, environment = vc)
  pop <- evolve(model, drift(10), n = 200, seed = 8)
  a <- genomes(pop)[1, 5:104, ]
  expect_equal(stats::sd(a), 0.2, tolerance = 0.05)
})
