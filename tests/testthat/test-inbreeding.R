# Inbreeding coefficients for lines founded from unrelated individuals:
# generation 0 is the founders.
F_sibs <- function(t) {
  f <- c(0, 0)
  for (i in seq_len(t)[-1]) f <- c(f, (1 + 2 * f[i] + f[i - 1]) / 4)
  f[seq_len(t + 1)]
}
F_selfing <- function(t) 1 - 0.5^(0:t)

# A large base population whose alleles are all distinct (continuous effects,
# no mutation), so homozygosity measures identity by descent.
base_population <- function(seed, env = NULL) {
  model <- evomod_model(additive(20, 1), mutation(0, 0.1), env_sd = 1, init_sd = 1,
                        environment = env)
  evolve(model, drift(1), n = 2000, seed = seed)
}

test_that("life cycles validate their arguments", {
  expect_error(sib_mating(0), "pairs")
  expect_error(selfing(1.5), "parents")
  expect_error(wright_fisher(NA), "selfing")
  model <- evomod_model(additive(2, 1), mutation(0.01, 0.1), life_cycle = sib_mating())
  expect_error(evolve(model, drift(2), n = 1), "at least 2")
  expect_s3_class(evolve(model, drift(2), n = 2), "evomod_population")
})

test_that("full-sib lines follow the full-sib inbreeding recursion", {
  base <- base_population(1)
  lines <- found_lines(base, lines = 300, size = 2, regimes = drift(6), seed = 2)
  s <- line_summary(lines)
  expect_equal(s$generation, base$generation + 0:6)
  expect_equal(s$homozygosity_trait, F_sibs(6), tolerance = 0.03)
})

test_that("bigger full-sib families inbreed in the same way", {
  base <- base_population(3)
  lines <- found_lines(base, lines = 100, size = 10, regimes = drift(5), seed = 4)
  expect_equal(line_summary(lines)$homozygosity_trait, F_sibs(5), tolerance = 0.03)
})

test_that("selfed lines follow F_t = 1 - 2^-t", {
  base <- base_population(5)
  lines <- found_lines(base, lines = 300, size = 3, regimes = drift(5),
                       life_cycle = selfing(), seed = 6)
  expect_equal(line_summary(lines)$homozygosity_trait, F_selfing(5), tolerance = 0.03)
})

test_that("wright_fisher(selfing = FALSE) never selfs", {
  # with two individuals and no selfing, every offspring is a full sib
  base <- base_population(7)
  no_self <- found_lines(base, lines = 300, size = 2, regimes = drift(5),
                         life_cycle = wright_fisher(selfing = FALSE), seed = 8)
  expect_equal(line_summary(no_self)$homozygosity_trait, F_sibs(5), tolerance = 0.03)
  with_self <- found_lines(base, lines = 300, size = 2, regimes = drift(5),
                           life_cycle = wright_fisher(), seed = 8)
  expect_gt(tail(line_summary(with_self)$homozygosity_trait, 1), F_sibs(5)[6] + 0.05)
})

test_that("inbreeding raises the mean environmental variance (convex scale)", {
  # one additive locus, alleles iid N(0, v), exponential scale: an outbred
  # individual has E[exp(a1 + a2)] = exp(v), an inbred one E[exp(2 a)] = exp(2 v),
  # so with inbreeding coefficient F the mean Ve is (1 - F) e^v + F e^(2 v).
  v <- 0.25
  env <- variance_control(1, rate = 0, sd = 0, init_sd = sqrt(v))
  base <- base_population(9, env)
  lines <- found_lines(base, lines = 2000, size = 2, regimes = drift(4),
                       life_cycle = selfing(), seed = 10)
  s <- line_summary(lines)
  f <- F_selfing(4)
  expect_equal(s$Ve_within, (1 - f) * exp(v) + f * exp(2 * v), tolerance = 0.03)
  expect_equal(s$homozygosity_variance, f, tolerance = 0.03)
})

test_that("found_lines() keeps founders, generations and reproducibility", {
  base <- base_population(11, variance_control(2, rate = 0.01, sd = 0.1, init_sd = 0.3))
  expect_error(found_lines(base, 2, size = 5000, regimes = drift(2)), "larger")
  expect_error(found_lines(base$model, 2, size = 2, regimes = drift(2)), "evomod_population")
  lines <- found_lines(base, lines = 4, size = 6, regimes = drift(3), record_every = 1, seed = 12)
  expect_s3_class(lines, "evomod_lines")
  expect_output(print(lines), "4 lines of 6 individuals")
  first <- lines$lines[[1]]
  expect_equal(first$n, 6L)
  expect_equal(first$generation, base$generation + 3L)
  expect_equal(first$records$generation, base$generation + 0:3)
  expect_identical(first$model$life_cycle, sib_mating())
  expect_identical(lines, found_lines(base, lines = 4, size = 6, regimes = drift(3), seed = 12))
  skip_on_os("windows")
  expect_identical(lines$lines,
                   found_lines(base, lines = 4, size = 6, regimes = drift(3), seed = 12,
                               cores = 2)$lines)
  v <- line_variances(lines)
  expect_equal(nrow(v), 4 * 4)
  expect_true(all(c("line", "Ve", "m_mean", "homozygosity_variance") %in% names(v)))
})
