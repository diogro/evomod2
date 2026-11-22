# pleiotropic_mutation(): size and direction of allele effect vectors mutate
# separately.

pv <- function(rs = 0, ss = 0.3, rd = 0, sd = 0.2)
  pleiotropic_mutation(rate_size = rs, sd_size = ss, rate_direction = rd, sd_direction = sd)

unit <- function(m) sweep(m, 2, sqrt(colSums(m^2)), "/")

test_that("size mutations keep the direction and direction mutations keep the size", {
  set.seed(1)
  a <- matrix(rnorm(4 * 200), 4, 200)
  s <- evomod2:::mutate_cpp(a, pv(rs = 1))
  changed <- colSums(abs(s - a)) > 0
  expect_gt(mean(changed), 0.5)
  expect_equal(abs(colSums(unit(s) * unit(a))), rep(1, 200), tolerance = 1e-10)

  d <- evomod2:::mutate_cpp(a, pv(rd = 1))
  expect_gt(mean(colSums(abs(d - a)) > 0), 0.5)
  expect_equal(sqrt(colSums(d^2)), sqrt(colSums(a^2)), tolerance = 1e-10)
})

test_that("small direction mutations turn the vector by a small angle", {
  set.seed(2)
  # a low rate, so almost no allele is hit twice
  a <- matrix(rnorm(4 * 50000), 4, 50000)
  d <- evomod2:::mutate_cpp(a, pv(rd = 0.02, sd = 0.05))
  hit <- colSums(abs(d - a)) > 0
  angle <- acos(pmin(1, colSums(unit(d[, hit]) * unit(a[, hit]))))
  # for small sd the angle is about sd * chi(traits - 1); with 4 traits the
  # mean of chi(3) is sqrt(2) gamma(2) / gamma(3/2)
  expect_equal(mean(angle), 0.05 * sqrt(2) * gamma(2) / gamma(1.5), tolerance = 0.03)
  expect_equal(sqrt(mean(angle^2)), 0.05 * sqrt(3), tolerance = 0.03)
})

test_that("an allele with no effect gets a uniform direction from a size mutation", {
  set.seed(3)
  a <- matrix(0, 3, 100000)
  s <- evomod2:::mutate_cpp(a, pv(rs = 0.02, ss = 0.5))
  hit <- colSums(abs(s)) > 0
  expect_gt(sum(hit), 1000)
  r <- sqrt(colSums(s[, hit]^2))
  expect_equal(mean(r^2), 0.25, tolerance = 0.05)           # |r| = |Normal(0, sd)|
  u <- unit(s[, hit])
  expect_equal(unname(rowMeans(u)), rep(0, 3), tolerance = 0.05)
  expect_equal(unname(tcrossprod(u) / ncol(u)), diag(1 / 3, 3), tolerance = 0.05)
  # direction mutations leave it at zero
  expect_identical(evomod2:::mutate_cpp(a, pv(rd = 1)), a)
})

test_that("mutation counts follow the two rates", {
  set.seed(4)
  a <- matrix(rnorm(2 * 20000), 2, 20000)
  s <- evomod2:::mutate_cpp(a, pv(rs = 0.1, rd = 0))
  # Binomial(alleles, rate) events at alleles drawn with replacement:
  # P(an allele is hit) is about 1 - exp(-rate)
  expect_equal(mean(colSums(abs(s - a)) > 0), 1 - exp(-0.1), tolerance = 0.05)
  d <- evomod2:::mutate_cpp(a, pv(rs = 0, rd = 0.05))
  expect_equal(mean(colSums(abs(d - a)) > 0), 1 - exp(-0.05), tolerance = 0.05)
  expect_equal(evomod2:::expected_mutations_cpp(a[, 1:10], pv(rs = 0.1, rd = 0.05)), 1.5)
})

test_that("single mutations have the expected covariance", {
  # every allele is (1, 0): size mutations move along trait 1, small direction
  # mutations along trait 2
  m <- evomod_model(additive(5, 2), pv(rs = 1e-3, ss = 0.2, rd = 1e-3, sd = 0.02))
  init <- array(c(1, 0), c(2, 10, 30))
  pop <- evolve(m, drift(1), n = 30, initial = init, seed = 5)
  set.seed(6)
  mc <- mutational_covariance(pop, n = 40000)
  expect_equal(mc$expected_mutations, 2e-3 * 10)
  # half the events are size (variance 0.04 in trait 1), half direction
  # (variance about 0.02^2 in trait 2)
  expect_equal(mc$per_mutation[1, 1], 0.5 * 0.04, tolerance = 0.05)
  expect_equal(mc$per_mutation[2, 2], 0.5 * 0.02^2, tolerance = 0.05)
  expect_lt(abs(mc$per_mutation[1, 2]), 1e-4)
})

test_that("without direction mutations every allele keeps an initial direction", {
  m <- evomod_model(additive(6, 3), pv(rs = 0.01, ss = 0.2, rd = 0), env_sd = 1)
  set.seed(7)
  init <- array(rnorm(3 * 12 * 60), c(3, 12, 60))
  pop <- evolve(m, stabilizing(200, omega = 5), n = 60, initial = init, seed = 7)
  g <- genomes(pop)
  for (l in 1:6) {
    start <- unit(matrix(init[, c(2 * l - 1, 2 * l), ], 3))
    now <- unit(matrix(g[, c(2 * l - 1, 2 * l), ], 3))
    best <- apply(abs(crossprod(now, start)), 1, max)
    expect_equal(best, rep(1, ncol(now)), tolerance = 1e-8)
  }
  # and with direction mutations they drift away
  m2 <- evomod_model(additive(6, 3), pv(rs = 0.01, ss = 0.2, rd = 0.01, sd = 0.3), env_sd = 1)
  pop2 <- evolve(m2, stabilizing(200, omega = 5), n = 60, initial = init, seed = 7)
  g2 <- genomes(pop2)
  start <- unit(matrix(init[, 1:2, ], 3)); now <- unit(matrix(g2[, 1:2, ], 3))
  expect_lt(min(apply(abs(crossprod(now, start)), 1, max)), 0.999)
})

test_that("evolve runs with pleiotropic vector mutation and is reproducible", {
  m <- evomod_model(additive(10, 4), pv(rs = 1e-3, ss = 0.3, rd = 1e-4, sd = 0.3),
                    init_sd = 0.1, env_sd = 1)
  expect_output(print(m), "pleiotropic vector")
  a <- evolve(m, list(drift(20), stabilizing(20, omega = 5)), n = 50, seed = 8)
  b <- evolve(m, list(drift(20), stabilizing(20, omega = 5)), n = 50, seed = 8)
  expect_identical(genomes(a), genomes(b))
  G <- g_matrices(a)
  expect_equal(dim(G[[length(G)]]), c(4L, 4L))
  expect_true(all(diag(G[[length(G)]]) > 0))
})

test_that("inputs are checked", {
  expect_error(pleiotropic_mutation(-1, 0.1, 0, 0.1), "probabilities")
  expect_error(pleiotropic_mutation(0.1, -0.1, 0, 0.1), "non-negative")
  expect_error(evomod_model(binary_b(5, 2), pv()), "binary_b_mutation")
  expect_error(evomod_model(additive(5, 2), binary_b_mutation(0.1, 0.1, 0.1)),
               "pleiotropic_mutation")
})
