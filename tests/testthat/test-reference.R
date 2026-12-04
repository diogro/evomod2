# Models that use none of the features added in 0.3.0 must give exactly the
# numbers of 0.2.0: same random draws, same arithmetic. See reference-runs.R.

test_that("models without the 0.3.0 features reproduce 0.2.0 exactly", {
  source(test_path("reference-runs.R"), local = TRUE)
  old <- readRDS(test_path("reference-0.2.0.rds"))
  new <- reference_runs()
  expect_identical(names(new), names(old))
  for (run in names(old)) {
    for (f in c("alleles", "x", "z", "theta"))
      expect_identical(new[[run]][[f]], old[[run]][[f]], label = paste(run, f))
    for (f in names(old[[run]]$records))
      expect_identical(new[[run]]$records[[f]], old[[run]]$records[[f]],
                       label = paste(run, "records", f))
  }
})

test_that("models without variance control record a constant Ve and no m", {
  pop <- evolve(evomod_model(additive(5, 2), mutation(0.01, 0.1), env_sd = 0.7, init_sd = 0.1),
                drift(5), n = 30, seed = 1)
  ve <- environmental_variances(pop)
  expect_equal(ve$Ve, rep(0.49, nrow(ve)))
  expect_null(ve$m_mean)
  expect_true(all(is.na(homozygosity(pop)$variance_loci)))
  expect_error(canalizer_values(pop), "variance_control")
})
