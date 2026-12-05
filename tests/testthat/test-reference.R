# Models that use none of the features added in 0.3.0 must give the numbers
# of 0.2.0: same random draws, same arithmetic. See reference-runs.R.
#
# The stored runs were made on macOS arm64, and the comparison is exact there.
# Other platforms round the last one or two bits differently (BLAS, fused
# multiply-add, the maths library), so they are compared with a tolerance. A
# change in the random draws or in the model moves the values by far more.
exact_platform <- Sys.info()[["sysname"]] == "Darwin" && R.version$arch == "aarch64"
expect_reference <- function(new, old, label) {
  if (exact_platform) expect_identical(new, old, label = label)
  else expect_equal(new, old, tolerance = 1e-10, label = label)
}

test_that("models without the 0.3.0 features reproduce 0.2.0", {
  source(test_path("reference-runs.R"), local = TRUE)
  old <- readRDS(test_path("reference-0.2.0.rds"))
  new <- reference_runs()
  expect_identical(names(new), names(old))
  for (run in names(old)) {
    for (f in c("alleles", "x", "z", "theta"))
      expect_reference(new[[run]][[f]], old[[run]][[f]], paste(run, f))
    for (f in names(old[[run]]$records))
      expect_reference(new[[run]]$records[[f]], old[[run]]$records[[f]],
                       paste(run, "records", f))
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
