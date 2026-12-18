test_that("calc_steepness defaults to the historical catch weight", {
  pars <- data.frame(a = 5, b = 0.01)
  M <- rep(0.3, 5)
  waa <- c(1, 2, 3, 4, 5)
  maa <- c(0, 0.2, 0.6, 1, 1)
  faa <- c(0.1, 0.3, 0.6, 0.8, 1)
  old <- calc_steepness("BH", pars, M, waa, maa, faa = faa, Pope = FALSE)
  explicit <- calc_steepness("BH", pars, M, waa, maa, faa = faa,
                             Pope = FALSE, waa.catch = waa)
  expect_equal(old, explicit)
})

test_that("catch weight changes yield without changing unfished equilibrium", {
  pars <- data.frame(a = 5, b = 0.01)
  M <- rep(0.3, 5)
  waa <- c(1, 2, 3, 4, 5)
  maa <- c(0, 0.2, 0.6, 1, 1)
  faa <- c(0.1, 0.3, 0.6, 0.8, 1)
  base <- calc_steepness("BH", pars, M, waa, maa, faa = faa, Pope = FALSE)
  doubled <- calc_steepness("BH", pars, M, waa, maa, faa = faa,
                             Pope = FALSE, waa.catch = 2 * waa)
  expect_equal(doubled$SB0, base$SB0)
  expect_equal(doubled$R0, base$R0)
  expect_equal(doubled$Fmsy2F, base$Fmsy2F, tolerance = 1e-6)
  expect_equal(doubled$MSY, 2 * base$MSY, tolerance = 1e-6)
})

test_that("invalid catch weight is rejected", {
  pars <- data.frame(a = 5, b = 0.01)
  expect_error(calc_steepness("BH", pars, rep(0.3, 5), 1:5,
                              c(0, 0.2, 0.6, 1, 1), waa.catch = c(1, 2)),
               "waa.catch")
})
