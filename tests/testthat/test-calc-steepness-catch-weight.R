# Regression tests for the proposed waa.catch argument in calc_steepness().
# Expected to fail until calc_steepness() accepts waa.catch and forwards it to ref.F().

test_that("calc_steepness supports separate catch weights", {
  vpa_env <- new.env(parent = emptyenv())
  sr_env <- new.env(parent = emptyenv())
  load(system.file("extdata", "res_vpa_pma.rda", package = "frasyr"), envir = vpa_env)
  load(system.file("extdata", "SRdata_pma.rda", package = "frasyr"), envir = sr_env)
  vpa <- vpa_env$res_vpa_pma
  fit <- frasyr::fit.SR(SRdata = sr_env$SRdata_pma,
                        SR = "BH", method = "L1", AR = 0)
  year <- as.character(max(vpa$input$rec.year))
  waa <- vpa$input$dat$waa[, year]
  args <- list(SR = "BH", rec_pars = fit$pars,
               M = vpa$input$dat$M[, year], waa = waa,
               maa = vpa$input$dat$maa[, year],
               faa = rep(1, length(waa)), Pope = FALSE)

  baseline <- do.call(frasyr::calc_steepness, args)
  explicit <- do.call(frasyr::calc_steepness,
                      c(args, list(waa.catch = waa)))
  expect_equal(explicit, baseline, tolerance = 1e-7)

  scaled <- do.call(frasyr::calc_steepness,
                    c(args, list(waa.catch = 2 * waa)))
  expect_equal(scaled$SPR0, baseline$SPR0, tolerance = 1e-7)
  expect_equal(scaled$SB0, baseline$SB0, tolerance = 1e-7)
  expect_equal(scaled$R0, baseline$R0, tolerance = 1e-7)
  expect_equal(scaled$Fmsy2F, baseline$Fmsy2F, tolerance = 1e-4)
  expect_equal(scaled$MSY, 2 * baseline$MSY, tolerance = 1e-4)
})

test_that("calc_steepness rejects malformed catch weights", {
  vpa_env <- new.env(parent = emptyenv())
  sr_env <- new.env(parent = emptyenv())
  load(system.file("extdata", "res_vpa_pma.rda", package = "frasyr"), envir = vpa_env)
  load(system.file("extdata", "SRdata_pma.rda", package = "frasyr"), envir = sr_env)
  vpa <- vpa_env$res_vpa_pma
  fit <- frasyr::fit.SR(SRdata = sr_env$SRdata_pma,
                        SR = "BH", method = "L1", AR = 0)
  year <- as.character(max(vpa$input$rec.year))
  waa <- vpa$input$dat$waa[, year]
  args <- list(SR = "BH", rec_pars = fit$pars,
               M = vpa$input$dat$M[, year], waa = waa,
               maa = vpa$input$dat$maa[, year],
               faa = rep(1, length(waa)), Pope = FALSE)
  expect_error(do.call(frasyr::calc_steepness,
                       c(args, list(waa.catch = c(1, 2)))),
               "waa.catch")
  expect_error(do.call(frasyr::calc_steepness,
                       c(args, list(waa.catch = rep(NA_real_, length(waa))))),
               "waa.catch")
})
