# Tests for HCR_TAC_preABC: carry the gap between the actual TAC and the catch
# in the year before start_ABC_year into start_ABC_year.

context("TAC carry-in from the year before ABC year (HCR_TAC_preABC)")

options(warn = -1)
data(res_vpa_org)
data(res_sr_HSL2)

# 将来予測 2018-2027、本来の管理開始年 2020
.preABC_input <- function(overrides = list()) {
  input <- list(
    res_vpa = res_vpa_org,
    nsim = 5, nyear = 10,
    future_initial_year_name = 2017,
    start_F_year_name = 2018,
    start_biopar_year_name = 2018,
    start_random_rec_year_name = 2018,
    waa_year = 2015:2017, waa = NULL,
    waa_catch_year = 2015:2017, waa_catch = NULL,
    maa_year = 2015:2017, maa = NULL,
    M_year = 2015:2017, M = NULL,
    faa_year = 2015:2017,
    currentF = NULL, futureF = NULL,
    start_ABC_year_name = 2020,
    HCR_beta = 0.8, HCR_Blimit = -1, HCR_Bban = -1,
    HCR_year_lag = 0, HCR_function_name = "HCR_default",
    HCR_reserve_denom = "original_ABC",
    HCR_carry_compound = TRUE,
    res_SR = res_sr_HSL2,
    seed_number = 1,
    resid_type = "lognormal",
    resample_year_range = 0,
    bias_correction = TRUE,
    recruit_intercept = 0,
    Pope = res_vpa_org$input$Pope,
    silent = TRUE
  )
  input[names(overrides)] <- overrides
  input
}
.run_preABC <- function(overrides = list(), ...) {
  d <- safe_call(make_future_data, .preABC_input(overrides))
  future_vpa(d$data, optim_method = "none", multi_init = 1, ...)
}

TAC_2019   <- 40000
catch_2019 <- 30000
# 2020(0: 持ち込み分を使い切る), 2021(0.1), 2022(0), ... の隔年繰越（2020-2027の8年分）
rate_alt <- rep(c(0, 0.1), length.out = 8)

test_that("carry-in with fixed catch equals TAC - catch and matches the start-year-shift workaround", {
  res_new <- .run_preABC(list(
    HCR_TAC_preABC = list(TAC = TAC_2019),
    fix_wcatch = list(year = 2019, wcatch = catch_2019),
    HCR_TAC_reserve_rate = rate_alt))

  expect_equal(unname(res_new$HCR_realized["2019", , "wcatch"]), rep(catch_2019, 5), tolerance = 1e-4)
  expect_equal(unname(res_new$HCR_realized["2020", , "reserved_catch"]),
               rep(TAC_2019 - catch_2019, 5), tolerance = 1e-4)
  # 持ち込み分は original_ABC_plus に足される
  expect_equal(res_new$HCR_realized["2020", , "original_ABC_plus"],
               res_new$HCR_realized["2020", , "original_ABC"] + res_new$HCR_realized["2020", , "reserved_catch"])

  # 前倒しのやり方（開始年を2019にし、2019年に実際のTACを与えて取り残し率で漁獲量を合わせる）と
  # 2020年以降の結果が一致する（このデータでは currentF と futureF が同じなので2019年の選択率も同じ）
  res_old <- .run_preABC(list(
    start_ABC_year_name = 2019,
    fix_wcatch = list(year = 2019, wcatch = TAC_2019),
    HCR_TAC_reserve_rate = c(1 - catch_2019 / TAC_2019, rate_alt)))
  yy <- as.character(2020:2027)
  flds <- c("wcatch", "reserved_catch", "original_ABC", "original_ABC_plus")
  expect_equal(res_new$HCR_realized[yy, , flds], res_old$HCR_realized[yy, , flds], tolerance = 1e-4)
  expect_equal(res_new$naa[, yy, ], res_old$naa[, yy, ], tolerance = 1e-4)
})

test_that("carry-in without fixed catch is computed per sim from the projected catch", {
  res <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019), HCR_TAC_reserve_rate = rate_alt))
  catch19 <- res$HCR_realized["2019", , "wcatch"]
  expect_equal(res$HCR_realized["2020", , "reserved_catch"], TAC_2019 - catch19)

  # nsim の長さのベクトルでも与えられる
  tac_vec <- TAC_2019 * (1:5)
  resv <- .run_preABC(list(HCR_TAC_preABC = list(TAC = tac_vec), HCR_TAC_reserve_rate = rate_alt))
  expect_equal(unname(resv$HCR_realized["2020", , "reserved_catch"]),
               unname(tac_vec - resv$HCR_realized["2019", , "wcatch"]))
})

test_that("catch over TAC is borrowed (deducted from ABC in the ABC year)", {
  # 2019年の漁獲量を 50000 (> TAC 40000) で固定 -> 繰り入れ（資源が足りず獲りきれないsimもあるので実際の漁獲量で比べる）
  fix_over <- list(year = 2019, wcatch = 50000)
  res <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019), fix_wcatch = fix_over, HCR_TAC_reserve_rate = rate_alt))
  x <- TAC_2019 - res$HCR_realized["2019", , "wcatch"]
  expect_true(all(x < 0))
  expect_equal(res$HCR_realized["2020", , "reserved_catch"], x)
  expect_equal(res$HCR_realized["2020", , "original_ABC_plus"], res$HCR_realized["2020", , "original_ABC"] + x)
  # 差し引いても正のsim: 2020年の取り残し率は0なので「ABC + x」を漁獲し、2021年への繰越はない
  ok <- res$HCR_realized["2020", , "original_ABC_plus"] > 0
  expect_true(any(ok))
  expect_equal(res$HCR_realized["2020", ok, "wcatch"], res$HCR_realized["2020", ok, "original_ABC_plus"], tolerance = 1e-3)
  expect_true(all(abs(res$HCR_realized["2021", , "reserved_catch"]) < 1e-6))

  # 繰り入れにも上限がかかる: -10000 -> -40000*0.1 = -4000
  res_cap <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = 0.1),
                              fix_wcatch = fix_over, HCR_TAC_reserve_rate = rate_alt))
  expect_equal(unname(res_cap$HCR_realized["2020", , "reserved_catch"]), rep(-TAC_2019 * 0.1, 5), tolerance = 1e-6)

  # 差し引いた結果が負になるほどの超過: その年の漁獲は0(0.01)で、残りは翌年に繰り越さない
  res_big <- .run_preABC(list(HCR_TAC_preABC = list(TAC = 1), fix_wcatch = list(year = 2019, wcatch = catch_2019),
                              HCR_TAC_reserve_rate = rate_alt))
  insolvent <- res_big$HCR_realized["2020", , "original_ABC_plus"] < 0
  expect_true(any(insolvent))
  expect_true(all(res_big$HCR_mat["2020", insolvent, "expect_wcatch"] == 0.01))
  expect_true(all(res_big$HCR_realized["2021", insolvent, "reserved_catch"] == 0))
})

test_that("carry-in is capped at TAC * max_rate when given as a list", {
  fix19 <- list(year = 2019, wcatch = catch_2019)
  # 上限が効く: 持ち込み 10000 > 40000*0.1=4000 -> 4000
  res_cap <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = 0.1),
                              fix_wcatch = fix19, HCR_TAC_reserve_rate = rate_alt))
  expect_equal(unname(res_cap$HCR_realized["2020", , "reserved_catch"]), rep(TAC_2019 * 0.1, 5), tolerance = 1e-6)
  expect_equal(res_cap$HCR_realized["2020", , "original_ABC_plus"],
               res_cap$HCR_realized["2020", , "original_ABC"] + TAC_2019 * 0.1)

  # 上限が効かない: 10000 < 40000*0.5=20000 -> 10000
  res_nocap <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = 0.5),
                                fix_wcatch = fix19, HCR_TAC_reserve_rate = rate_alt))
  expect_equal(unname(res_nocap$HCR_realized["2020", , "reserved_catch"]),
               rep(TAC_2019 - catch_2019, 5), tolerance = 1e-4)

  # max_rate を省略したリストは max_rate=NA と同じ（上限なし）
  res_num  <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = NA), fix_wcatch = fix19, HCR_TAC_reserve_rate = rate_alt))
  res_list <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019), fix_wcatch = fix19, HCR_TAC_reserve_rate = rate_alt))
  expect_equal(res_list$HCR_realized, res_num$HCR_realized)

  # 漁獲量を固定しない場合も sim ごとに上限がかかる（max_rate をsimごとに変える）
  mr <- c(0, 0.05, 0.1, 0.5, 1)
  res_v <- .run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = mr),
                            HCR_TAC_reserve_rate = rate_alt))
  expect_equal(unname(res_v$HCR_realized["2020", , "reserved_catch"]),
               unname(pmax(pmin(TAC_2019 - res_v$HCR_realized["2019", , "wcatch"], TAC_2019 * mr), -TAC_2019 * mr)))
})

test_that("default (NA) does not change results", {
  res_na  <- .run_preABC(list(HCR_TAC_reserve_rate = rate_alt))
  res_def <- .run_preABC(list(HCR_TAC_reserve_rate = rate_alt, HCR_TAC_preABC = NA))
  expect_equal(res_na$HCR_realized, res_def$HCR_realized)
  expect_true(all(res_na$HCR_realized["2020", , "reserved_catch"] == 0))
})

test_that("no carry-in when HCR is not used (start_ABC_year outside the projection, e.g. currentF scenario)", {
  d <- safe_call(make_future_data, .preABC_input(list(HCR_TAC_preABC = list(TAC = TAC_2019),
                                                      HCR_TAC_reserve_rate = rate_alt)))
  d_cur <- redo_future(d, input_data_list = list(start_ABC_year_name = 3000), only_data = TRUE)
  res <- future_vpa(d_cur$data, optim_method = "none", multi_init = 1)
  expect_true(all(res$HCR_realized[, , "reserved_catch"] == 0))
})

test_that("invalid HCR_TAC_preABC settings stop with a message", {
  # 管理開始年の取り残し率がNAだと持ち込み分が精算されないのでエラー
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019))), "HCR_TAC_reserve_rate")
  expect_error(.run_preABC(list(HCR_TAC_preABC = TAC_2019, HCR_TAC_reserve_rate = rate_alt)), "HCR_TAC_preABC") # リストでない
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(TAC = -1), HCR_TAC_reserve_rate = rate_alt)), "HCR_TAC_preABC")
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(TAC = c(1, 2)), HCR_TAC_reserve_rate = rate_alt)), "HCR_TAC_preABC")
  # リストの名前の誤り・TACなし・max_rateの値の誤り
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, maxrate = 0.1), HCR_TAC_reserve_rate = rate_alt)), "HCR_TAC_preABC")
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(max_rate = 0.1), HCR_TAC_reserve_rate = rate_alt)), "HCR_TAC_preABC")
  expect_error(.run_preABC(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = -0.1), HCR_TAC_reserve_rate = rate_alt)), "max_rate")
})

test_that("carry-in works under simple MSE", {
  # リスト（上限つき）で与えても、MSE内の予測では持ち込みなし(NA)に置き換わる
  input <- .preABC_input(list(HCR_TAC_preABC = list(TAC = TAC_2019, max_rate = 0.1),
                              fix_wcatch = list(year = 2019, wcatch = catch_2019),
                              HCR_TAC_reserve_rate = rate_alt))
  d <- safe_call(make_future_data, input)
  res <- future_vpa(d$data, optim_method = "none", multi_init = 1, SPRtarget = 0.3,
                    do_MSE = TRUE, MSE_input_data = d, MSE_nsim = 2)
  expect_equal(unname(res$HCR_realized["2020", , "reserved_catch"]),
               rep(TAC_2019 * 0.1, 5), tolerance = 1e-6)
  # MSEで決まったABCに持ち込み分が足されて漁獲される（2020年は取り残し率0）
  expect_equal(res$HCR_realized["2020", , "wcatch"],
               res$HCR_realized["2020", , "original_ABC_plus"], tolerance = 1e-3)
})
