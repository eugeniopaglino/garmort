library(testthat)

test_that("solve_ax_exponential and check_monotonicity behave as expected", {
  # Constant hazard & uniform exposure -> n / 2
  expect_equal(solve_ax_exponential(n = 5, beta = 0, r = 0), 2.5, tolerance = 1e-6)
  # Positive mortality slope -> ax > n / 2
  expect_gt(solve_ax_exponential(n = 5, beta = 0.08, r = 0), 2.5)
  
  # Monotonicity check
  ages <- 0:90
  mx_ok <- 0.0002 * exp(0.08 * ages)
  expect_true(check_monotonicity(ages, mx_ok, min_age = 50)$ok)
  
  mx_bad <- mx_ok
  mx_bad[ages >= 80] <- mx_bad[ages >= 80] * 0.5
  chk <- check_monotonicity(ages, mx_bad, min_age = 50)
  expect_false(chk$ok)
  expect_gt(chk$n_violations, 0L)
})

test_that("abridged-to-single-year reconstruction closely matches true single-year life table", {
  # Construct a realistic Gompertz-Makeham-infant true single-year schedule
  ages_1y <- 0:110
  x_mid_1y <- c(0.2, seq(1.5, 110.5, by = 1))
  mx_true <- 0.00015 + 0.00004 * exp(0.09 * x_mid_1y)
  mx_true[1] <- 0.0045  # infant mortality
  mx_true <- pmin(mx_true, 0.75)
  
  # Build a reference standard (slightly shifted from truth, like HMD vs target country)
  std_raw <- data.table(x = x_mid_1y, mx = mx_true * 1.15)
  std_obj <- build_standard(std_raw, pred_ages = x_mid_1y, kannisto = TRUE)
  expect_true(std_obj$diagnostics$monotone_ok)
  
  # Aggregate true single-year rates into standard abridged counts (0, 1-4, 5-9, ..., 85+)
  abridged_starts <- c(0, 1, seq(5, 85, by = 5))
  grp_1y <- cut(ages_1y, breaks = c(abridged_starts, Inf), right = FALSE, labels = abridged_starts)
  sim_pop <- data.table(age = ages_1y, age_grp = as.numeric(as.character(grp_1y)),
                        Ex = 100000 * exp(-0.015 * ages_1y), mx = mx_true)
  sim_pop[, Dx := round(Ex * mx)]
  
  abridged_counts <- sim_pop[, .(Dx = sum(Dx), Ex = sum(Ex)), by = .(age = age_grp)]
  
  # Fit relational GAM from abridged counts
  fits <- fit_mortality_models(
    data = abridged_counts,
    standard = std_obj$standard,
    age_col = "age", dx_col = "Dx", ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = x_mid_1y
  )
  
  expect_true(fits$diagnostics$monotone_ok)
  
  preds <- predict_mortality_rates(fits, standard = std_obj$standard, pred_ages = x_mid_1y)
  lt_mod  <- lt_single(data.table(x = ages_1y, mx_s = preds$estimates$mx_s), radix = 1)
  lt_true <- lt_single(data.table(x = ages_1y, mx_s = mx_true), radix = 1)
  
  # "Close match" assertions
  expect_lt(abs(lt_mod[x == 0]$ex  - lt_true[x == 0]$ex),  0.25)
  expect_lt(abs(lt_mod[x == 20]$ex - lt_true[x == 20]$ex), 0.25)
  expect_lt(abs(lt_mod[x == 60]$ex - lt_true[x == 60]$ex), 0.25)
  expect_lt(max(abs(lt_mod[x <= 85]$lx - lt_true[x <= 85]$lx)), 0.01)
  
  log_err <- abs(log(preds$estimates$mx_s[2:86]) - log(mx_true[2:86]))
  expect_lt(median(log_err), 0.05)
})

test_that("sparse/problematic data with 50+ deceleration falls back cleanly", {
  x_mid_1y <- c(0.2, seq(1.5, 110.5, by = 1))
  std_raw <- data.table(x = x_mid_1y, mx = pmin(0.00015 + 0.00004 * exp(0.09 * x_mid_1y), 0.75))
  std_obj <- build_standard(std_raw, pred_ages = x_mid_1y, kannisto = TRUE)
  
  # Sparse data with implausible old-age drop
  abridged_starts <- c(0, 1, seq(5, 85, by = 5))
  prob_dt <- data.table(
    age = abridged_starts,
    Ex  = rep(200, length(abridged_starts))
  )
  prob_dt[, mx := 0.0002 * exp(0.08 * age)]
  prob_dt[age >= 75, mx := mx * 0.3]  # artificial decline
  prob_dt[, Dx := pmin(floor(Ex * mx), Ex - 1)]
  
  fits <- fit_mortality_models(
    data = prob_dt,
    standard = std_obj$standard,
    age_col = "age", dx_col = "Dx", ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = x_mid_1y
  )
  
  expect_true(fits$diagnostics$monotone_ok)
})

test_that("decouple_infant shrinks D0 = 0 cleanly without separation", {
  ages_ab <- c(0, 1, seq(5, 85, by = 5))
  iv <- compute_age_intervals(ages_ab)
  
  # Build smooth Gompertz-like standard with infant drop
  std_grid <- sort(unique(c(0.2, 3, seq(1.5, 105.5, by = 1))))
  mx_base <- ifelse(std_grid < 1, 0.005, 0.0002 + 0.00005 * exp(0.085 * std_grid))
  std_dt <- data.table(x = std_grid, mx_std = mx_base, log_mx_std = log(mx_base))
  
  # Synthetic sparse infant count (D0 = 0) with realistic 1+ counts
  obs <- data.table(
    grp = "sparse_inf",
    age = ages_ab,
    Ex  = c(400, rep(15000, length(ages_ab) - 1L))
  )
  obs <- merge(obs, iv[, .(age, x = x_mid)], by = "age")
  obs <- merge(obs, std_dt[, .(x, mx_std)], by = "x")
  obs[, Dx := round(Ex * mx_std * 1.1)]
  obs[age == 0, Dx := 0]
  
  fits <- fit_mortality_models(
    data = obs[, .(grp, age, Dx, Ex)],
    standard = std_dt,
    by = "grp",
    age_col = "age",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = c(0.2, seq(1.5, 105.5, by = 1)),
    force_models = data.table(grp = "sparse_inf", forced_model = "garm_flexible"),
    decouple_infant = TRUE,
    progress = FALSE
  )
  
  preds <- predict_mortality_rates(fits, standard = std_dt, n_sim = 50L, seed = 1L, progress = FALSE)
  inf_rate <- preds$estimates[x == 0.2]$mx_s
  
  expect_true(is.finite(inf_rate))
  expect_gt(inf_rate, 0.001)
  expect_lt(inf_rate, 0.02)
  expect_true(all(is.finite(preds$estimates$mx_s)))
})

test_that("garm_two_regime is continuous at age 50 and supports posterior simulations", {
  ages_ab <- c(0, 1, seq(5, 85, by = 5))
  iv <- compute_age_intervals(ages_ab)
  std_grid <- sort(unique(c(0.2, 3, seq(1.5, 105.5, by = 1))))
  mx_base <- ifelse(std_grid < 1, 0.005, 0.0002 + 0.00005 * exp(0.085 * std_grid))
  std_dt <- data.table(x = std_grid, mx_std = mx_base, log_mx_std = log(mx_base))
  
  # Add a localized young-adult shock (ages 20-35) with smooth 50+ rates
  obs <- data.table(grp = "shock", age = ages_ab, Ex = 50000)
  obs <- merge(obs, iv[, .(age, x = x_mid)], by = "age")
  obs <- merge(obs, std_dt[, .(x, mx_std)], by = "x")
  shock_mult <- ifelse(obs$age >= 20 & obs$age <= 35, 1.45, 1.0)
  obs[, Dx := round(Ex * mx_std * shock_mult)]
  
  fits <- fit_mortality_models(
    data = obs[, .(grp, age, Dx, Ex)],
    standard = std_dt,
    by = "grp",
    age_col = "age",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = c(0.2, seq(1.5, 105.5, by = 1)),
    force_models = data.table(grp = "shock", forced_model = "garm_two_regime"),
    decouple_infant = TRUE,
    progress = FALSE
  )
  
  expect_equal(fits$diagnostics$selected_model, "garm_two_regime")
  expect_true(fits$diagnostics$monotone_ok)
  
  preds <- predict_mortality_rates(fits, standard = std_dt, n_sim = 50L, seed = 2L, progress = FALSE)
  est <- preds$estimates
  # Check continuity across the age-50 regime boundary
  jump_50 <- abs(log(est[x == 50.5]$mx_s) - log(est[x == 49.5]$mx_s))
  expect_lt(jump_50, 0.20)
  expect_equal(ncol(preds$simulations), 52L)
})

test_that("fit_mortality_models omits infant RE cleanly when no <1 bin exists", {
  ages_ab <- c(0, seq(5, 85, by = 5)) # Coarse 0-4 starting bin (midpoint 1.5)
  iv <- compute_age_intervals(ages_ab)
  std_grid <- sort(unique(c(0.2, seq(1.5, 105.5, by = 1))))
  mx_base <- ifelse(std_grid < 1, 0.005, 0.0002 + 0.00005 * exp(0.085 * std_grid))
  std_dt <- data.table(x = std_grid, mx_std = mx_base, log_mx_std = log(mx_base))
  
  obs <- data.table(grp = "coarse04", age = ages_ab, Ex = 40000)
  obs <- merge(obs, iv[, .(age, x = x_mid)], by = "age")
  obs <- merge(obs, std_dt[, .(x, mx_std)], by = "x")
  obs[, Dx := round(Ex * mx_std)]
  
  fits <- fit_mortality_models(
    data = obs[, .(grp, age, Dx, Ex)],
    standard = std_dt,
    by = "grp",
    age_col = "age",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = c(0.2, seq(1.5, 105.5, by = 1)),
    decouple_infant = TRUE,
    progress = FALSE
  )
  
  expect_true(fits$diagnostics$converged)
  expect_true(fits$diagnostics$monotone_ok)
  preds <- predict_mortality_rates(fits, standard = std_dt, progress = FALSE)
  expect_true(all(is.finite(preds$estimates$mx_s)))
})