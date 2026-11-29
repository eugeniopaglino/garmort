# ==============================================================================
# Stress Tests: Infant Boundary Guard, C1 Continuity, Old-Age Clamping,
#               TOPALS Offset Simulations, and U.S. State Edge Cases
# ==============================================================================

library(testthat)
suppressPackageStartupMessages(suppressWarnings(library(data.table)))

build_test_standard <- function() {
  rds_path <- system.file("extdata", "hmd_test_data.rds", package = "garmort")
  skip_if(rds_path == "", message = "Bundled hmd_test_data.rds not found in inst/extdata.")
  hmd <- readRDS(rds_path)
  std_grid <- sort(unique(c(0.2, 3, seq(1.5, 111.5, by = 1))))
  std_in <- hmd$std_input[year == max(year) & sex %in% c("Female", "Male")]
  build_standard(
    data = std_in,
    age_col = "x",
    mx_col = "mx",
    by = "sex",
    pred_ages = std_grid,
    k = 30L,
    kannisto = TRUE,
    monotone_age = 50
  )$standard
}

# Helper to build synthetic abridged data (0, 1, 5, ..., 90+) from a standard
make_synthetic_series <- function(std_dt, sex_val = "Male", total_pop = 2e6,
                                  rate_mult = 0.7, zero_infant = FALSE,
                                  young_mult = 1.0, seed = 123L) {
  set.seed(seed)
  ages <- c(0L, 1L, seq(5L, 90L, by = 5L))                # 20 age bins
  mids <- c(0.2, 3.0, seq(7.5, 87.5, by = 5), 94.5)       # 20 midpoints
  s <- std_dt[sex == sex_val]
  mx_ref <- stats::approx(s$x, s$mx_std, xout = mids, rule = 2)$y
  
  # 2 + 9 + 9 = 20 realistic age-distribution weights
  w <- c(0.012, 0.048, rep(0.065, 9), 0.06, 0.055, 0.048,
         0.04, 0.03, 0.02, 0.012, 0.008, 0.004)
  w <- w / sum(w)
  ex <- round(total_pop * w)
  
  mult <- rep(rate_mult, length(ages))
  mult[ages >= 15L & ages <= 40L] <- rate_mult * young_mult
  mu <- ex * mx_ref * mult
  dx <- stats::rpois(length(ages), lambda = mu)
  if (isTRUE(zero_infant)) dx[1L] <- 0L
  
  data.table(
    series = "syn",
    sex = sex_val,
    x = ages,
    Dx = dx,
    Ex = ex
  )
}


# ------------------------------------------------------------------------------
# 1. SYNTHETIC BOUNDARY & SIMULATION STRESS TESTS
# ------------------------------------------------------------------------------

test_that("Zero infant deaths with large exposure does not invert age 0 or collapse beta", {
  std_dt <- build_test_standard()
  pred_grid <- c(0.2, seq(1.5, 111.5, by = 1))
  
  dat <- make_synthetic_series(
    std_dt, sex_val = "Male", total_pop = 4e6,
    rate_mult = 0.65, zero_infant = TRUE, young_mult = 0.65, seed = 101L
  )
  
  fits <- fit_mortality_models(
    data = dat,
    standard = std_dt,
    by = c("series", "sex"),
    std_by = "sex",
    age_col = "x",
    dx_col = "Dx",
    ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = pred_grid,
    dof = 8L,
    decouple_infant = TRUE,
    infant_sp = 2,
    check_infant = TRUE,
    min_infant_drop = 0.5,
    min_deaths_for_smooth = 250,
    monotone_age = 50,
    progress = FALSE
  )
  
  diag <- fits$diagnostics
  expect_true(all(diag$converged))
  expect_true(all(diag$monotone_ok))
  expect_true(all(diag$infant_ok))
  
  est <- predict_mortality_rates(
    fits, standard = std_dt, pred_ages = pred_grid, n_sim = 0L, progress = FALSE
  )$estimates
  setorder(est, x)
  
  log_m0 <- log(est[x == 0.2, mx_s])
  log_m1 <- log(est[x == 1.5, mx_s])
  log_min_child <- min(log(est[x >= 1 & x <= 15, mx_s]))
  expect_gt(log_m0, log_m1)
  expect_gte(log_m0 - log_min_child, 0.5)
  
  expect_lt(max(log(est$mx_s)), 0.6)
  if (diag$selected_model %in% c("garm_two_regime", "garm_flexible", "garm_joint")) {
    hi_ratio <- log(est[x >= 87.5, mx_s]) - log(est[x >= 87.5, mx_std])
    expect_lt(diff(range(hi_ratio)), 1e-8)
  }
})


test_that("garm_two_regime enforces C1 smoothness across age 50 and accurate TOPALS simulations", {
  std_dt <- build_test_standard()
  pred_grid <- c(0.2, seq(1.5, 111.5, by = 1))
  
  dat <- make_synthetic_series(
    std_dt, sex_val = "Male", total_pop = 5e6,
    rate_mult = 0.85, zero_infant = FALSE, young_mult = 1.45, seed = 202L
  )
  ov <- data.table(series = "syn", sex = "Male", forced_model = "garm_two_regime")
  
  fits <- fit_mortality_models(
    data = dat,
    standard = std_dt,
    by = c("series", "sex"),
    std_by = "sex",
    age_col = "x",
    dx_col = "Dx",
    ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = pred_grid,
    dof = 8L,
    decouple_infant = TRUE,
    force_models = ov,
    progress = FALSE
  )
  
  expect_equal(fits$diagnostics$selected_model, "garm_two_regime")
  expect_true(fits$diagnostics$monotone_ok)
  expect_true(fits$diagnostics$infant_ok)
  
  preds <- predict_mortality_rates(
    fits, standard = std_dt, pred_ages = pred_grid,
    n_sim = 60L, seed = 42L, progress = FALSE
  )
  est <- preds$estimates
  sims <- preds$simulations
  setorder(est, x)
  setorder(sims, x)
  
  # C1 transition check: no sharp second-difference kink around age 50
  dev_mid <- log(est[x >= 35.5 & x <= 65.5, mx_s]) - log(est[x >= 35.5 & x <= 65.5, mx_std])
  expect_lt(max(abs(diff(dev_mid, differences = 2L))), 0.05)
  
  # Upper-age clamping check: constant log-ratio for x >= 87.5
  hi_ratio <- log(est[x >= 87.5, mx_s]) - log(est[x >= 87.5, mx_std])
  expect_lt(diff(range(hi_ratio)), 1e-8)
  
  # Simulation check: confirms log_mx_std offset is added once in posterior draws
  sim_cols <- paste0("sim_", 1:60)
  adult_idx <- which(est$x >= 30.5 & est$x <= 80.5)
  sim_mat <- as.matrix(sims[adult_idx, .SD, .SDcols = sim_cols])
  sim_log_mean <- rowMeans(log(sim_mat))
  expect_true(all(is.finite(sim_log_mean)))
  expect_lt(max(abs(sim_log_mean - log(est$mx_s[adult_idx]))), 0.15)
})


test_that("min_young_deaths blocks garm_two_regime when young-age counts are sparse", {
  std_dt <- build_test_standard()
  pred_grid <- c(0.2, seq(1.5, 111.5, by = 1))
  
  dat <- make_synthetic_series(
    std_dt, sex_val = "Male", total_pop = 1.2e5,
    rate_mult = 1.0, zero_infant = TRUE, young_mult = 0.25, seed = 303L
  )
  dat[x < 50L, Dx := pmin(Dx, 1L)]
  dat[x >= 60L & x < 90L, Dx := Dx + 60L]
  
  expect_gt(sum(dat[x < 90L, Dx]), 500)
  expect_lt(sum(dat[x >= 1L & x < 50L, Dx]), 50)
  
  fits <- fit_mortality_models(
    data = dat,
    standard = std_dt,
    by = c("series", "sex"),
    std_by = "sex",
    age_col = "x",
    dx_col = "Dx",
    ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = pred_grid,
    dof = 8L,
    min_deaths_for_smooth = 250,
    min_young_deaths = 50,
    progress = FALSE
  )
  
  expect_false(fits$diagnostics$selected_model == "garm_two_regime")
  expect_true(fits$diagnostics$converged)
  expect_true(fits$diagnostics$monotone_ok)
  expect_true(fits$diagnostics$infant_ok)
})


# ------------------------------------------------------------------------------
# 2. U.S. STATE STRESS TESTS (inst/extdata/us_stress_test_data.rds)
# ------------------------------------------------------------------------------

test_that("U.S. state stress cases pass infant, monotonicity, and tail checks", {
  rds_path <- system.file("extdata", "us_stress_test_data.rds", package = "garmort")
  skip_if(rds_path == "", message = "us_stress_test_data.rds not found in inst/extdata.")
  
  raw_obj <- readRDS(rds_path)
  if (is.list(raw_obj) && !is.data.frame(raw_obj) && all(c("data", "standard") %in% names(raw_obj))) {
    stress_dt   <- as.data.table(raw_obj$data)
    std_dt      <- as.data.table(raw_obj$standard)
    std_by_cols <- intersect(c("year", "sex"), names(std_dt))
  } else {
    stress_dt   <- as.data.table(raw_obj)
    std_dt      <- build_test_standard()
    std_by_cols <- "sex"
  }
  
  pred_grid <- c(0.2, seq(1.5, 111.5, by = 1))
  
  fits <- fit_mortality_models(
    data = stress_dt,
    standard = std_dt,
    by = c("state_abb", "year", "sex", "nativity"),
    std_by = std_by_cols,
    age_col = "x",
    dx_col = "Dx",
    ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = pred_grid,
    dof = 8L,
    decouple_infant = TRUE,
    infant_sp = 2,
    check_infant = TRUE,
    min_infant_drop = 0.5,
    min_deaths_for_smooth = 500,
    min_young_deaths = 50,
    monotone_age = 50,
    joint_col = "nativity",
    joint_exclude = "Total",
    workers = 1L,
    progress = FALSE
  )
  
  diag <- fits$diagnostics
  expect_true(all(diag$converged))
  expect_true(all(diag$monotone_ok))
  expect_true(all(diag$infant_ok))
  
  preds <- predict_mortality_rates(
    fits, standard = std_dt, pred_ages = pred_grid,
    n_sim = 200L, seed = 42L, progress = FALSE
  )
  est <- preds$estimates
  
  chk_dt <- est[, {
    ord <- order(x)
    xv  <- x[ord]
    lmx <- log(mx_s[ord])
    lstd <- log(mx_std[ord])
    m0 <- lmx[xv == 0.2]
    m1 <- lmx[xv == 1.5]
    m_min_child <- min(lmx[xv >= 1 & xv <= 15])
    hi_range <- diff(range(lmx[xv >= 87.5] - lstd[xv >= 87.5]))
    .(
      drop_01      = m0 - m1,
      drop_min     = m0 - m_min_child,
      max_log_mx   = max(lmx),
      hi_dev_range = hi_range
    )
  }, by = .(state_abb, year, sex, nativity)]
  
  chk_dt <- merge(
    chk_dt,
    diag[, .(state_abb, year, sex, nativity, selected_model, edf)],
    by = c("state_abb", "year", "sex", "nativity")
  )
  
  expect_true(all(chk_dt$drop_01 > 0))
  expect_true(all(chk_dt$drop_min >= 0.5))
  expect_true(all(chk_dt$max_log_mx < 0.6))
  
  topals_only <- chk_dt[selected_model %in% c("garm_two_regime", "garm_flexible", "garm_joint")]
  if (nrow(topals_only) > 0L) {
    expect_true(all(topals_only$hi_dev_range < 1e-8))
  }
  
  # ----------------------------------------------------------------------------
  # 3. DIAGNOSTIC PDFs (matching test-hmd-reconstruction.R conventions)
  # ----------------------------------------------------------------------------
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_dir <- get_test_plot_dir()
    
    panel_levels <- unique(stress_dt[order(state_abb, year, sex), paste(state_abb, year, sex)])
    
    obs_plot <- copy(stress_dt)
    obs_plot[, c("x_mid", "is_open") := {
      iv <- compute_age_intervals(x)
      idx <- match(x, iv$age)
      list(iv$x_mid[idx], iv$is_open[idx])
    }, by = .(state_abb, year, sex, nativity)]
    obs_plot[, `:=`(
      mx_obs = Dx / Ex,
      panel  = factor(paste(state_abb, year, sex), levels = panel_levels)
    )]
    
    est_plot <- copy(est)
    est_plot[, panel := factor(paste(state_abb, year, sex), levels = panel_levels)]
    
    # Compute 95% credible intervals on predicted mx_s directly from posterior draws
    sim_cols <- paste0("sim_", seq_len(200L))
    sim_mat <- as.matrix(preds$simulations[, .SD, .SDcols = sim_cols])
    ci_plot <- preds$simulations[, .(state_abb, year, sex, nativity, x)]
    ci_plot[, `:=`(
      mx_l95 = apply(sim_mat, 1L, stats::quantile, probs = 0.025, na.rm = TRUE),
      mx_u95 = apply(sim_mat, 1L, stats::quantile, probs = 0.975, na.rm = TRUE),
      panel  = factor(paste(state_abb, year, sex), levels = panel_levels)
    )]
    
    # Build combined FB + USB annotation labels for Page 1
    diag_plot <- copy(diag)
    diag_plot[, panel := factor(paste(state_abb, year, sex), levels = panel_levels)]
    both_lbl <- diag_plot[, {
      fb_r  <- .SD[nativity == "Foreign-born"]
      usb_r <- .SD[nativity == "US-born"]
      l1 <- if (nrow(fb_r) == 1L) {
        sprintf("FB: %s (edf=%.1f, D=%s)", fb_r$selected_model, fb_r$edf, format(round(fb_r$total_deaths), big.mark = ","))
      } else ""
      l2 <- if (nrow(usb_r) == 1L) {
        sprintf("USB: %s (edf=%.1f)", usb_r$selected_model, usb_r$edf)
      } else ""
      .(x_lbl = -Inf, y_lbl = Inf, label = paste(l1, l2, sep = "\n"))
    }, by = panel]
    
    # --- PDF 1: us_stress_log_mx_fit.pdf (Page 1: Both Nativities; Page 2: FB + 95% CI) ---
    p_both <- ggplot2::ggplot() +
      ggplot2::geom_line(
        data = est_plot[nativity == "US-born" & mx_std > 0],
        ggplot2::aes(x = x, y = log(mx_std), linetype = "Standard"),
        color = "grey55", linewidth = 0.7
      ) +
      ggplot2::geom_point(
        data = obs_plot[is.finite(mx_obs) & mx_obs > 0],
        ggplot2::aes(x = x_mid, y = log(mx_obs), color = nativity, shape = is_open),
        alpha = 0.55, size = 1.4
      ) +
      ggplot2::geom_line(
        data = est_plot[mx_s > 0],
        ggplot2::aes(x = x, y = log(mx_s), color = nativity),
        linewidth = 0.85
      ) +
      ggplot2::geom_text(
        data = both_lbl,
        ggplot2::aes(x = x_lbl, y = y_lbl, label = label),
        hjust = -0.03, vjust = 1.15, size = 2.5, lineheight = 1.05,
        color = "grey15", inherit.aes = FALSE
      ) +
      ggplot2::facet_wrap(~panel, ncol = 4) +
      ggplot2::scale_color_manual(values = c("Foreign-born" = "#D95F02", "US-born" = "#1B9E77")) +
      ggplot2::scale_linetype_manual(values = c("Standard" = "dotted")) +
      ggplot2::scale_shape_manual(
        values = c("FALSE" = 16, "TRUE" = 1),
        labels = c("FALSE" = "Fitted Abridged", "TRUE" = "Excluded Open (90+)")
      ) +
      ggplot2::labs(
        title = "U.S. State Stress-Test Fits: Foreign-Born vs. US-Born Log Mortality Rates",
        subtitle = "Solid = Modeled 1x1 | Points = Observed abridged | Dotted grey = Reference standard",
        x = "Age", y = "log(mx)", color = NULL, shape = NULL, linetype = NULL
      ) +
      ggplot2::theme_minimal(base_size = 10.5) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "bold"),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    # Page 2: Foreign-born only with 95% CI ribbon + zero-death rug markers
    fb_obs <- obs_plot[nativity == "Foreign-born"]
    fb_zero <- fb_obs[Dx == 0 & is_open == FALSE]
    fb_zero[, y_zero := -Inf]
    
    fb_lbl <- merge(
      diag_plot[nativity == "Foreign-born", .(panel, selected_model, edf, total_deaths)],
      chk_dt[nativity == "Foreign-born", .(panel = factor(paste(state_abb, year, sex), levels = panel_levels), drop_min)],
      by = "panel"
    )
    fb_lbl[, `:=`(
      x_lbl = -Inf,
      y_lbl = Inf,
      label = sprintf("Model: %s (edf=%.1f, D=%s)\nInfant drop: %.2f log-units",
                      selected_model, edf, format(round(total_deaths), big.mark = ","), drop_min)
    )]
    
    p_fb_ci <- ggplot2::ggplot() +
      ggplot2::geom_ribbon(
        data = ci_plot[nativity == "Foreign-born" & mx_l95 > 0 & mx_u95 > 0],
        ggplot2::aes(x = x, ymin = log(mx_l95), ymax = log(mx_u95), fill = "95% Credible Interval"),
        alpha = 0.35
      ) +
      ggplot2::geom_line(
        data = est_plot[nativity == "Foreign-born" & mx_std > 0],
        ggplot2::aes(x = x, y = log(mx_std), color = "Standard"),
        linetype = "dotted", linewidth = 0.8
      ) +
      ggplot2::geom_line(
        data = est_plot[nativity == "Foreign-born" & mx_s > 0],
        ggplot2::aes(x = x, y = log(mx_s), color = "Modeled 1x1"),
        linewidth = 0.9
      ) +
      ggplot2::geom_point(
        data = fb_obs[is.finite(mx_obs) & mx_obs > 0],
        ggplot2::aes(x = x_mid, y = log(mx_obs), shape = is_open),
        color = "black", size = 1.5, alpha = 0.8
      ) +
      ggplot2::geom_point(
        data = fb_zero,
        ggplot2::aes(x = x_mid, y = y_zero),
        shape = 24, fill = "#B22222", color = "#B22222", size = 1.6
      ) +
      ggplot2::geom_text(
        data = fb_lbl,
        ggplot2::aes(x = x_lbl, y = y_lbl, label = label),
        hjust = -0.03, vjust = 1.15, size = 2.6, lineheight = 1.05,
        color = "grey15", inherit.aes = FALSE
      ) +
      ggplot2::facet_wrap(~panel, ncol = 4) +
      ggplot2::scale_fill_manual(values = c("95% Credible Interval" = "#E29595")) +
      ggplot2::scale_color_manual(values = c("Modeled 1x1" = "#B22222", "Standard" = "#2B5C8F")) +
      ggplot2::scale_shape_manual(
        values = c("FALSE" = 16, "TRUE" = 1),
        labels = c("FALSE" = "Fitted Abridged", "TRUE" = "Excluded Open (90+)")
      ) +
      ggplot2::labs(
        title = "U.S. State Stress-Test Fits (Foreign-Born Only with 95% Credible Intervals)",
        subtitle = "Red triangles along bottom axis mark observed zero-death age bins (Dx = 0)",
        x = "Age", y = "log(mx)", color = NULL, fill = NULL, shape = NULL
      ) +
      ggplot2::theme_minimal(base_size = 10.5) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "bold"),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    grDevices::pdf(file.path(plot_dir, "us_stress_log_mx_fit.pdf"), width = 14, height = 9.5)
    print(p_both)
    print(p_fb_ci)
    grDevices::dev.off()
    
    # --- PDF 2: us_stress_model_comparison.pdf (All Candidate Models on FB Edge Cases) ---
    model_list <- c("garm_two_regime", "garm_flexible", "gam_kannisto", "garm_joint", "brass")
    all_keys <- unique(stress_dt[, .(state_abb, year, sex, nativity)])
    auto_map <- diag[nativity == "Foreign-born", .(
      state_abb, year, sex, auto_model = selected_model
    )]
    
    mod_est_list  <- vector("list", length(model_list))
    mod_diag_list <- vector("list", length(model_list))
    
    for (idx in seq_along(model_list)) {
      m_name <- model_list[idx]
      fm_dt <- copy(all_keys)[, forced_model := m_name]
      
      f_m <- fit_mortality_models(
        data = stress_dt,
        standard = std_dt,
        by = c("state_abb", "year", "sex", "nativity"),
        std_by = std_by_cols,
        age_col = "x",
        dx_col = "Dx",
        ex_col = "Ex",
        compute_midpoints = TRUE,
        exclude_open = TRUE,
        pred_ages = pred_grid,
        dof = 8L,
        decouple_infant = TRUE,
        infant_sp = 2,
        check_infant = TRUE,
        min_infant_drop = 0.5,
        min_deaths_for_smooth = 500,
        min_young_deaths = 50,
        monotone_age = 50,
        joint_col = "nativity",
        joint_exclude = "Total",
        force_models = fm_dt,
        workers = 1L,
        progress = FALSE
      )
      
      p_m <- predict_mortality_rates(
        f_m, standard = std_dt, pred_ages = pred_grid, n_sim = 0L, progress = FALSE
      )
      
      e_m <- copy(p_m$estimates[nativity == "Foreign-born"])
      e_m[, `:=`(
        model = m_name,
        panel = factor(paste(state_abb, year, sex), levels = panel_levels)
      )]
      d_m <- copy(f_m$diagnostics[nativity == "Foreign-born"])
      d_m[, `:=`(
        model = m_name,
        panel = factor(paste(state_abb, year, sex), levels = panel_levels)
      )]
      
      mod_est_list[[idx]]  <- e_m
      mod_diag_list[[idx]] <- d_m
    }
    
    mod_est  <- rbindlist(mod_est_list, use.names = TRUE)
    mod_diag <- rbindlist(mod_diag_list, use.names = TRUE)
    mod_est[, model := factor(model, levels = model_list)]
    mod_diag[, model := factor(model, levels = model_list)]
    
    inf_summary <- mod_est[, {
      ord <- order(x)
      xv  <- x[ord]
      lmx <- log(mx_s[ord])
      .(drop_min = lmx[xv == 0.2] - min(lmx[xv >= 1 & xv <= 15]))
    }, by = .(state_abb, year, sex, panel, model)]
    
    panel_info <- merge(
      mod_diag[, .(state_abb, year, sex, panel, model, bic, edf, monotone_ok, infant_ok, n_violations)],
      inf_summary,
      by = c("state_abb", "year", "sex", "panel", "model"),
      all.x = TRUE
    )
    panel_info <- merge(panel_info, auto_map, by = c("state_abb", "year", "sex"), all.x = TRUE)
    panel_info[, `:=`(
      is_auto     = (as.character(model) == auto_model),
      checks_ok   = (!is.na(monotone_ok) & monotone_ok) & (!is.na(infant_ok) & infant_ok),
      x_lbl       = -Inf,
      y_lbl       = Inf,
      stat_label  = sprintf(
        "EDF: %.1f | BIC: %.0f\nMono: %s | Inf: %s (%.2f)",
        edf, bic,
        fifelse(!is.na(monotone_ok) & monotone_ok, "OK", "FAIL"),
        fifelse(!is.na(infant_ok) & infant_ok, "OK", "FAIL"),
        drop_min
      )
    )]
    
    model_colors <- c(
      "garm_two_regime" = "#1b9e77",
      "garm_flexible"   = "#d95f02",
      "gam_kannisto"    = "#7570b3",
      "garm_joint"      = "#e7298a",
      "brass"           = "#666666"
    )
    
    # Split 12 panels into 3 pages of 4 columns x 5 model rows
    page_groups <- split(panel_levels, ceiling(seq_along(panel_levels) / 4L))
    
    grDevices::pdf(file.path(plot_dir, "us_stress_model_comparison.pdf"), width = 13, height = 11)
    for (pg_idx in seq_along(page_groups)) {
      pg_panels <- page_groups[[pg_idx]]
      sub_est  <- mod_est[panel %in% pg_panels & mx_s > 0]
      sub_obs  <- fb_obs[panel %in% pg_panels & is.finite(mx_obs) & mx_obs > 0]
      sub_zero <- fb_zero[panel %in% pg_panels]
      sub_lbl  <- panel_info[panel %in% pg_panels]
      sub_auto <- copy(sub_lbl[is_auto == TRUE])
      sub_auto[, `:=`(
        xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
        x_badge = Inf, y_badge = -Inf, badge = "SELECTED (AUTO)"
      )]
      
      p_cmp <- ggplot2::ggplot() +
        ggplot2::geom_rect(
          data = sub_auto,
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
          fill = "#FFF7DC", color = "#2C3E50", linewidth = 0.8, inherit.aes = FALSE
        ) +
        ggplot2::geom_line(
          data = sub_est[mx_std > 0],
          ggplot2::aes(x = x, y = log(mx_std)),
          color = "grey65", linetype = "dotted", linewidth = 0.7
        ) +
        ggplot2::geom_line(
          data = sub_est,
          ggplot2::aes(x = x, y = log(mx_s), color = model),
          linewidth = 0.9
        ) +
        ggplot2::geom_point(
          data = sub_obs,
          ggplot2::aes(x = x_mid, y = log(mx_obs), shape = is_open),
          color = "black", size = 1.35, alpha = 0.75
        ) +
        ggplot2::geom_point(
          data = sub_zero,
          ggplot2::aes(x = x_mid, y = y_zero),
          shape = 24, fill = "#B22222", color = "#B22222", size = 1.4
        ) +
        ggplot2::geom_text(
          data = sub_lbl[checks_ok == TRUE],
          ggplot2::aes(x = x_lbl, y = y_lbl, label = stat_label),
          hjust = -0.04, vjust = 1.15, size = 2.55, lineheight = 1.05, color = "grey20"
        ) +
        ggplot2::geom_text(
          data = sub_lbl[checks_ok == FALSE],
          ggplot2::aes(x = x_lbl, y = y_lbl, label = stat_label),
          hjust = -0.04, vjust = 1.15, size = 2.55, lineheight = 1.05,
          color = "#B22222", fontface = "bold"
        ) +
        ggplot2::geom_label(
          data = sub_auto,
          ggplot2::aes(x = x_badge, y = y_badge, label = badge),
          hjust = 1.04, vjust = -0.35, size = 2.4, fontface = "bold",
          fill = "#2C3E50", color = "white", linewidth = 0, inherit.aes = FALSE
        ) +
        ggplot2::facet_grid(model ~ panel) +
        ggplot2::scale_color_manual(values = model_colors, guide = "none") +
        ggplot2::scale_shape_manual(
          values = c("FALSE" = 16, "TRUE" = 1),
          labels = c("FALSE" = "Fitted Abridged", "TRUE" = "Excluded Open (90+)")
        ) +
        ggplot2::labs(
          title = sprintf("Model Comparison on Foreign-Born Stress Cases (Page %d of %d)",
                          pg_idx, length(page_groups)),
          subtitle = "Shaded panel = Auto-selected model | Colored = Modeled | Dotted = Standard | Red triangles = Dx = 0 bins",
          x = "Age", y = "log(mx)", shape = NULL
        ) +
        ggplot2::theme_minimal(base_size = 10.5) +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_text(face = "bold"),
          strip.text = ggplot2::element_text(face = "bold")
        )

      print(p_cmp)
    }
    grDevices::dev.off()
  }
})