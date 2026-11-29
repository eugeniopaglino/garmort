library(testthat)
suppressPackageStartupMessages(suppressWarnings(library(data.table)))

test_that("HMD abridged counts reconstruct single-year rates and life tables accurately", {
  rds_path <- system.file("extdata", "hmd_test_data.rds", package = "garmort")
  skip_if(rds_path == "", message = "HMD test fixture not found in inst/extdata.")
  
  hmd <- readRDS(rds_path)
  
  # Include x = 3 so the [1, 5) abridged midpoint matches during model fitting
  std_grid <- sort(unique(c(0.2, 3, seq(1.5, 110.5, by = 1))))
  pred_1y  <- c(0.2, seq(1.5, 110.5, by = 1))
  
  std_res <- build_standard(
    data = hmd$std_input,
    age_col = "x",
    mx_col = "mx",
    by = "sex",
    pred_ages = std_grid,
    kannisto = TRUE
  )
  expect_true(all(std_res$diagnostics$monotone_ok))
  
  # Fit across all country-years x 3 sexes simultaneously (automatic selection)
  fits <- fit_mortality_models(
    data = hmd$abridged,
    standard = std_res$standard,
    by = c("country", "year", "sex"),
    std_by = "sex",
    age_col = "age",
    dx_col = "Dx",
    ex_col = "Ex",
    compute_midpoints = TRUE,
    exclude_open = TRUE,
    pred_ages = pred_1y,
    progress = FALSE
  )
  
  # Every reconstructed curve must obey 50+ monotonicity
  expect_true(all(fits$diagnostics$monotone_ok))
  
  # Point predictions + posterior simulations
  preds <- predict_mortality_rates(
    fits,
    standard = std_res$standard,
    pred_ages = pred_1y,
    n_sim = 300L,
    seed = 42L,
    progress = FALSE
  )
  
  est <- copy(preds$estimates)
  est[, age := fifelse(x == 0.2, 0L, as.integer(floor(x)))]
  
  # Point-estimate single-year life tables
  lt_est <- lt_single(est, age_col = "age", mx_col = "mx_s",
                      by = c("country", "year", "sex"), radix = 1)
  
  # Posterior simulated single-year & abridged life table summaries
  sim_lt <- sim_life_table(
    preds$simulations,
    by = c("country", "year", "sex"),
    max_abridged_age = 85,
    radix = 1,
    progress = FALSE
  )
  s_sum <- sim_lt$single_year_summary
  
  # Save diagnostics + simulation summaries to artifact folder for remote inspection
  saveRDS(
    list(diagnostics = fits$diagnostics, single_year_summary = s_sum),
    file.path(get_test_plot_dir(), "hmd_ci_diagnostics.rds")
  )
  
  # Verify credible interval ordering with floating-point tolerance
  tol <- 1e-12
  bad_mx <- s_sum[!(mx_l95 <= mx_mean + tol & mx_mean <= mx_u95 + tol)]
  expect_equal(
    nrow(bad_mx), 0L,
    info = paste(utils::capture.output(print(head(bad_mx, 10))), collapse = "\n")
  )
  
  bad_ex <- s_sum[!(ex_l95 <= ex_mean + tol & ex_mean <= ex_u95 + tol)]
  expect_equal(
    nrow(bad_ex), 0L,
    info = paste(utils::capture.output(print(head(bad_ex, 10))), collapse = "\n")
  )
  
  # Merge point-estimate single-year life tables with HMD truth
  comp <- merge(
    lt_est[, .(country, year, sex, age, mx_s = mx, lx_s = lx, ex_s = ex)],
    hmd$truth_1y,
    by = c("country", "year", "sex", "age")
  )
  
  # Accuracy checks by country-year (Total sex)
  tot <- comp[sex == "Total"]
  
  # 1. Life expectancy at birth (e0) and age 60 (e60)
  e0_err <- tot[age == 0, .(err = abs(ex_s - ex_true)), by = .(country, year)]
  expect_lt(e0_err[country == "USA" & year == 2015L]$err, 0.35)
  expect_lt(e0_err[country == "RUS" & year == 2000L]$err, 0.35)
  expect_lt(e0_err[country == "JPN" & year == 1970L]$err, 0.35)
  expect_lt(e0_err[country == "ISL" & year == 2015L]$err, 0.60)
  
  e60_err <- tot[age == 60, .(err = abs(ex_s - ex_true)), by = .(country, year)]
  expect_lt(max(e60_err$err), 0.35)
  
  # 2. Single-year log-rate median absolute error across ages 1-84
  rate_err <- tot[age %between% c(1L, 84L) & mx_true > 0,
                  .(med_log_err = median(abs(log(mx_s) - log(mx_true)))),
                  by = .(country, year)]
  expect_lt(rate_err[country == "USA" & year == 2015L]$med_log_err, 0.05)
  expect_lt(rate_err[country == "RUS" & year == 2000L]$med_log_err, 0.06)
  expect_lt(rate_err[country == "JPN" & year == 1970L]$med_log_err, 0.06)
  expect_lt(rate_err[country == "ISL" & year == 2015L]$med_log_err, 0.25)
  
  # Additional stress-test checks for USA 2020 (acute pandemic + working-age shock)
  if (nrow(comp[country == "USA" & year == 2020L]) > 0L) {
    expect_lt(e0_err[country == "USA" & year == 2020L]$err, 0.35)
    expect_lt(rate_err[country == "USA" & year == 2020L]$med_log_err, 0.06)
    
    # Specifically verify 2020 Male e1 is free of spline-ringing distortion
    usa20_m_e1 <- comp[country == "USA" & year == 2020L & sex == "Male" & age == 1L]
    expect_lt(abs(usa20_m_e1$ex_s - usa20_m_e1$ex_true), 0.35)
  }
  
  # 3. Save diagnostic PDFs (auto-selected fits + cross-model comparison)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_dir <- get_test_plot_dir()
    series_levels <- unique(hmd$abridged[order(country, year), paste(country, year)])
    
    add_series <- function(d) {
      d <- copy(d)
      d[, series := factor(paste(country, year), levels = series_levels)]
      d
    }
    
    obs_plot <- add_series(hmd$abridged)
    obs_plot[, c("x", "is_open") := {
      iv <- compute_age_intervals(age)
      idx <- match(age, iv$age)
      list(iv$x_mid[idx], iv$is_open[idx])
    }, by = .(country, year, sex)]
    obs_plot[, mx_obs := Dx / Ex]
    
    diag_labels <- add_series(fits$diagnostics)[, .(
      series, sex,
      label = paste0("Model: ", selected_model, " (deaths=", round(total_deaths), ")")
    )]
    
    est_plot   <- add_series(preds$estimates)
    comp_plot  <- add_series(comp)
    comp_plot[, x := fifelse(age == 0L, 0.2, age + 0.5)]
    s_sum_plot <- add_series(s_sum)
    s_sum_plot[, x_mid := fifelse(x == 0L, 0.2, x + 0.5)]
    
    # Plot A: Log-mortality rates + 95% CI ribbon (Auto-Selected Model)
    p_mx <- ggplot2::ggplot() +
      ggplot2::geom_ribbon(
        data = s_sum_plot[mx_l95 > 0 & mx_u95 > 0],
        ggplot2::aes(x = x_mid, ymin = log(mx_l95), ymax = log(mx_u95), fill = "95% Credible Interval"),
        alpha = 0.35
      ) +
      ggplot2::geom_line(
        data = est_plot[mx_std > 0],
        ggplot2::aes(x = x, y = log(mx_std), color = "Standard"),
        linetype = "dotted", linewidth = 0.8
      ) +
      ggplot2::geom_line(
        data = comp_plot[mx_true > 0],
        ggplot2::aes(x = x, y = log(mx_true), color = "True 1x1 HMD"),
        linetype = "dashed", linewidth = 0.8
      ) +
      ggplot2::geom_line(
        data = est_plot[mx_s > 0],
        ggplot2::aes(x = x, y = log(mx_s), color = "Modeled 1x1"),
        linewidth = 0.9
      ) +
      ggplot2::geom_point(
        data = obs_plot[mx_obs > 0],
        ggplot2::aes(x = x, y = log(mx_obs), shape = is_open),
        color = "black", size = 1.6, alpha = 0.8
      ) +
      ggplot2::geom_text(
        data = diag_labels,
        ggplot2::aes(x = 5, y = -0.5, label = label),
        hjust = 0, vjust = 1, size = 2.9, color = "grey20"
      ) +
      ggplot2::facet_grid(series ~ sex) +
      ggplot2::scale_fill_manual(values = c("95% Credible Interval" = "#E29595")) +
      ggplot2::scale_shape_manual(
        values = c("FALSE" = 16, "TRUE" = 1),
        labels = c("FALSE" = "Fitted Abridged", "TRUE" = "Excluded Open (85+)")
      ) +
      ggplot2::scale_color_manual(
        values = c("Modeled 1x1" = "#B22222", "True 1x1 HMD" = "black", "Standard" = "#2B5C8F")
      ) +
      ggplot2::labs(
        title = "HMD Abridged-to-Single-Year Reconstruction: Log Mortality Rates",
        x = "Age", y = "log(mx)", color = NULL, fill = NULL, shape = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = "bottom")
    
    grDevices::pdf(file.path(plot_dir, "hmd_log_mx_fit.pdf"), width = 12, height = 11)
    print(p_mx)
    grDevices::dev.off()
    
    # Plot B: Remaining life expectancy (ex) + 95% CI ribbon (Auto-Selected Model)
    e0_labels <- comp_plot[age == 0L, .(
      label = sprintf("e0 diff: %+.2f yrs", ex_s - ex_true)
    ), by = .(series, sex)]
    
    p_ex <- ggplot2::ggplot() +
      ggplot2::geom_ribbon(
        data = s_sum_plot[x <= 100],
        ggplot2::aes(x = x, ymin = ex_l95, ymax = ex_u95, fill = "95% Credible Interval"),
        alpha = 0.35
      ) +
      ggplot2::geom_line(
        data = comp_plot[age <= 100],
        ggplot2::aes(x = age, y = ex_true, color = "True 1x1 HMD"),
        linetype = "dashed", linewidth = 0.9
      ) +
      ggplot2::geom_line(
        data = comp_plot[age <= 100],
        ggplot2::aes(x = age, y = ex_s, color = "Modeled 1x1"),
        linewidth = 0.9
      ) +
      ggplot2::geom_text(
        data = e0_labels,
        ggplot2::aes(x = 58, y = 78, label = label),
        hjust = 0, size = 3.1, color = "grey20"
      ) +
      ggplot2::facet_grid(series ~ sex) +
      ggplot2::scale_fill_manual(values = c("95% Credible Interval" = "#E29595")) +
      ggplot2::scale_color_manual(
        values = c("Modeled 1x1" = "#B22222", "True 1x1 HMD" = "black")
      ) +
      ggplot2::labs(
        title = "HMD Abridged-to-Single-Year Reconstruction: Remaining Life Expectancy (ex)",
        x = "Exact Age", y = "Life Expectancy (Years)", color = NULL, fill = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = "bottom")
    
    grDevices::pdf(file.path(plot_dir, "hmd_ex_comparison.pdf"), width = 12, height = 11)
    print(p_ex)
    grDevices::dev.off()
    
    # =========================================================================
    # Plot C: Cross-Model Diagnostic Comparison (hmd_model_comparison.pdf)
    # =========================================================================
    model_list <- c("garm_two_regime", "garm_flexible", "gam_kannisto", "brass")
    all_keys <- unique(hmd$abridged[, .(country, year, sex)])
    auto_map <- fits$diagnostics[, .(country, year, sex, auto_model = selected_model)]
    
    mod_est_list  <- vector("list", length(model_list))
    mod_lt_list   <- vector("list", length(model_list))
    mod_diag_list <- vector("list", length(model_list))
    
    for (idx in seq_along(model_list)) {
      m_name <- model_list[idx]
      fm_dt <- copy(all_keys)[, forced_model := m_name]
      
      f_m <- fit_mortality_models(
        data = hmd$abridged,
        standard = std_res$standard,
        by = c("country", "year", "sex"),
        std_by = "sex",
        age_col = "age",
        dx_col = "Dx",
        ex_col = "Ex",
        compute_midpoints = TRUE,
        exclude_open = TRUE,
        pred_ages = pred_1y,
        force_models = fm_dt,
        progress = FALSE
      )
      
      p_m <- predict_mortality_rates(
        f_m,
        standard = std_res$standard,
        pred_ages = pred_1y,
        n_sim = 0L,
        progress = FALSE
      )
      
      e_m <- copy(p_m$estimates)
      e_m[, `:=`(
        model = m_name,
        age   = fifelse(x == 0.2, 0L, as.integer(floor(x)))
      )]
      lt_m <- lt_single(e_m, age_col = "age", mx_col = "mx_s",
                        by = c("country", "year", "sex"), radix = 1)
      lt_m[, model := m_name]
      
      d_m <- copy(f_m$diagnostics)
      d_m[, model := m_name]
      
      mod_est_list[[idx]]  <- e_m
      mod_lt_list[[idx]]   <- lt_m
      mod_diag_list[[idx]] <- d_m
    }
    
    mod_est  <- add_series(rbindlist(mod_est_list, use.names = TRUE))
    mod_lt   <- add_series(rbindlist(mod_lt_list, use.names = TRUE))
    mod_diag <- add_series(rbindlist(mod_diag_list, use.names = TRUE))
    
    mod_est[, model := factor(model, levels = model_list)]
    mod_lt[, model := factor(model, levels = model_list)]
    mod_diag[, model := factor(model, levels = model_list)]
    
    mod_comp <- merge(
      mod_lt[, .(country, year, sex, series, model, age, mx_s = mx, ex_s = ex)],
      hmd$truth_1y[, .(country, year, sex, age, mx_true, ex_true)],
      by = c("country", "year", "sex", "age")
    )
    mod_comp[, x := fifelse(age == 0L, 0.2, age + 0.5)]
    
    # Build clean per-panel annotations and auto-selection flags
    err_summary <- mod_comp[age %in% c(0L, 1L), .(
      e0_diff = ex_s[age == 0L] - ex_true[age == 0L],
      e1_diff = ex_s[age == 1L] - ex_true[age == 1L]
    ), by = .(country, year, sex, series, model)]
    
    panel_info <- merge(
      mod_diag[, .(country, year, sex, series, model, bic, edf, monotone_ok, n_violations)],
      err_summary,
      by = c("country", "year", "sex", "series", "model"),
      all.x = TRUE
    )
    panel_info <- merge(panel_info, auto_map, by = c("country", "year", "sex"), all.x = TRUE)
    panel_info[, `:=`(
      is_auto = (as.character(model) == auto_model),
      mono_ok_flag = (!is.na(monotone_ok) & monotone_ok),
      mono_txt = fifelse(
        !is.na(monotone_ok) & monotone_ok,
        "50+ mono: OK",
        sprintf("50+ mono: FAIL (%d)", n_violations)
      )
    )]
    panel_info[, stat_label := sprintf(
      "e0: %+.2f | e1: %+.2f | EDF: %.1f\n%s",
      e0_diff, e1_diff, edf, mono_txt
    )]
    
    model_colors <- c(
      "garm_two_regime" = "#1b9e77",
      "garm_flexible"   = "#d95f02",
      "gam_kannisto"    = "#7570b3",
      "brass"           = "#666666"
    )
    
    grDevices::pdf(file.path(plot_dir, "hmd_model_comparison.pdf"), width = 12, height = 10)
    
    # Pages 1..K: One page per test dataset (model ~ sex)
    for (ser in series_levels) {
      sub_est  <- mod_est[series == ser & mx_s > 0]
      sub_true <- comp_plot[series == ser & mx_true > 0]
      sub_obs  <- obs_plot[series == ser & mx_obs > 0]
      sub_lbl  <- panel_info[series == ser]
      sub_auto <- copy(sub_lbl[is_auto == TRUE])
      sub_auto[, `:=`(
        xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
        x_badge = Inf, y_badge = -Inf, badge = "SELECTED (AUTO)"
      )]
      
      p_ser <- ggplot2::ggplot() +
        ggplot2::geom_rect(
          data = sub_auto,
          ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
          fill = "#FFF7DC", color = "#2C3E50", linewidth = 0.85, inherit.aes = FALSE
        ) +
        ggplot2::geom_line(
          data = sub_est[mx_std > 0],
          ggplot2::aes(x = x, y = log(mx_std)),
          color = "grey65", linetype = "dotted", linewidth = 0.7
        ) +
        ggplot2::geom_line(
          data = sub_true,
          ggplot2::aes(x = x, y = log(mx_true)),
          color = "black", linetype = "dashed", linewidth = 0.7
        ) +
        ggplot2::geom_line(
          data = sub_est,
          ggplot2::aes(x = x, y = log(mx_s), color = model),
          linewidth = 0.95
        ) +
        ggplot2::geom_point(
          data = sub_obs,
          ggplot2::aes(x = x, y = log(mx_obs), shape = is_open),
          color = "black", size = 1.4, alpha = 0.75
        ) +
        ggplot2::geom_text(
          data = sub_lbl[mono_ok_flag == TRUE],
          ggplot2::aes(x = -Inf, y = Inf, label = stat_label),
          hjust = -0.04, vjust = 1.15, size = 2.75, lineheight = 1.05, color = "grey20"
        ) +
        ggplot2::geom_text(
          data = sub_lbl[mono_ok_flag == FALSE],
          ggplot2::aes(x = -Inf, y = Inf, label = stat_label),
          hjust = -0.04, vjust = 1.15, size = 2.75, lineheight = 1.05,
          color = "#B22222", fontface = "bold"
        ) +
        ggplot2::geom_label(
          data = sub_auto,
          ggplot2::aes(x = x_badge, y = y_badge, label = badge),
          hjust = 1.05, vjust = -0.35, size = 2.6, fontface = "bold",
          fill = "#2C3E50", color = "white", linewidth = 0, inherit.aes = FALSE
        ) +
        ggplot2::facet_grid(model ~ sex) +
        ggplot2::scale_color_manual(values = model_colors, guide = "none") +
        ggplot2::scale_shape_manual(
          values = c("FALSE" = 16, "TRUE" = 1),
          labels = c("FALSE" = "Fitted Abridged", "TRUE" = "Excluded Open (85+)")
        ) +
        ggplot2::labs(
          title = paste("Model Comparison on HMD Series:", ser),
          subtitle = paste(
            "Shaded panel = Auto-selected model | Colored = Modeled | Dashed = True 1x1 HMD | Dotted = Standard\n",
            "50+ mono = non-decreasing mortality check for ages 50+ (FAIL disqualifies model in auto selection)"
          ),
          x = "Age", y = "log(mx)", shape = NULL
        ) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
          legend.position = "bottom",
          plot.title = ggplot2::element_text(face = "bold"),
          plot.subtitle = ggplot2::element_text(size = 9.5, color = "grey30"),
          plot.margin = ggplot2::margin(10, 12, 10, 12)
        )
      
      print(p_ser)
    }
    
    # Residual overlay page: bold line for auto-selected model, dimmed for others
    res_dt <- merge(
      mod_comp[age <= 90L & mx_s > 0 & mx_true > 0],
      auto_map,
      by = c("country", "year", "sex"),
      all.x = TRUE
    )
    res_dt[, `:=`(
      log_resid = log(mx_s) - log(mx_true),
      is_auto   = (as.character(model) == auto_model)
    )]
    auto_resid_lbl <- add_series(auto_map)[, .(
      series, sex,
      label = paste("Auto:", auto_model)
    )]
    
    p_resid <- ggplot2::ggplot(res_dt, ggplot2::aes(x = age, y = log_resid, color = model)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      ggplot2::geom_vline(xintercept = 50, linetype = "dotted", color = "grey55") +
      ggplot2::geom_line(
        data = res_dt[is_auto == FALSE],
        linewidth = 0.55, alpha = 0.45
      ) +
      ggplot2::geom_line(
        data = res_dt[is_auto == TRUE],
        linewidth = 1.2, alpha = 1.0
      ) +
      ggplot2::geom_label(
        data = auto_resid_lbl,
        ggplot2::aes(x = Inf, y = Inf, label = label),
        hjust = 1.04, vjust = 1.2, size = 2.6, fontface = "bold",
        fill = "#FFF7DC", color = "#2C3E50", linewidth = 0.25, inherit.aes = FALSE
      ) +
      ggplot2::facet_grid(series ~ sex, scales = "free_y") +
      ggplot2::scale_color_manual(values = model_colors) +
      ggplot2::labs(
        title = "Log-Mortality Residuals by Model: log(mx_modeled) - log(mx_true)",
        subtitle = "Ages 0-90; thick line = Auto-selected model; faded lines = alternatives; dotted line = age 50 boundary",
        x = "Exact Age", y = "Log-Rate Residual", color = "Model"
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 9.5, color = "grey30"),
        plot.margin = ggplot2::margin(10, 12, 10, 12)
      )
    
    print(p_resid)
    
    # Summary dot-plot page: e0 and e1 reconstruction errors with auto-selected row highlighted
    err_long <- melt(
      err_summary,
      id.vars = c("country", "year", "series", "sex", "model"),
      measure.vars = c("e0_diff", "e1_diff"),
      variable.name = "metric",
      value.name = "error_yrs"
    )
    err_long[, metric := fifelse(metric == "e0_diff", "e0 Error (Years)", "e1 Error (Years)")]
    
    auto_err_band <- add_series(auto_map)
    auto_err_band[, model := factor(auto_model, levels = model_list)]
    auto_err_band[, y_idx := as.numeric(model)]
    
    p_err <- ggplot2::ggplot(err_long, ggplot2::aes(x = error_yrs, y = model, color = model, shape = metric)) +
      ggplot2::geom_rect(
        data = auto_err_band,
        ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = y_idx - 0.42, ymax = y_idx + 0.42),
        fill = "#FFF7DC", color = "#C9A227", linewidth = 0.35, inherit.aes = FALSE
      ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      ggplot2::geom_point(size = 2.7, position = ggplot2::position_dodge(width = 0.35)) +
      ggplot2::facet_grid(series ~ sex, scales = "free_x") +
      ggplot2::scale_color_manual(values = model_colors, guide = "none") +
      ggplot2::scale_shape_manual(values = c("e0 Error (Years)" = 16, "e1 Error (Years)" = 17)) +
      ggplot2::labs(
        title = "Life Expectancy Reconstruction Error (Modeled - True HMD) Across Candidate Models",
        subtitle = "Shaded row indicates the automatically selected model for each series and sex",
        x = "Error in Years (Modeled - True)", y = NULL, shape = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 9.5, color = "grey30"),
        plot.margin = ggplot2::margin(10, 12, 10, 12)
      )
    
    print(p_err)
    grDevices::dev.off()
  }
})