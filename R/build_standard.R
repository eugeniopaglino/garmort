#' Build a Smoothed Reference Mortality Standard
#'
#' Smooths reference mortality rates (e.g., from HMD) over age by group,
#' preserving infant mortality (< 1) without spline boundary distortion,
#' optionally applying C1-blended Kannisto old-age extrapolation, and enforcing
#' non-decreasing mortality past `monotone_age` without degrading younger ages.
#'
#' @param data A `data.table` (or data.frame) containing reference mortality rates.
#' @param age_col Name of the numeric age column (default `"x"`).
#' @param mx_col Name of the mortality rate column (default `"mx"`).
#' @param by Optional character vector of grouping columns (e.g., `"sex"` or `c("year", "sex")`).
#' @param pred_ages Numeric vector of ages to predict on (default `sort(unique(c(0.2, 3, seq(1.5, 111.5, by = 1))))`).
#' @param k Integer spline basis dimension for the GAM on ages 1+ (default 30).
#' @param kannisto Logical. Apply Kannisto extrapolation and blending at high ages? (default TRUE).
#' @param kannisto_fit_ages Numeric length-2 vector for Kannisto fit window (default `c(80, 95)`).
#' @param kannisto_blend_ages Numeric length-2 vector for C1 cubic blending window (default `c(90, 100)`).
#' @param monotone_age Numeric age above which predicted rates must be non-decreasing (default 50).
#' @return A list with:
#'   - `standard`: `data.table` with grouping columns, `x`, `mx_std`, `log_mx_std`.
#'   - `diagnostics`: `data.table` with per-group method used and monotonicity check results.
#' @importFrom data.table as.data.table copy rbindlist setnames
#' @importFrom mgcv gam s
#' @importFrom stats lm predict qlogis plogis isoreg approx coef
#' @export
build_standard <- function(data,
                           age_col = "x",
                           mx_col = "mx",
                           by = NULL,
                           pred_ages = sort(unique(c(0.2, 3, seq(1.5, 111.5, by = 1)))),
                           k = 30L,
                           kannisto = TRUE,
                           kannisto_fit_ages = c(80, 95),
                           kannisto_blend_ages = c(90, 100),
                           monotone_age = 50) {
  dt <- data.table::copy(data.table::as.data.table(data))
  if (!age_col %in% names(dt)) stop("Column `", age_col, "` not found in `data`.")
  if (!mx_col %in% names(dt)) stop("Column `", mx_col, "` not found in `data`.")
  
  dt[, .x := as.numeric(get(age_col))]
  dt[, .log_mx := log(as.numeric(get(mx_col)))]
  dt <- dt[is.finite(.x) & is.finite(.log_mx)]
  
  if (is.null(by) || length(by) == 0L) {
    dt[, .grp_id := 1L]
    grp_keys <- data.table::data.table(.grp_id = 1L)
  } else {
    dt[, .grp_id := .GRP, by = by]
    grp_keys <- unique(dt[, c(".grp_id", by), with = FALSE])
  }
  
  fit_one_std <- function(sub_dt) {
    has_inf <- any(sub_dt$.x < 1) && any(sub_dt$.x >= 1)
    fit_dt <- if (has_inf) sub_dt[.x >= 1] else sub_dt
    
    # Exclude noisy centenarian points past the Kannisto blend ceiling from the GAM fit
    if (isTRUE(kannisto)) {
      upper_fit <- max(kannisto_fit_ages[2], kannisto_blend_ages[2])
      fit_sub <- fit_dt[.x <= upper_fit]
      if (length(unique(fit_sub$.x)) >= 10L) fit_dt <- fit_sub
    }
    
    n_unique <- length(unique(fit_dt$.x))
    k_use <- min(as.integer(k), max(4L, n_unique - 2L))
    method_used <- "gam_tp"
    
    fit <- mgcv::gam(.log_mx ~ s(.x, k = k_use, bs = "tp"),
                     data = fit_dt, method = "REML")
    
    pred_dt <- data.table::data.table(.x = as.numeric(pred_ages))
    pred_dt[, log_mx_smooth := as.numeric(stats::predict(fit, newdata = pred_dt))]
    
    # Preserve observed reference infant mortality (< 1) without spline distortion
    if (has_inf && any(pred_dt$.x < 1)) {
      inf_obs <- sub_dt[.x < 1, .(.log_mx = mean(.log_mx)), by = .x][order(.x)]
      x1_min  <- min(fit_dt$.x)
      y1_min  <- as.numeric(stats::predict(fit, newdata = data.table::data.table(.x = x1_min)))
      inf_idx <- which(pred_dt$.x < 1)
      pred_inf <- stats::approx(
        x = c(inf_obs$.x, x1_min),
        y = c(inf_obs$.log_mx, y1_min),
        xout = pred_dt$.x[inf_idx],
        rule = 2
      )$y
      pred_dt[inf_idx, log_mx_smooth := pred_inf]
    }
    
    # Helper: apply C1-smooth Kannisto extrapolation & blending from a fitted GAM
    apply_kannisto <- function(log_mx_vec, gam_mod) {
      mx_sm <- exp(log_mx_vec)
      if (!isTRUE(kannisto)) return(mx_sm)
      
      k_lo <- kannisto_fit_ages[1]
      k_hi <- kannisto_fit_ages[2]
      if (max(fit_dt$.x) < k_lo + 4) return(mx_sm)
      
      k_eval_hi <- min(k_hi, max(fit_dt$.x))
      k_grid <- seq(k_lo, k_eval_hi, by = 1)
      if (length(k_grid) < 5L) return(mx_sm)
      
      k_log_mx <- as.numeric(stats::predict(gam_mod, newdata = data.table::data.table(.x = k_grid)))
      k_mx_cap <- pmin(pmax(exp(k_log_mx), 1e-6), 0.999)
      mod_k <- stats::lm(stats::qlogis(k_mx_cap) ~ I(k_grid - k_lo))
      
      if (!is.finite(stats::coef(mod_k)[2]) || stats::coef(mod_k)[2] <= 0) {
        return(mx_sm)
      }
      
      hi_idx <- which(pred_dt$.x >= k_lo)
      if (length(hi_idx) == 0L) return(mx_sm)
      
      mx_k <- rep(NA_real_, nrow(pred_dt))
      mx_k[hi_idx] <- stats::plogis(
        stats::coef(mod_k)[1] + stats::coef(mod_k)[2] * (pred_dt$.x[hi_idx] - k_lo)
      )
      
      b1 <- kannisto_blend_ages[1]
      b2 <- kannisto_blend_ages[2]
      t_k <- if (b2 > b1) {
        pmin(1, pmax(0, (pred_dt$.x - b1) / (b2 - b1)))
      } else {
        as.numeric(pred_dt$.x >= b1)
      }
      w_k_vec <- t_k^2 * (3 - 2 * t_k)
      
      mx_out <- mx_sm
      blend_idx <- which(w_k_vec > 0 & w_k_vec < 1)
      full_idx  <- which(w_k_vec == 1)
      if (length(blend_idx) > 0L) {
        mx_out[blend_idx] <- (1 - w_k_vec[blend_idx]) * mx_sm[blend_idx] +
          w_k_vec[blend_idx] * mx_k[blend_idx]
      }
      if (length(full_idx) > 0L) {
        mx_out[full_idx] <- mx_k[full_idx]
      }
      mx_out
    }
    
    mx_final <- apply_kannisto(pred_dt$log_mx_smooth, fit)
    log_mx_final <- log(mx_final)
    
    # Check monotonicity past monotone_age AFTER Kannisto tail replacement
    chk <- check_monotonicity(pred_dt$.x, log_mx_final, min_age = monotone_age)
    
    if (!chk$ok) {
      # Fallback 1: Localized low-k smooth strictly on >= monotone_age (preserves 0-49 intact)
      old_dt <- fit_dt[.x >= (monotone_age - 5)]
      if (length(unique(old_dt$.x)) >= 6L) {
        k_old <- max(4L, min(8L, as.integer(floor(length(unique(old_dt$.x)) / 4))))
        fit_old <- tryCatch(
          mgcv::gam(.log_mx ~ s(.x, k = k_old, bs = "tp"), data = old_dt, method = "REML"),
          error = function(e) NULL
        )
        if (!is.null(fit_old)) {
          log_old_pred <- as.numeric(stats::predict(fit_old, newdata = pred_dt))
          t_m <- pmin(1, pmax(0, (pred_dt$.x - (monotone_age - 5)) / 5))
          w_m <- t_m^2 * (3 - 2 * t_m)
          log_merged <- (1 - w_m) * pred_dt$log_mx_smooth + w_m * log_old_pred
          
          mx_old_final <- apply_kannisto(log_merged, fit_old)
          log_old_final <- log(mx_old_final)
          chk_old <- check_monotonicity(pred_dt$.x, log_old_final, min_age = monotone_age)
          if (chk_old$ok) {
            log_mx_final <- log_old_final
            mx_final <- mx_old_final
            method_used <- "gam_tp_old_smooth"
            chk <- chk_old
          }
        }
      }
    }
    
    if (!chk$ok) {
      # Fallback 2: Isotonic projection strictly on >= monotone_age
      idx_hi <- which(pred_dt$.x >= monotone_age)
      if (length(idx_hi) >= 2L) {
        ord_hi <- idx_hi[order(pred_dt$.x[idx_hi])]
        iso <- stats::isoreg(log_mx_final[ord_hi])
        log_mx_final[ord_hi] <- iso$yf
        mx_final <- exp(log_mx_final)
      }
      method_used <- "gam_tp_isoreg"
    }
    
    pred_dt[, `:=`(mx_std = mx_final, log_mx_std = log_mx_final)]
    final_chk <- check_monotonicity(pred_dt$.x, pred_dt$log_mx_std, min_age = monotone_age)
    
    list(
      std = pred_dt[, .(x = .x, mx_std, log_mx_std)],
      diag = data.table::data.table(
        method = method_used,
        kannisto = isTRUE(kannisto),
        monotone_ok = final_chk$ok,
        n_violations = final_chk$n_violations,
        max_drop = final_chk$max_drop
      )
    )
  }
  
  std_list <- vector("list", nrow(grp_keys))
  diag_list <- vector("list", nrow(grp_keys))
  
  for (i in seq_len(nrow(grp_keys))) {
    gid <- grp_keys$.grp_id[i]
    res <- fit_one_std(dt[.grp_id == gid])
    if (!is.null(by) && length(by) > 0L) {
      for (col in by) {
        res$std[, (col) := grp_keys[[col]][i]]
        res$diag[, (col) := grp_keys[[col]][i]]
      }
    }
    std_list[[i]] <- res$std
    diag_list[[i]] <- res$diag
  }
  
  std_out <- data.table::rbindlist(std_list, use.names = TRUE)
  diag_out <- data.table::rbindlist(diag_list, use.names = TRUE)
  
  if (!is.null(by) && length(by) > 0L) {
    data.table::setcolorder(std_out, c(by, "x", "mx_std", "log_mx_std"))
    data.table::setcolorder(diag_out, c(by, "method", "kannisto", "monotone_ok", "n_violations", "max_drop"))
  }
  
  list(standard = std_out, diagnostics = diag_out)
}