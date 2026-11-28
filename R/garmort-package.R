#' @keywords internal
"_PACKAGE"

#' @importFrom data.table := .GRP .SD .N
NULL

utils::globalVariables(c(
  ".", ".age_raw", ".grp_id", ".is_open", ".joint_id", ".log_mx", ".use_fit", ".x",
  "Dx", "Ex", "Lx", "Tx", "age_group", "dx", "ex", "forced_model", "i.forced_model",
  "log_mx_smooth", "log_mx_std", "lx", "mx", "mx_cap", "mx_kannisto", "mx_s",
  "mx_smooth", "mx_std", "n", "nLx", "nMx", "nax", "ndx", "npx", "nqx", "w_k", "x",
  "z_inf", "w_1p", "x_1p", "w_young", "x_young", "w_old", "x_old"
))