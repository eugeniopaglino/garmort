# garmort 0.3.0

## Modeling & Architecture
* **Continuous infant-to-child bridge (`decouple_infant = TRUE`, `infant_sp = 2`):** Replaces the discontinuous age-1 step indicator with a continuous linear bridge from the infant midpoint (`x0_anchor`) to the first observed `1+` midpoint (`x1_anchor`), while clamping the `1+` smooth at `x1_anchor`. Eliminates age-1 step discontinuities and backward spline extrapolation in sparse strata while shrinking zero/low infant counts smoothly toward early childhood.
* **Removed `garm_monotonic` and `scam` dependency:** Unifies automatic model selection under a single comparable `mgcv::nb()` BIC ladder (`garm_two_regime`, `garm_flexible`, `gam_kannisto`, `garm_joint`, and `brass`), removing `quasipoisson` fallback logic and `scam`-specific simulation transformations.

## Diagnostics & Maintenance
* Improved `hmd_model_comparison.pdf` in the HMD test suite with highlighted auto-selected panels, monotonicity violation counts, and zero `ggplot2` warnings.
* Declared `Depends: R (>= 3.5.0)` in `DESCRIPTION` for version-3 `.rds` test fixtures.

# garmort 0.2.0

## New Features
* **Infant boundary decoupling (`decouple_infant = TRUE`):** Separates the `< 1` infant interval using a ridge-penalized random effect (`s(z_inf, bs = "re", sp = 2)`) paired with a point-constrained `1+` smooth (`pc = monotone_age`), preventing infant-to-child boundary curvature from rippling into ages `1–35` while shrinking sparse/zero infant counts (`D_0 = 0`) cleanly toward the relational standard.
* **Two-regime smoothing (`garm_two_regime`):** Adds a continuous two-regime candidate model splitting ages `1–49` and `50+` at `monotone_age` (`pc = 50`, with `k_old <= 4`), preventing working-age mortality shocks from inducing counter-oscillations at older ages.
* **Dynamic basis dimension (`dof`) cap:** Lowers the default `dof` to `7L` and caps the effective basis dimension at `max(4L, floor(0.45 * n_bins))` to prevent spline ringing on abridged schedules.
* **Progress reporting (`progress = TRUE`):** Adds built-in console progress bars (and optional `progressr` support for `workers > 1`) to `fit_mortality_models()`, `predict_mortality_rates()`, and `sim_life_table()`.

## Bug Fixes & Stability
* Evaluates all negative binomial (`mgcv::nb()`) candidate models on comparable BIC before falling back to shape-restricted `scam` models.
* Bounds extreme `scam` log-parameter simulation draws on the unconstrained scale and guards `sim_life_table()` against 1-ULP IEEE-754 rounding inversions on zero-variance Kannisto tail draws (notably on Apple Silicon macOS).
* Expanded HMD reconstruction test suite with `USA 2020` and multi-model comparison diagnostic PDFs (`hmd_model_comparison.pdf`).

# garmort 0.1.0

* Initial release with `build_standard()`, `fit_mortality_models()`, `predict_mortality_rates()`, `lt_single()`, `lt_abridged()`, `sim_life_table()`, `compute_age_intervals()`, `solve_ax_exponential()`, and `plot_mortality_fit()`.