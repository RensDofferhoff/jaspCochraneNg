# Pure theme-free Vega-Lite v6 plots for `jaspCochraneNg` via `jaspGraphsNg` / `vl_*`.
# All specs: zero hardcoded themes, zero jasp_zoom, clip = TRUE on curves/ribbons/points,
# vl_text() (never vl_t()) for text, lazy data.frames, shared legends across layers.

.cochrane_plot_distribution <- function(values, var_label, bin_width_type = "sturges",
                                        number_of_bins = 30, show_density = FALSE,
                                        show_rug = FALSE, width = 440L, height = 320L) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  if (length(vals) < 3L) return(NULL)

  be <- jaspGraphsNg::jg_histogram_bin_edges(
    vals,
    bin_width_type = bin_width_type,
    manual_bins    = as.integer(round(number_of_bins)),
    use_pretty     = !identical(bin_width_type, "manual")
  )
  jaspGraphsNg::jg_histogram(
    values       = vals,
    breaks       = be$edges,
    x_label      = var_label,
    show_density = isTRUE(show_density),
    show_rug     = isTRUE(show_rug),
    width        = as.integer(width),
    height       = as.integer(height)
  )
}

# ── Classical Forest Plot ─────────────────────────────────────────────────────

.cochrane_plot_classical_forest <- function(study_labels, yi, ci_lo, ci_hi, weights_pct,
                                            is_added, summary_label, summary_est,
                                            summary_lo, summary_hi,
                                            x_label = "Effect Size",
                                            show_labels = TRUE,
                                            width = 520L) {
  k <- length(yi)
  uniq_labels <- make.unique(as.character(study_labels))
  all_labels <- c(uniq_labels, summary_label)

  # Study point sizes scaled by relative weight
  w <- as.numeric(weights_pct)
  w[!is.finite(w)] <- 1.0
  w_rng <- max(w) - min(w)
  pt_sizes <- if (w_rng <= 1e-12) {
    rep(70.0, k)
  } else {
    35.0 + 95.0 * (w - min(w)) / w_rng
  }

  ci_txt_study <- sprintf("%.2f [%.2f, %.2f]", yi, ci_lo, ci_hi)
  ci_txt_sum   <- sprintf("%.2f [%.2f, %.2f]", summary_est, summary_lo, summary_hi)

  has_added <- any(isTRUE(is_added) | (!is.na(is_added) & as.logical(is_added)))
  grp_study <- if (has_added) {
    ifelse(as.logical(is_added), "User-added", "Cochrane")
  } else {
    rep("Study", k)
  }

  study_df <- data.frame(
    row_label = uniq_labels,
    estimate  = as.numeric(yi),
    ci_lo     = as.numeric(ci_lo),
    ci_hi     = as.numeric(ci_hi),
    pt_size   = as.numeric(pt_sizes),
    ci_text   = ci_txt_study,
    group     = grp_study,
    stringsAsFactors = FALSE
  )

  sum_df <- data.frame(
    row_label = summary_label,
    estimate  = as.numeric(summary_est),
    ci_lo     = as.numeric(summary_lo),
    ci_hi     = as.numeric(summary_hi),
    ci_text   = ci_txt_sum,
    group     = "Model",
    stringsAsFactors = FALSE
  )

  all_ci_df <- data.frame(
    row_label = all_labels,
    ci_text   = c(ci_txt_study, ci_txt_sum),
    stringsAsFactors = FALSE
  )

  x_vals <- c(ci_lo, ci_hi, summary_lo, summary_hi, 0.0)
  x_vals <- x_vals[is.finite(x_vals)]
  x_rng <- range(x_vals)
  pad <- max(0.15 * (x_rng[2L] - x_rng[1L]), 0.1)
  x_dom <- c(x_rng[1L] - pad, x_rng[2L] + pad)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)

  y_axis <- if (isTRUE(show_labels)) {
    jaspGraphsNg::vl_axis(title = NULL, labelLimit = 240L)
  } else {
    jaspGraphsNg::vl_axis(title = NULL, labels = FALSE, ticks = FALSE)
  }
  y_enc <- jaspGraphsNg::vl_n("row_label", title = NULL, sort = all_labels, axis = y_axis)

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))

  tt_study <- list(
    jaspGraphsNg::vl_tooltip("row_label:N", title = "Study"),
    jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CI"),
    jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CI")
  )
  tt_sum <- list(
    jaspGraphsNg::vl_tooltip("row_label:N", title = "Summary"),
    jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CI"),
    jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CI")
  )

  if (has_added) {
    grp_order <- c("Cochrane", "User-added", "Model")
    col_enc <- jaspGraphsNg::vl_n("group", title = "Source", sort = grp_order,
                                  legend = jaspGraphsNg::vl_legend(title = "Source"))
    study_err <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y     = y_enc,
        x     = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2    = jaspGraphsNg::vl_field("ci_hi"),
        color = col_enc
      )
    study_pts <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(shape = "square", filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        size    = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL),
        color   = col_enc,
        tooltip = tt_study
      )
    sum_err <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y     = y_enc,
        x     = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2    = jaspGraphsNg::vl_field("ci_hi"),
        color = col_enc
      )
    sum_pts <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        color   = col_enc,
        tooltip = tt_sum
      )
    main_panel <- jaspGraphsNg::vl_layer(zero_rule, study_err, study_pts, sum_err, sum_pts) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  } else {
    study_err <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y  = y_enc,
        x  = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2 = jaspGraphsNg::vl_field("ci_hi")
      )
    study_pts <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(shape = "square", filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        size    = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL),
        tooltip = tt_study
      )
    sum_err <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y  = y_enc,
        x  = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2 = jaspGraphsNg::vl_field("ci_hi")
      )
    sum_pts <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        tooltip = tt_sum
      )
    main_panel <- jaspGraphsNg::vl_layer(zero_rule, study_err, study_pts, sum_err, sum_pts)
  }

  eff_h <- max(220L, min(900L, 26L * (k + 1L) + 60L))
  if (!isTRUE(show_labels)) {
    return(main_panel |> jaspGraphsNg::vl_properties(width = as.integer(width), height = eff_h))
  }

  main_w <- max(260L, as.integer(width) - 140L)
  main_panel <- main_panel |> jaspGraphsNg::vl_properties(width = main_w, height = eff_h)

  text_panel <- jaspGraphsNg::vl_chart(all_ci_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 10.5) |>
    jaspGraphsNg::vl_encode(
      y    = jaspGraphsNg::vl_n("row_label", sort = all_labels, axis = NULL),
      x    = jaspGraphsNg::vl_value(4),
      text = jaspGraphsNg::vl_text("ci_text")
    ) |>
    jaspGraphsNg::vl_properties(width = 135L, height = eff_h)

  jaspGraphsNg::vl_hconcat(main_panel, text_panel, spacing = 6L)
}

# ── Classical Funnel Plot (including Trim-Fill imputed studies) ───────────────

.cochrane_plot_funnel <- function(yi, sei, study_labels, refline, ci_level = 0.95,
                                  is_imputed = NULL, x_label = "Effect Size",
                                  width = 460L, height = 360L) {
  ok <- is.finite(yi) & is.finite(sei) & sei >= 0
  yi <- as.numeric(yi[ok])
  sei <- as.numeric(sei[ok])
  labs <- as.character(study_labels[ok])
  imp <- if (!is.null(is_imputed)) as.logical(is_imputed[ok]) else rep(FALSE, length(yi))

  alpha <- if (ci_level > 1.0) (100.0 - ci_level) / 100.0 else (1.0 - ci_level)
  zcrit <- stats::qnorm(alpha / 2.0, lower.tail = FALSE)

  se_max <- max(sei, 1e-4) * 1.08
  se_grid <- seq(0.0, se_max, length.out = 80L)
  ci_left <- refline - zcrit * se_grid
  ci_right <- refline + zcrit * se_grid

  x_all <- c(yi, ci_left, ci_right, refline)
  x_rng <- range(x_all[is.finite(x_all)])
  x_pad <- max(0.08 * (x_rng[2L] - x_rng[1L]), 0.05)
  x_dom <- c(x_rng[1L] - x_pad, x_rng[2L] + x_pad)

  x_scale <- jaspGraphsNg::vl_scale(domain = x_dom, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, se_max), reverse = TRUE)

  cone_df <- data.frame(
    se    = se_grid,
    ci_lo = ci_left,
    ci_hi = ci_right
  )
  edge_df <- data.frame(
    x     = c(ci_left, ci_right),
    se    = c(se_grid, se_grid),
    side  = c(rep("left", length(se_grid)), rep("right", length(se_grid))),
    stringsAsFactors = FALSE
  )

  cone_band <- jaspGraphsNg::vl_chart(cone_df) |>
    jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.12, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y  = jaspGraphsNg::vl_q("se", title = "Standard Error", scale = y_scale),
      x  = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
      x2 = jaspGraphsNg::vl_field("ci_hi")
    )

  cone_edges <- jaspGraphsNg::vl_chart(edge_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x      = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
      y      = jaspGraphsNg::vl_q("se", title = "Standard Error", scale = y_scale),
      detail = jaspGraphsNg::vl_n("side")
    )

  ref_rule <- jaspGraphsNg::vl_chart(data.frame(x = as.numeric(refline))) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.3, opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))

  pt_df <- data.frame(
    x      = yi,
    se     = sei,
    study  = labs,
    status = ifelse(imp, "Imputed (Trim-Fill)", "Observed"),
    stringsAsFactors = FALSE
  )

  has_imp <- any(imp)
  if (has_imp) {
    st_ord <- c("Observed", "Imputed (Trim-Fill)")
    col_enc <- jaspGraphsNg::vl_n("status", title = "Study", sort = st_ord,
                                  legend = jaspGraphsNg::vl_legend(title = "Study"))
    shp_enc <- jaspGraphsNg::vl_n("status", title = "Study", sort = st_ord,
                                  legend = jaspGraphsNg::vl_legend(title = "Study"))
    pts <- jaspGraphsNg::vl_chart(pt_df) |>
      jaspGraphsNg::vl_mark_point(size = 65, filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
        y       = jaspGraphsNg::vl_q("se", title = "Standard Error", scale = y_scale),
        color   = col_enc,
        shape   = shp_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("status:N", title = "Type"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("se:Q", format = ".3f", title = "Standard Error")
        )
      )
    jaspGraphsNg::vl_layer(cone_band, cone_edges, ref_rule, pts) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  } else {
    pts <- jaspGraphsNg::vl_chart(pt_df) |>
      jaspGraphsNg::vl_mark_point(size = 55, filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
        y       = jaspGraphsNg::vl_q("se", title = "Standard Error", scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("se:Q", format = ".3f", title = "Standard Error")
        )
      )
    jaspGraphsNg::vl_layer(cone_band, cone_edges, ref_rule, pts) |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  }
}

# ── Classical Profile Likelihood Plot for tau^2 ───────────────────────────────

.cochrane_plot_profile <- function(tau2_grid, ll_grid, est_tau2, est_ll,
                                   is_reml = TRUE, width = 460L, height = 320L) {
  ok <- is.finite(tau2_grid) & is.finite(ll_grid)
  df <- data.frame(tau2 = as.numeric(tau2_grid[ok]), ll = as.numeric(ll_grid[ok]))
  if (nrow(df) < 2L) return(NULL)

  x_title <- "\u03c4\u00b2 Value"
  y_title <- if (isTRUE(is_reml)) "Restricted Log-Likelihood" else "Log-Likelihood"
  x_scale <- jaspGraphsNg::vl_scale(zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

  line_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("tau2", title = x_title, scale = x_scale),
      y = jaspGraphsNg::vl_q("ll", title = y_title, scale = y_scale)
    )
  pts_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("tau2", title = x_title, scale = x_scale),
      y       = jaspGraphsNg::vl_q("ll", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("tau2:Q", format = ".4f", title = x_title),
        jaspGraphsNg::vl_tooltip("ll:Q", format = ".4f", title = y_title)
      )
    )
  layers <- list(line_l, pts_l)
  if (is.finite(est_tau2)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = as.numeric(est_tau2))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale))
  }
  if (is.finite(est_ll)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(est_ll))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))
  }
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Classical Radial (Galbraith) Diagnostic Plot ──────────────────────────────

.cochrane_plot_radial <- function(yi, vi, study_labels, beta, tau2, ci_level = 0.95,
                                  is_fe = FALSE, width = 460L, height = 340L) {
  denom <- sqrt(as.numeric(vi) + if (isTRUE(is_fe)) 0.0 else max(0.0, as.numeric(tau2)))
  ok <- is.finite(yi) & is.finite(denom) & denom > 0
  if (sum(ok) < 2L) return(NULL)

  xi <- 1.0 / denom[ok]
  zi <- as.numeric(yi[ok]) / denom[ok]
  labs <- as.character(study_labels[ok])

  alpha <- if (ci_level > 1.0) (100.0 - ci_level) / 100.0 else (1.0 - ci_level)
  zcrit <- stats::qnorm(alpha / 2.0, lower.tail = FALSE)
  x_max <- max(xi) * 1.12
  x_grid <- seq(0.0, x_max, length.out = 50L)

  band_df <- data.frame(
    x  = x_grid,
    lo = -zcrit + beta * x_grid,
    hi =  zcrit + beta * x_grid,
    y  =  beta * x_grid
  )
  pt_df <- data.frame(x = xi, y = zi, study = labs, stringsAsFactors = FALSE)

  x_title <- if (isTRUE(is_fe)) "1 / \u221a(v\u1d62)" else "1 / \u221a(v\u1d62 + \u03c4\u00b2)"
  y_title <- if (isTRUE(is_fe)) "y\u1d62 / \u221a(v\u1d62)" else "y\u1d62 / \u221a(v\u1d62 + \u03c4\u00b2)"

  band_l <- jaspGraphsNg::vl_chart(band_df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("x", title = x_title),
      y  = jaspGraphsNg::vl_q("lo", title = y_title),
      y2 = jaspGraphsNg::vl_field("hi")
    )
  reg_l <- jaspGraphsNg::vl_chart(band_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_title),
      y = jaspGraphsNg::vl_q("y", title = y_title)
    )
  pts_l <- jaspGraphsNg::vl_chart(pt_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x", title = x_title),
      y       = jaspGraphsNg::vl_q("y", title = y_title),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_title),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = y_title)
      )
    )

  jaspGraphsNg::vl_layer(band_l, reg_l, pts_l) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Classical Standardized Residuals by Study Plot ────────────────────────────

.cochrane_plot_stand_resid <- function(z_resid, study_labels, width = 460L, height = 320L) {
  ok <- is.finite(z_resid)
  if (!any(ok)) return(NULL)
  z <- as.numeric(z_resid[ok])
  labs <- make.unique(as.character(study_labels[ok]))
  idx <- seq_along(z)
  df <- data.frame(study_idx = idx, study = labs, resid = z, stringsAsFactors = FALSE)

  hlines <- stats::qnorm(c(0.025, 0.5, 0.975))
  y_rng <- range(c(z, hlines))
  y_pad <- max(0.1 * (y_rng[2L] - y_rng[1L]), 0.2)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_rng[1L] - y_pad, y_rng[2L] + y_pad), zero = FALSE)

  ref_ci <- jaspGraphsNg::vl_chart(data.frame(y = hlines[c(1L, 3L)])) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.6, strokeWidth = 1.1, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = "Standardized Residual", scale = y_scale))
  ref_zero <- jaspGraphsNg::vl_chart(data.frame(y = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(6, 4), opacity = 0.7, strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = "Standardized Residual", scale = y_scale))
  line_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("study_idx", title = "Study", axis = jaspGraphsNg::vl_axis(tickMinStep = 1L)),
      y = jaspGraphsNg::vl_q("resid", title = "Standardized Residual", scale = y_scale)
    )
  pts_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("study_idx", title = "Study", axis = jaspGraphsNg::vl_axis(tickMinStep = 1L)),
      y       = jaspGraphsNg::vl_q("resid", title = "Standardized Residual", scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
        jaspGraphsNg::vl_tooltip("resid:Q", format = ".3f", title = "Standardized Residual")
      )
    )

  jaspGraphsNg::vl_layer(ref_ci, ref_zero, line_l, pts_l) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Bayesian Prior Density Plot ───────────────────────────────────────────────

.cochrane_plot_bma_prior <- function(x, density, parameter_label, zero_line = TRUE,
                                     width = 440L, height = 300L) {
  ok <- is.finite(x) & is.finite(density)
  x <- as.numeric(x[ok])
  d <- as.numeric(density[ok])
  if (length(x) < 2L) return(NULL)
  jaspGraphsNg::jg_marginal_posterior(
    x               = x,
    density         = d,
    zero_line       = isTRUE(zero_line),
    parameter_label = parameter_label,
    y_label         = "Density",
    width           = as.integer(width),
    height          = as.integer(height)
  )
}

# ── Bayesian Prior and Posterior Plot (with optional Fixed+Random & 95% CrI) ─

.cochrane_plot_bma_prior_posterior <- function(curves_df,
                                               curve_order,
                                               parameter_label,
                                               shade_df = NULL,
                                               show_additional_info = FALSE,
                                               bf10 = NULL,
                                               log_bf10 = NULL,
                                               bf_type = "BF10",
                                               mean_est = NULL,
                                               ci_lower = NULL,
                                               ci_upper = NULL,
                                               bf_label_override = NULL,
                                               width = 480L,
                                               height = 320L) {
  x_rng <- range(curves_df$x[is.finite(curves_df$x)])
  y_max <- max(curves_df$density[is.finite(curves_df$density)], 1e-6)
  x_scale <- jaspGraphsNg::vl_scale(domain = x_rng, zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_max * 1.12), zero = TRUE)

  dash_range <- lapply(curve_order, function(nm) {
    if (grepl("^Prior", nm)) I(list(6, 4)) else I(list(1, 0))
  })
  col_enc <- jaspGraphsNg::vl_n(
    "curve", title = NULL, sort = curve_order,
    legend = jaspGraphsNg::vl_legend(title = NULL, orient = "top")
  )
  dash_enc <- jaspGraphsNg::vl_n(
    "curve", title = NULL, sort = curve_order,
    scale  = jaspGraphsNg::vl_scale(domain = curve_order, range = I(dash_range)),
    legend = jaspGraphsNg::vl_legend(title = NULL, orient = "top")
  )

  layers <- list()
  if (!is.null(shade_df) && is.data.frame(shade_df) && nrow(shade_df) >= 2L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(shade_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label, scale = x_scale),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale)
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(curves_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x          = jaspGraphsNg::vl_q("x", title = parameter_label, scale = x_scale),
      y          = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      color      = col_enc,
      strokeDash = dash_enc,
      tooltip    = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Model"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = parameter_label),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    )

  main_chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared", strokeDash = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared", strokeDash = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  if (!isTRUE(show_additional_info) || is.null(bf10)) {
    return(main_chart)
  }

  bf_sym <- bf_label_override %||% jaspGraphsNg::jg_bf_symbol(bf_type, "two-sided")
  bf_txt <- jaspGraphsNg::jg_format_bf_text(bf10, bf_type, log_bf10 = log_bf10)
  lines_txt <- sprintf("%s = %s", bf_sym, bf_txt)
  if (!is.null(mean_est) && is.finite(mean_est) && !is.null(ci_lower) && !is.null(ci_upper) &&
      is.finite(ci_lower) && is.finite(ci_upper)) {
    lines_txt <- c(lines_txt, sprintf("Mean = %.3f, 95%% CrI: [%.3f, %.3f]", mean_est, ci_lower, ci_upper))
  }

  text_df <- data.frame(
    line = lines_txt,
    row  = seq.int(0L, length.out = length(lines_txt)),
    stringsAsFactors = FALSE
  )
  summary_txt <- jaspGraphsNg::vl_chart(text_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 11) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_value(6),
      y    = jaspGraphsNg::vl_o("row", axis = NULL),
      text = jaspGraphsNg::vl_text("line")
    ) |>
    jaspGraphsNg::vl_properties(width = max(180L, as.integer(width) - 180L), height = max(56L, length(lines_txt) * 20L))

  pizza <- jaspGraphsNg::jg_bf_pizza(bf10, hypothesis = "two-sided", size = 72L)
  header <- jaspGraphsNg::vl_hconcat(summary_txt, pizza, spacing = 10L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent")

  jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent", strokeDash = "independent")
}

# ── Bayesian Forest Plot (Observed / Estimated / Both + Model Diamonds) ──────

.cochrane_plot_bma_forest <- function(study_labels, obs_es, obs_lo, obs_hi, obs_w,
                                      est_es = NULL, est_lo = NULL, est_hi = NULL, est_w = NULL,
                                      is_added = NULL,
                                      diamond_labels, diamond_es, diamond_lo, diamond_hi,
                                      effect_mode = c("observed", "estimated", "both"),
                                      x_label = "Effect size \u03bc",
                                      show_labels = TRUE,
                                      width = 540L) {
  effect_mode <- match.arg(effect_mode)
  k <- length(obs_es)
  uniq_labels <- make.unique(as.character(study_labels))
  all_labels <- c(uniq_labels, as.character(diamond_labels))

  scale_wt <- function(w) {
    w <- as.numeric(w)
    w[!is.finite(w)] <- 1.0
    r <- max(w) - min(w)
    if (r <= 1e-12) rep(65.0, length(w)) else 35.0 + 90.0 * (w - min(w)) / r
  }

  sum_df <- data.frame(
    row_label = as.character(diamond_labels),
    estimate  = as.numeric(diamond_es),
    ci_lo     = as.numeric(diamond_lo),
    ci_hi     = as.numeric(diamond_hi),
    series    = rep("Model", length(diamond_labels)),
    ci_text   = sprintf("%.2f [%.2f, %.2f]", diamond_es, diamond_lo, diamond_hi),
    stringsAsFactors = FALSE
  )

  if (identical(effect_mode, "both") && !is.null(est_es)) {
    # Dual-series forest plot: Observed and Estimated per study + Model diamonds
    df_obs <- data.frame(
      row_label = uniq_labels,
      estimate  = as.numeric(obs_es),
      ci_lo     = as.numeric(obs_lo),
      ci_hi     = as.numeric(obs_hi),
      pt_size   = scale_wt(obs_w),
      series    = rep("Observed", k),
      stringsAsFactors = FALSE
    )
    df_est <- data.frame(
      row_label = uniq_labels,
      estimate  = as.numeric(est_es),
      ci_lo     = as.numeric(est_lo),
      ci_hi     = as.numeric(est_hi),
      pt_size   = scale_wt(est_w),
      series    = rep("Estimated", k),
      stringsAsFactors = FALSE
    )
    study_df <- rbind(df_obs, df_est)
    series_ord <- c("Observed", "Estimated", "Model")

    x_vals <- c(obs_lo, obs_hi, est_lo, est_hi, diamond_lo, diamond_hi, 0.0)
    x_vals <- x_vals[is.finite(x_vals)]
    x_rng <- range(x_vals)
    pad <- max(0.15 * (x_rng[2L] - x_rng[1L]), 0.1)
    x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - pad, x_rng[2L] + pad), zero = FALSE)

    y_axis <- if (isTRUE(show_labels)) {
      jaspGraphsNg::vl_axis(title = NULL, labelLimit = 240L)
    } else {
      jaspGraphsNg::vl_axis(title = NULL, labels = FALSE, ticks = FALSE)
    }
    y_enc <- jaspGraphsNg::vl_n("row_label", title = NULL, sort = all_labels, axis = y_axis)
    col_enc <- jaspGraphsNg::vl_n("series", title = "Estimate", sort = series_ord,
                                  legend = jaspGraphsNg::vl_legend(title = "Estimate", orient = "top"))

    zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))

    err_study <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        yOffset = jaspGraphsNg::vl_n("series", sort = c("Observed", "Estimated")),
        x       = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2      = jaspGraphsNg::vl_field("ci_hi"),
        color   = col_enc
      )
    pts_study <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        yOffset = jaspGraphsNg::vl_n("series", sort = c("Observed", "Estimated")),
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        size    = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL),
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("series:N", title = "Type"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper")
        )
      )
    err_sum <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y     = y_enc,
        x     = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
        x2    = jaspGraphsNg::vl_field("ci_hi"),
        color = col_enc
      )
    pts_sum <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc,
        x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        color   = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Model"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CrI"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CrI")
        )
      )

    eff_h <- max(260L, min(960L, 34L * (k + length(diamond_labels)) + 60L))
    main_panel <- jaspGraphsNg::vl_layer(zero_rule, err_study, pts_study, err_sum, pts_sum) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")

    if (!isTRUE(show_labels)) {
      return(main_panel |> jaspGraphsNg::vl_properties(width = as.integer(width), height = eff_h))
    }

    all_ci_df <- data.frame(
      row_label = all_labels,
      ci_text   = c(
        sprintf("%.2f [%.2f, %.2f] / %.2f [%.2f, %.2f]", obs_es, obs_lo, obs_hi, est_es, est_lo, est_hi),
        sum_df$ci_text
      ),
      stringsAsFactors = FALSE
    )
    main_panel <- main_panel |> jaspGraphsNg::vl_properties(width = max(260L, as.integer(width) - 180L), height = eff_h)
    text_panel <- jaspGraphsNg::vl_chart(all_ci_df) |>
      jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 9.5) |>
      jaspGraphsNg::vl_encode(
        y    = jaspGraphsNg::vl_n("row_label", sort = all_labels, axis = NULL),
        x    = jaspGraphsNg::vl_value(4),
        text = jaspGraphsNg::vl_text("ci_text")
      ) |>
      jaspGraphsNg::vl_properties(width = 175L, height = eff_h)
    return(jaspGraphsNg::vl_hconcat(main_panel, text_panel, spacing = 6L))
  }

  # Single-series forest plot ("observed" or "estimated")
  use_est <- identical(effect_mode, "estimated") && !is.null(est_es)
  s_es <- if (use_est) est_es else obs_es
  s_lo <- if (use_est) est_lo else obs_lo
  s_hi <- if (use_est) est_hi else obs_hi
  s_w  <- if (use_est) est_w  else obs_w
  pt_shape <- if (use_est) "circle" else "square"

  has_added <- !is.null(is_added) && any(!is.na(is_added) & as.logical(is_added))
  study_df <- data.frame(
    row_label = uniq_labels,
    estimate  = as.numeric(s_es),
    ci_lo     = as.numeric(s_lo),
    ci_hi     = as.numeric(s_hi),
    pt_size   = scale_wt(s_w),
    series    = if (has_added) ifelse(as.logical(is_added), "User-added", "Cochrane") else rep("Study", k),
    ci_text   = sprintf("%.2f [%.2f, %.2f]", s_es, s_lo, s_hi),
    stringsAsFactors = FALSE
  )

  x_vals <- c(s_lo, s_hi, diamond_lo, diamond_hi, 0.0)
  x_vals <- x_vals[is.finite(x_vals)]
  x_rng <- range(x_vals)
  pad <- max(0.15 * (x_rng[2L] - x_rng[1L]), 0.1)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - pad, x_rng[2L] + pad), zero = FALSE)

  y_axis <- if (isTRUE(show_labels)) {
    jaspGraphsNg::vl_axis(title = NULL, labelLimit = 240L)
  } else {
    jaspGraphsNg::vl_axis(title = NULL, labels = FALSE, ticks = FALSE)
  }
  y_enc <- jaspGraphsNg::vl_n("row_label", title = NULL, sort = all_labels, axis = y_axis)

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))

  if (has_added) {
    series_ord <- c("Cochrane", "User-added", "Model")
    col_enc <- jaspGraphsNg::vl_n("series", title = "Source", sort = series_ord,
                                  legend = jaspGraphsNg::vl_legend(title = "Source", orient = "top"))
    err_s <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
                              x2 = jaspGraphsNg::vl_field("ci_hi"), color = col_enc)
    pts_s <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(shape = pt_shape, filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        size = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL), color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper")
        )
      )
    err_d <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
                              x2 = jaspGraphsNg::vl_field("ci_hi"), color = col_enc)
    pts_d <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale), color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Model"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CrI"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CrI")
        )
      )
    main_panel <- jaspGraphsNg::vl_layer(zero_rule, err_s, pts_s, err_d, pts_d) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  } else {
    err_s <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
                              x2 = jaspGraphsNg::vl_field("ci_hi"))
    pts_s <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(shape = pt_shape, filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        size = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Study"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper")
        )
      )
    err_d <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
                              x2 = jaspGraphsNg::vl_field("ci_hi"))
    pts_d <- jaspGraphsNg::vl_chart(sum_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("row_label:N", title = "Model"),
          jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CrI"),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CrI")
        )
      )
    main_panel <- jaspGraphsNg::vl_layer(zero_rule, err_s, pts_s, err_d, pts_d)
  }

  eff_h <- max(220L, min(900L, 26L * (k + length(diamond_labels)) + 60L))
  if (!isTRUE(show_labels)) {
    return(main_panel |> jaspGraphsNg::vl_properties(width = as.integer(width), height = eff_h))
  }

  all_ci_df <- data.frame(
    row_label = all_labels,
    ci_text   = c(study_df$ci_text, sum_df$ci_text),
    stringsAsFactors = FALSE
  )
  main_panel <- main_panel |> jaspGraphsNg::vl_properties(width = max(260L, as.integer(width) - 140L), height = eff_h)
  text_panel <- jaspGraphsNg::vl_chart(all_ci_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 10.5) |>
    jaspGraphsNg::vl_encode(
      y    = jaspGraphsNg::vl_n("row_label", sort = all_labels, axis = NULL),
      x    = jaspGraphsNg::vl_value(4),
      text = jaspGraphsNg::vl_text("ci_text")
    ) |>
    jaspGraphsNg::vl_properties(width = 135L, height = eff_h)

  jaspGraphsNg::vl_hconcat(main_panel, text_panel, spacing = 6L)
}

# ── Bayesian Cumulative Forest Plot ───────────────────────────────────────────

.cochrane_plot_bma_cum_forest <- function(step_labels, mean_vals, ci_lo, ci_hi,
                                          x_label = "Overall effect size \u03bc",
                                          width = 520L) {
  uniq_labels <- make.unique(as.character(step_labels))
  df <- data.frame(
    row_label = uniq_labels,
    estimate  = as.numeric(mean_vals),
    ci_lo     = as.numeric(ci_lo),
    ci_hi     = as.numeric(ci_hi),
    ci_text   = sprintf("%.2f [%.2f, %.2f]", mean_vals, ci_lo, ci_hi),
    stringsAsFactors = FALSE
  )

  x_vals <- c(ci_lo, ci_hi, mean_vals, 0.0)
  x_vals <- x_vals[is.finite(x_vals)]
  x_rng <- range(x_vals)
  pad <- max(0.15 * (x_rng[2L] - x_rng[1L]), 0.1)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - pad, x_rng[2L] + pad), zero = FALSE)
  y_enc <- jaspGraphsNg::vl_n("row_label", title = NULL, sort = uniq_labels,
                              axis = jaspGraphsNg::vl_axis(title = NULL, labelLimit = 240L))

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))
  err_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y  = y_enc,
      x  = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
      x2 = jaspGraphsNg::vl_field("ci_hi")
    )
  pts_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y       = y_enc,
      x       = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("row_label:N", title = "Step"),
        jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = "Mean"),
        jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CrI"),
        jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CrI")
      )
    )

  eff_h <- max(220L, min(860L, 28L * nrow(df) + 60L))
  main_panel <- jaspGraphsNg::vl_layer(zero_rule, err_l, pts_l) |>
    jaspGraphsNg::vl_properties(width = max(260L, as.integer(width) - 140L), height = eff_h)

  text_panel <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 10.5) |>
    jaspGraphsNg::vl_encode(
      y    = jaspGraphsNg::vl_n("row_label", sort = uniq_labels, axis = NULL),
      x    = jaspGraphsNg::vl_value(4),
      text = jaspGraphsNg::vl_text("ci_text")
    ) |>
    jaspGraphsNg::vl_properties(width = 135L, height = eff_h)

  jaspGraphsNg::vl_hconcat(main_panel, text_panel, spacing = 6L)
}

# ── Bayesian Sequential Posterior Model Probabilities Plot ────────────────────

.cochrane_plot_bma_seq_pmp <- function(n_studies_vec, prob_matrix, model_labels,
                                       width = 500L, height = 340L) {
  n_pts <- length(n_studies_vec)
  n_mod <- length(model_labels)
  parts <- lapply(seq_len(n_mod), function(j) {
    data.frame(
      studies = as.integer(n_studies_vec),
      prob    = as.numeric(prob_matrix[, j]),
      model   = rep(model_labels[j], n_pts),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, parts)

  x_enc <- jaspGraphsNg::vl_q("studies", title = "Studies", axis = jaspGraphsNg::vl_axis(tickMinStep = 1L))
  y_enc <- jaspGraphsNg::vl_q("prob", title = "Posterior model probability",
                              scale = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0)))
  col_enc <- jaspGraphsNg::vl_n("model", title = "Model", sort = model_labels,
                                legend = jaspGraphsNg::vl_legend(title = "Model", orient = "top"))
  dash_enc <- jaspGraphsNg::vl_n("model", title = "Model", sort = model_labels,
                                 legend = jaspGraphsNg::vl_legend(title = "Model", orient = "top"))

  tt <- list(
    jaspGraphsNg::vl_tooltip("model:N", title = "Model"),
    jaspGraphsNg::vl_tooltip("studies:Q", title = "Studies"),
    jaspGraphsNg::vl_tooltip("prob:Q", format = ".3f", title = "Probability")
  )

  ref_df <- data.frame(y = c(0.25, 0.5, 0.75))
  ref_l <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), opacity = 0.35, strokeWidth = 1.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = "Posterior model probability",
                                                   scale = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))))

  line_l <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x          = x_enc,
      y          = y_enc,
      color      = col_enc,
      strokeDash = dash_enc,
      tooltip    = tt
    )

  layers <- list(ref_l, line_l)
  if (n_pts < 40L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, tooltip = tt)
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared", strokeDash = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared", strokeDash = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
