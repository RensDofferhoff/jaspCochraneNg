# Pure theme-free Vega-Lite v6 plots for `jaspCochraneNg` via `jaspGraphsNg`.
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

.cochrane_emit_distribution_plots <- function(target_report, df, opts, outcome_kind, pfx) {
  es_label <- .cochrane_plot_var_label("effectSize", outcome_kind, opts$analyze_as)
  items <- list(
    list(enabled = isTRUE(opts$plot_effect_sizes), vals = df$effectSize,
         id = "effect_size_plot", err_id = "effect_size_plot_err", label = es_label),
    list(enabled = isTRUE(opts$plot_sample_sizes), vals = df$sampleSize,
         id = "sample_size_plot", err_id = "sample_size_plot_err", label = "Sample Size")
  )
  for (it in items) {
    if (!it$enabled) next
    vals <- it$vals[is.finite(it$vals)]
    if (length(vals) < 3L) {
      target_report$callout(
        id = pfx(it$err_id), title = it$label,
        content = "Plotting not possible: Number of observations is < 3.",
        level = "warning"
      )
    } else {
      spec <- .cochrane_plot_distribution(
        values = vals, var_label = it$label, bin_width_type = opts$bin_width_type,
        number_of_bins = opts$number_of_bins, show_density = opts$dist_plot_density,
        show_rug = opts$dist_plot_rug, width = opts$plot_width, height = opts$plot_height
      )
      target_report$plot(pfx(it$id), it$label, spec, width = opts$plot_width, height = opts$plot_height)
    }
  }
  invisible(NULL)
}

# ── Classical & Single-Summary Forest Plot (via jaspGraphsNg::jg_forest_plot) ─

.cochrane_plot_classical_forest <- function(study_labels, yi, ci_lo, ci_hi, weights_pct,
                                            is_added, summary_label, summary_est,
                                            summary_lo, summary_hi,
                                            x_label = "Effect Size",
                                            show_labels = TRUE,
                                            group_labels = c("Cochrane", "User-added"),
                                            width = 520L) {
  k <- length(yi)
  all_uniq <- make.unique(c(as.character(study_labels), as.character(summary_label)[1L]))
  uniq_labels <- all_uniq[seq_len(k)]
  sum_lbl <- all_uniq[k + 1L]

  added_mask <- if (!is.null(is_added)) !is.na(is_added) & as.logical(is_added) else rep(FALSE, k)
  grp_vec <- if (any(added_mask)) ifelse(added_mask, group_labels[2L], group_labels[1L]) else NULL

  pooled_obj <- if (all(is.finite(c(summary_est, summary_lo, summary_hi)))) {
    list(label = sum_lbl, estimate = summary_est, ci_lower = summary_lo, ci_upper = summary_hi)
  } else {
    NULL
  }

  eff_h <- max(220L, min(900L, 26L * (k + 1L) + 60L))
  main_w <- if (isTRUE(show_labels)) max(260L, as.integer(width) - 136L) else as.integer(width)

  spec <- jaspGraphsNg::jg_forest_plot(
    labels         = uniq_labels,
    estimates      = as.numeric(yi),
    ci_lower       = as.numeric(ci_lo),
    ci_upper       = as.numeric(ci_hi),
    groups         = grp_vec,
    zero_line      = TRUE,
    value_label    = x_label,
    label_title    = NULL,
    interval_label = "",
    width          = main_w,
    height         = eff_h,
    weights        = as.numeric(weights_pct),
    pooled         = pooled_obj,
    annotate       = isTRUE(show_labels)
  )
  .cochrane_patch_forest_y_axis(spec, label_limit = 0L)
}

.cochrane_patch_forest_y_axis <- function(spec, label_limit = 380L, split_newlines = FALSE) {
  patch_layers <- function(layers) {
    for (i in seq_along(layers)) {
      if (!is.null(layers[[i]]$encoding$y)) {
        ax <- layers[[i]]$encoding$y$axis
        if (is.null(ax)) ax <- list()
        if (is.list(ax)) {
          ax$labelLimit <- as.integer(label_limit)
          if (isTRUE(split_newlines)) ax$labelExpr <- "split(datum.label, '\\n')"
          layers[[i]]$encoding$y$axis <- ax
        }
      }
    }
    layers
  }
  if (!is.null(spec$hconcat) && length(spec$hconcat) >= 1L && !is.null(spec$hconcat[[1L]]$layer)) {
    spec$hconcat[[1L]]$layer <- patch_layers(spec$hconcat[[1L]]$layer)
  } else if (!is.null(spec$layer)) {
    spec$layer <- patch_layers(spec$layer)
  }
  spec
}

.cochrane_integer_x_axis <- function(x_vals, pad_small = 0.3) {
  vals <- sort(unique(as.integer(round(as.numeric(x_vals[is.finite(x_vals)])))))
  if (length(vals) == 0L) vals <- 1L
  lo <- min(vals)
  hi <- max(vals)
  span <- hi - lo
  pad <- if (span <= 15L) pad_small else max(0.3, 0.03 * span)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(lo - pad, hi + pad), zero = FALSE, nice = FALSE)
  x_axis <- if (span <= 15L) {
    jaspGraphsNg::vl_axis(values = as.list(seq.int(lo, hi)), format = "d", tickMinStep = 1L)
  } else {
    jaspGraphsNg::vl_axis(tickMinStep = 1L, format = "d")
  }
  list(scale = x_scale, axis = x_axis)
}

# ── Classical Funnel Plot (custom VL6; jg_funnel_plot not in jaspGraphsNg) ────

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

  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - x_pad, x_rng[2L] + x_pad), zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, se_max), reverse = TRUE)
  x_q <- jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale)
  y_q <- jaspGraphsNg::vl_q("se", title = "Standard Error", scale = y_scale)

  cone_band <- jaspGraphsNg::vl_chart(data.frame(se = se_grid, ci_lo = ci_left, ci_hi = ci_right)) |>
    jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.12, clip = TRUE) |>
    jaspGraphsNg::vl_encode(y = y_q, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale),
                            x2 = jaspGraphsNg::vl_field("ci_hi"))

  edge_df <- data.frame(
    x = c(ci_left, ci_right), se = c(se_grid, se_grid),
    side = c(rep("left", length(se_grid)), rep("right", length(se_grid))),
    stringsAsFactors = FALSE
  )
  cone_edges <- jaspGraphsNg::vl_chart(edge_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.2, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_q, y = y_q, detail = jaspGraphsNg::vl_n("side"))

  ref_rule <- jaspGraphsNg::vl_chart(data.frame(x = as.numeric(refline))) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.3, opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_q)

  pt_df <- data.frame(
    x = yi, se = sei, study = labs,
    status = ifelse(imp, "Imputed (Trim-Fill)", "Observed"),
    stringsAsFactors = FALSE
  )
  has_imp <- any(imp)
  pt_tt <- list(
    jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
    jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("se:Q", format = ".3f", title = "Standard Error")
  )
  pt_enc <- list(x = x_q, y = y_q, tooltip = pt_tt)
  if (has_imp) {
    st_ord <- c("Observed", "Imputed (Trim-Fill)")
    st_enc <- jaspGraphsNg::vl_n("status", title = "Study", sort = st_ord,
                                 legend = jaspGraphsNg::vl_legend(title = "Study"))
    pt_enc$color <- st_enc
    pt_enc$shape <- st_enc
    pt_enc$tooltip <- c(list(pt_tt[[1L]], jaspGraphsNg::vl_tooltip("status:N", title = "Type")), pt_tt[2:3])
  }
  pts <- do.call(
    jaspGraphsNg::vl_encode,
    c(list(jaspGraphsNg::vl_chart(pt_df) |> jaspGraphsNg::vl_mark_point(size = if (has_imp) 65 else 55, filled = TRUE, clip = TRUE)), pt_enc)
  )

  chart <- jaspGraphsNg::vl_layer(cone_band, cone_edges, ref_rule, pts)
  if (has_imp) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared", shape = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared", shape = "shared")
  }
  chart |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ── Classical Profile, Radial (Galbraith), & Standardized Residuals Plots ─────

.cochrane_plot_profile <- function(tau2_grid, ll_grid, est_tau2, est_ll,
                                   is_reml = TRUE, width = 460L, height = 320L) {
  ok <- is.finite(tau2_grid) & is.finite(ll_grid)
  df <- data.frame(tau2 = as.numeric(tau2_grid[ok]), ll = as.numeric(ll_grid[ok]))
  if (nrow(df) < 2L) return(NULL)

  jaspGraphsNg::jg_curve_with_bands(
    df          = df,
    x           = "tau2",
    y           = "ll",
    hlines      = if (is.finite(est_ll)) as.numeric(est_ll) else NULL,
    vlines      = if (is.finite(est_tau2)) as.numeric(est_tau2) else NULL,
    points_df   = df,
    x_label     = "\u03c4\u00b2 Value",
    y_label     = if (isTRUE(is_reml)) "Restricted Log-Likelihood" else "Log-Likelihood",
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = FALSE
  )
}

.cochrane_plot_radial <- function(yi, vi, study_labels, beta, tau2, ci_level = 0.95,
                                  is_fe = FALSE, width = 460L, height = 340L) {
  denom <- sqrt(as.numeric(vi) + if (isTRUE(is_fe)) 0.0 else max(0.0, as.numeric(tau2)))
  ok <- is.finite(yi) & is.finite(denom) & denom > 0
  if (sum(ok) < 2L) return(NULL)

  xi <- 1.0 / denom[ok]
  zi <- as.numeric(yi[ok]) / denom[ok]
  alpha <- if (ci_level > 1.0) (100.0 - ci_level) / 100.0 else (1.0 - ci_level)
  zcrit <- stats::qnorm(alpha / 2.0, lower.tail = FALSE)
  x_grid <- seq(0.0, max(xi) * 1.12, length.out = 50L)

  band_df <- data.frame(x = x_grid, lo = -zcrit + beta * x_grid, hi = zcrit + beta * x_grid, y = beta * x_grid)
  jaspGraphsNg::jg_curve_with_bands(
    df          = band_df,
    x           = "x",
    y           = "y",
    ci_lower    = "lo",
    ci_upper    = "hi",
    points_df   = data.frame(x = xi, y = zi),
    x_label     = if (isTRUE(is_fe)) "1 / \u221a(v\u1d62)" else "1 / \u221a(v\u1d62 + \u03c4\u00b2)",
    y_label     = if (isTRUE(is_fe)) "y\u1d62 / \u221a(v\u1d62)" else "y\u1d62 / \u221a(v\u1d62 + \u03c4\u00b2)",
    x_scale     = jaspGraphsNg::vl_scale(zero = TRUE),
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = FALSE
  )
}

.cochrane_plot_stand_resid <- function(z_resid, study_labels, width = 460L, height = 320L) {
  ok <- is.finite(z_resid)
  if (!any(ok)) return(NULL)
  z <- as.numeric(z_resid[ok])
  df <- data.frame(study_idx = seq_along(z), resid = z)

  hlines <- stats::qnorm(c(0.025, 0.5, 0.975))
  y_rng <- range(c(z, hlines))
  y_pad <- max(0.1 * (y_rng[2L] - y_rng[1L]), 0.2)
  x_info <- .cochrane_integer_x_axis(df$study_idx, pad_small = 0.35)

  spec <- jaspGraphsNg::jg_curve_with_bands(
    df          = df,
    x           = "study_idx",
    y           = "resid",
    hlines      = hlines,
    points_df   = df,
    x_label     = "Study",
    y_label     = "Standardized Residual",
    x_scale     = x_info$scale,
    y_scale     = jaspGraphsNg::vl_scale(domain = c(y_rng[1L] - y_pad, y_rng[2L] + y_pad), zero = FALSE),
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = FALSE
  )
  if (!is.null(spec$layer)) {
    for (i in seq_along(spec$layer)) {
      if (!is.null(spec$layer[[i]]$encoding$x)) {
        spec$layer[[i]]$encoding$x$scale <- x_info$scale
        spec$layer[[i]]$encoding$x$axis  <- x_info$axis
      }
    }
  }
  spec
}

# ── Bayesian Prior & Prior/Posterior Plots (via jaspGraphsNg) ─────────────────

.cochrane_plot_bma_prior <- function(x, density, parameter_label, zero_line = TRUE,
                                     width = 440L, height = 300L) {
  ok <- is.finite(x) & is.finite(density)
  x <- as.numeric(x[ok]); d <- as.numeric(density[ok])
  if (length(x) < 2L) return(NULL)
  jaspGraphsNg::jg_marginal_posterior(
    x = x, density = d, zero_line = isTRUE(zero_line),
    parameter_label = parameter_label, y_label = "Density",
    width = as.integer(width), height = as.integer(height)
  )
}

.cochrane_plot_bma_prior_posterior <- function(x, prior_density, posterior_density,
                                               parameter_label,
                                               extra_curves = NULL,
                                               show_additional_info = FALSE,
                                               show_cri = FALSE,
                                               bf10 = NULL,
                                               log_bf10 = NULL,
                                               bf_type = "BF10",
                                               mean_est = NULL,
                                               ci_lower = NULL,
                                               ci_upper = NULL,
                                               width = 480L,
                                               height = 320L) {
  if (length(x) < 2L) return(NULL)
  valid_bf <- isTRUE(show_additional_info) && !is.null(bf10) && length(bf10) >= 1L &&
    !is.na(bf10[1L]) && bf10[1L] >= 0
  bf_arg <- if (valid_bf) as.numeric(bf10[1L]) else NULL
  lbf_arg <- if (valid_bf && !is.null(log_bf10) && is.finite(log_bf10[1L])) as.numeric(log_bf10[1L]) else NULL
  mean_arg <- if (isTRUE(show_additional_info) && !is.null(mean_est) && is.finite(mean_est[1L])) as.numeric(mean_est[1L]) else NULL
  has_cri <- !is.null(ci_lower) && !is.null(ci_upper) && is.finite(ci_lower[1L]) && is.finite(ci_upper[1L])

  spec <- jaspGraphsNg::jg_prior_and_posterior(
    x                  = as.numeric(x),
    prior_density      = as.numeric(prior_density),
    posterior_density  = as.numeric(posterior_density),
    bf10               = bf_arg,
    log_bf10           = lbf_arg,
    median             = mean_arg,
    ci_lower           = if (has_cri) as.numeric(ci_lower[1L]) else NULL,
    ci_upper           = if (has_cri) as.numeric(ci_upper[1L]) else NULL,
    median_prefix      = "Mean",
    parameter_label    = parameter_label,
    hypothesis         = "two-sided",
    bf_type            = bf_type,
    show_pizza         = isTRUE(valid_bf),
    show_savage_dickey = FALSE,
    show_cri           = isTRUE(show_cri) && has_cri,
    width              = as.integer(width),
    height             = as.integer(height),
    extra_curves       = extra_curves
  )
  # Replace low-contrast Okabe-Ito yellow (#F0E442) at slot 4 when extra_curves (e.g. Random H1)
  # are present, using high-contrast colorblind-safe vermilion (#D55E00) readable in light & dark mode.
  if (!is.null(extra_curves) && length(extra_curves) > 0L) {
    hi_pal <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7")
    patch_color <- function(layers) {
      if (length(layers) >= 1L && !is.null(layers[[1L]]$encoding$color)) {
        dom <- as.character(unlist(layers[[1L]]$encoding$color$sort %||% c("Posterior", "Prior", names(extra_curves))))
        rng <- hi_pal[((seq_along(dom) - 1L) %% length(hi_pal)) + 1L]
        layers[[1L]]$encoding$color$scale <- jaspGraphsNg::vl_scale(
          domain = as.list(dom),
          range  = as.list(rng)
        )
      }
      layers
    }
    if (!is.null(spec$vconcat) && length(spec$vconcat) >= 2L && !is.null(spec$vconcat[[2L]]$layer)) {
      spec$vconcat[[2L]]$layer <- patch_color(spec$vconcat[[2L]]$layer)
    } else if (!is.null(spec$layer)) {
      spec$layer <- patch_color(spec$layer)
    }
  }
  spec
}

# ── Bayesian Forest Plot (Observed / Estimated / Both + 1..3 Model Diamonds) ──

.cochrane_plot_bma_forest <- function(study_labels, obs_es, obs_lo, obs_hi, obs_w,
                                      est_es = NULL, est_lo = NULL, est_hi = NULL, est_w = NULL,
                                      is_added = NULL,
                                      diamond_labels, diamond_es, diamond_lo, diamond_hi,
                                      effect_mode = c("observed", "estimated", "both"),
                                      x_label = "Effect size \u03bc",
                                      show_labels = TRUE,
                                      width = 540L) {
  effect_mode <- match.arg(effect_mode)
  is_dual <- identical(effect_mode, "both") && !is.null(est_es)

  # Single-series, single-diamond models delegate directly to jaspGraphsNg::jg_forest_plot
  if (!is_dual && length(diamond_labels) == 1L) {
    use_est <- identical(effect_mode, "estimated") && !is.null(est_es)
    return(.cochrane_plot_classical_forest(
      study_labels  = study_labels,
      yi            = if (use_est) est_es else obs_es,
      ci_lo         = if (use_est) est_lo else obs_lo,
      ci_hi         = if (use_est) est_hi else obs_hi,
      weights_pct   = if (use_est) est_w else obs_w,
      is_added      = is_added,
      summary_label = diamond_labels[1L],
      summary_est   = diamond_es[1L],
      summary_lo    = diamond_lo[1L],
      summary_hi    = diamond_hi[1L],
      x_label       = x_label,
      show_labels   = show_labels,
      width         = width
    ))
  }

  # Multi-diamond (averaging / constrainedRandom) or dual-series (Observed + Estimated)
  k <- length(obs_es)
  n_d <- length(diamond_labels)
  all_labels <- make.unique(c(as.character(study_labels), as.character(diamond_labels)))
  uniq_labels <- all_labels[seq_len(k)]
  diam_labels <- all_labels[seq.int(k + 1L, length.out = n_d)]

  scale_wt <- function(w) {
    w <- as.numeric(w); w[!is.finite(w)] <- 1.0
    r <- max(w) - min(w)
    if (r <= 1e-12) rep(65.0, length(w)) else 35.0 + 90.0 * (w - min(w)) / r
  }

  sum_df <- data.frame(
    row_label = diam_labels, estimate = as.numeric(diamond_es),
    ci_lo = as.numeric(diamond_lo), ci_hi = as.numeric(diamond_hi),
    series = rep("Model", n_d),
    ci_text = sprintf("%.2f [%.2f, %.2f]", diamond_es, diamond_lo, diamond_hi),
    stringsAsFactors = FALSE
  )

  if (is_dual) {
    study_df <- rbind(
      data.frame(row_label = uniq_labels, estimate = as.numeric(obs_es), ci_lo = as.numeric(obs_lo),
                 ci_hi = as.numeric(obs_hi), pt_size = scale_wt(obs_w), series = rep("Observed", k),
                 stringsAsFactors = FALSE),
      data.frame(row_label = uniq_labels, estimate = as.numeric(est_es), ci_lo = as.numeric(est_lo),
                 ci_hi = as.numeric(est_hi), pt_size = scale_wt(est_w), series = rep("Estimated", k),
                 stringsAsFactors = FALSE)
    )
    use_color <- TRUE
    col_title <- "Estimate"
    series_ord <- c("Observed", "Estimated", "Model")
    pt_shape <- NULL
    study_ci_txt <- sprintf("%.2f [%.2f, %.2f] / %.2f [%.2f, %.2f]", obs_es, obs_lo, obs_hi, est_es, est_lo, est_hi)
    row_px <- 34L; txt_w <- 175L; txt_fs <- 9.5
  } else {
    use_est <- identical(effect_mode, "estimated") && !is.null(est_es)
    s_es <- if (use_est) est_es else obs_es
    s_lo <- if (use_est) est_lo else obs_lo
    s_hi <- if (use_est) est_hi else obs_hi
    s_w  <- if (use_est) est_w else obs_w
    added_mask <- !is.null(is_added) & !is.na(is_added) & as.logical(is_added)
    use_color <- any(added_mask)
    col_title <- "Source"
    series_ord <- c("Cochrane", "User-added", "Model")
    pt_shape <- if (use_est) "circle" else "square"
    study_df <- data.frame(
      row_label = uniq_labels, estimate = as.numeric(s_es), ci_lo = as.numeric(s_lo),
      ci_hi = as.numeric(s_hi), pt_size = scale_wt(s_w),
      series = if (use_color) ifelse(added_mask, "User-added", "Cochrane") else rep("Study", k),
      stringsAsFactors = FALSE
    )
    study_ci_txt <- sprintf("%.2f [%.2f, %.2f]", s_es, s_lo, s_hi)
    row_px <- 26L; txt_w <- 135L; txt_fs <- 10.5
  }

  x_vals <- c(study_df$ci_lo, study_df$ci_hi, diamond_lo, diamond_hi, 0.0)
  x_rng <- range(x_vals[is.finite(x_vals)])
  pad <- max(0.15 * (x_rng[2L] - x_rng[1L]), 0.1)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_rng[1L] - pad, x_rng[2L] + pad), zero = FALSE)
  y_axis <- if (isTRUE(show_labels)) {
    jaspGraphsNg::vl_axis(title = NULL, labelLimit = 240L)
  } else {
    jaspGraphsNg::vl_axis(title = NULL, labels = FALSE, ticks = FALSE)
  }
  y_enc <- jaspGraphsNg::vl_n("row_label", title = NULL, sort = all_labels, axis = y_axis)
  col_enc <- if (use_color) {
    jaspGraphsNg::vl_n("series", title = col_title, sort = series_ord,
                       legend = jaspGraphsNg::vl_legend(title = col_title, orient = "top"))
  } else {
    NULL
  }

  zero_rule <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale))

  tt_study <- list(
    jaspGraphsNg::vl_tooltip("row_label:N", title = "Study"),
    jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower"),
    jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper")
  )
  if (is_dual) tt_study <- c(list(tt_study[[1L]], jaspGraphsNg::vl_tooltip("series:N", title = "Type")), tt_study[2:4])
  tt_sum <- list(
    jaspGraphsNg::vl_tooltip("row_label:N", title = "Model"),
    jaspGraphsNg::vl_tooltip("estimate:Q", format = ".3f", title = x_label),
    jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = "Lower CrI"),
    jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = "Upper CrI")
  )

  encode_with <- function(chart, args) {
    if (use_color) args$color <- col_enc
    do.call(jaspGraphsNg::vl_encode, c(list(chart), args))
  }

  s_err_args <- list(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale), x2 = jaspGraphsNg::vl_field("ci_hi"))
  s_pt_args  <- list(y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale),
                     size = jaspGraphsNg::vl_q("pt_size", scale = NULL, legend = NULL), tooltip = tt_study)
  if (is_dual) {
    yoff <- jaspGraphsNg::vl_n("series", sort = c("Observed", "Estimated"))
    s_err_args$yOffset <- yoff
    s_pt_args$yOffset <- yoff
  }

  pt_mark <- if (is.null(pt_shape)) {
    jaspGraphsNg::vl_chart(study_df) |> jaspGraphsNg::vl_mark_point(filled = TRUE, clip = TRUE)
  } else {
    jaspGraphsNg::vl_chart(study_df) |> jaspGraphsNg::vl_mark_point(shape = pt_shape, filled = TRUE, clip = TRUE)
  }

  main_panel <- jaspGraphsNg::vl_layer(
    zero_rule,
    encode_with(jaspGraphsNg::vl_chart(study_df) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE), s_err_args),
    encode_with(pt_mark, s_pt_args),
    encode_with(jaspGraphsNg::vl_chart(sum_df) |> jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE),
                list(y = y_enc, x = jaspGraphsNg::vl_q("ci_lo", title = x_label, scale = x_scale), x2 = jaspGraphsNg::vl_field("ci_hi"))),
    encode_with(jaspGraphsNg::vl_chart(sum_df) |> jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE),
                list(y = y_enc, x = jaspGraphsNg::vl_q("estimate", title = x_label, scale = x_scale), tooltip = tt_sum))
  )
  if (use_color) {
    main_panel <- main_panel |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }

  eff_h <- max(220L, min(960L, row_px * (k + n_d) + 60L))
  if (!isTRUE(show_labels)) {
    return(main_panel |> jaspGraphsNg::vl_properties(width = as.integer(width), height = eff_h))
  }

  all_ci_df <- data.frame(row_label = all_labels, ci_text = c(study_ci_txt, sum_df$ci_text), stringsAsFactors = FALSE)
  main_panel <- main_panel |> jaspGraphsNg::vl_properties(width = max(260L, as.integer(width) - txt_w - 6L), height = eff_h)
  text_panel <- jaspGraphsNg::vl_chart(all_ci_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = txt_fs) |>
    jaspGraphsNg::vl_encode(
      y    = jaspGraphsNg::vl_n("row_label", sort = all_labels, axis = NULL),
      x    = jaspGraphsNg::vl_value(4),
      text = jaspGraphsNg::vl_text("ci_text")
    ) |>
    jaspGraphsNg::vl_properties(width = txt_w, height = eff_h)

  jaspGraphsNg::vl_hconcat(main_panel, text_panel, spacing = 6L)
}

# ── Bayesian Cumulative Forest & Sequential PMP Plots (via jaspGraphsNg) ──────

.cochrane_plot_bma_cum_forest <- function(step_labels, mean_vals, ci_lo, ci_hi,
                                          x_label = "Overall effect size \u03bc",
                                          width = 520L) {
  uniq_labels <- make.unique(as.character(step_labels))
  has_wrap <- any(grepl("\n", uniq_labels, fixed = TRUE))
  eff_h <- max(220L, min(860L, 30L * length(uniq_labels) + (if (has_wrap) 24L else 0L) + 60L))
  spec <- jaspGraphsNg::jg_forest_plot(
    labels         = uniq_labels,
    estimates      = as.numeric(mean_vals),
    ci_lower       = as.numeric(ci_lo),
    ci_upper       = as.numeric(ci_hi),
    zero_line      = TRUE,
    value_label    = x_label,
    label_title    = NULL,
    interval_label = "",
    width          = max(260L, as.integer(width) - 136L),
    height         = eff_h,
    annotate       = TRUE
  )
  .cochrane_patch_forest_y_axis(spec, label_limit = 0L, split_newlines = has_wrap)
}

.cochrane_plot_bma_seq_bf <- function(n_vec, bf_v, lbf_v,
                                      bf_type = "BF10",
                                      width = 480L, height = 320L) {
  w_int <- as.integer(width)
  h_int <- as.integer(height)
  spec <- jaspGraphsNg::jg_bf_sequential(
    n = n_vec, bf10 = bf_v, log_bf10 = lbf_v, hypothesis = "two-sided",
    bf_type = bf_type, show_evidence_bands = TRUE, show_pizza = TRUE,
    width = w_int, height = h_int
  )
  x_info <- .cochrane_integer_x_axis(n_vec, pad_small = 0.25)

  patch_main <- function(main_panel) {
    if (is.null(main_panel$layer)) return(main_panel)
    panel_w <- as.integer(main_panel$width %||% w_int)
    for (i in seq_along(main_panel$layer)) {
      ly <- main_panel$layer[[i]]
      if (identical(ly$mark$type, "text") && identical(ly$encoding$text$field, "evidence")) {
        # Place Jeffreys evidence band labels cleanly outside the right plot frame
        # so sequential BF trajectories never collide with text annotations.
        ly$encoding$x  <- list(value = panel_w + 8L)
        ly$mark$align  <- "left"
        ly$mark$dx     <- 0
        ly$mark$clip   <- FALSE
      } else if (!is.null(ly$encoding$x) && identical(ly$encoding$x$field, "n")) {
        ly$encoding$x$scale <- x_info$scale
        ly$encoding$x$axis  <- x_info$axis
      }
      main_panel$layer[[i]] <- ly
    }
    main_panel
  }

  if (!is.null(spec$vconcat) && length(spec$vconcat) >= 2L) {
    spec$vconcat[[2L]] <- patch_main(spec$vconcat[[2L]])
  } else {
    spec <- patch_main(spec)
  }
  spec
}

.cochrane_plot_bma_seq_pmp <- function(n_studies_vec, prob_matrix, model_labels,
                                       width = 500L, height = 340L) {
  n_pts <- length(n_studies_vec)
  df <- do.call(rbind, lapply(seq_along(model_labels), function(j) {
    data.frame(
      studies = as.integer(n_studies_vec),
      prob    = as.numeric(prob_matrix[, j]),
      model   = rep(model_labels[j], n_pts),
      stringsAsFactors = FALSE
    )
  }))

  x_info <- .cochrane_integer_x_axis(n_studies_vec, pad_small = 0.25)
  spec <- jaspGraphsNg::jg_curve_with_bands(
    df          = df,
    x           = "studies",
    y           = "prob",
    group       = "model",
    hlines      = c(0.25, 0.5, 0.75),
    points_df   = if (n_pts < 40L) df else NULL,
    x_label     = "Studies",
    y_label     = "Posterior model probability",
    group_label = "Model",
    group_order = model_labels,
    x_scale     = x_info$scale,
    y_scale     = jaspGraphsNg::vl_scale(domain = c(0.0, 1.0)),
    width       = as.integer(width),
    height      = as.integer(height),
    show_legend = TRUE
  )
  if (!is.null(spec$layer)) {
    for (i in seq_along(spec$layer)) {
      if (!is.null(spec$layer[[i]]$encoding$x)) {
        spec$layer[[i]]$encoding$x$scale <- x_info$scale
        spec$layer[[i]]$encoding$x$axis  <- x_info$axis
      }
    }
  }
  spec
}
