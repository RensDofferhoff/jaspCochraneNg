# Classical Cochrane Meta-Analyses (`metafor::rma`) with granular BLAKE3 CAS steps.

cochrane_fit_classical_rma_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, slab, method_code, estimate_test, ci_level) {
    yi_num  <- as.numeric(yi)
    sei_num <- as.numeric(sei)
    slab_chr <- as.character(slab)

    mods_formula <- jaspNg::jasp_safe_formula(intercept = TRUE)
    fit <- tryCatch(
      suppressWarnings(metafor::rma(
        yi      = yi_num,
        sei     = sei_num,
        slab    = slab_chr,
        method  = method_code,
        mods    = mods_formula,
        test    = estimate_test,
        level   = as.numeric(ci_level) * 100.0,
        control = list(maxiter = 500)
      )),
      error = function(e) {
        jaspNg::jasp_validation_error(sprintf(
          "The metafor package could not fit the model: %s",
          conditionMessage(e)
        ))
      }
    )

    # Strip any captured formula environments before summary extraction
    fit <- jaspNg::jasp_strip_model_env(fit)

    cs <- as.data.frame(stats::coef(summary(fit)))
    fs <- as.numeric(metafor::fitstats(fit))
    vc <- as.matrix(stats::vcov(fit))
    pr <- stats::predict(fit)
    wt <- as.numeric(stats::weights(fit))
    rs <- tryCatch(suppressWarnings(stats::rstandard(fit)), error = function(e) NULL)

    resid_ci <- NULL
    if (!identical(method_code, "FE")) {
      resid_ci <- tryCatch(
        suppressWarnings(stats::confint(fit, digits = 12, level = as.numeric(ci_level))$random),
        error = function(e) NULL
      )
    }

    not_na <- as.logical(fit$not.na)
    k_used <- as.integer(fit$k)
    z_crit <- stats::qnorm((1.0 - as.numeric(ci_level)) / 2.0, lower.tail = FALSE)
    yi_used <- as.numeric(fit$yi)
    vi_used <- as.numeric(fit$vi)
    sei_used <- sqrt(vi_used)

    list(
      k            = k_used,
      p            = as.integer(fit$p),
      m            = as.integer(fit$m),
      method_code  = method_code,
      estimate_test = estimate_test,
      ci_level     = as.numeric(ci_level),
      not_na       = not_na,
      yi           = yi_used,
      vi           = vi_used,
      sei          = sei_used,
      ci_lb_study  = yi_used - z_crit * sei_used,
      ci_ub_study  = yi_used + z_crit * sei_used,
      slab         = as.character(fit$slab[not_na]),
      weights      = wt,
      QM           = as.numeric(fit$QM),
      QMp          = as.numeric(fit$QMp),
      QE           = as.numeric(fit$QE),
      QEp          = as.numeric(fit$QEp),
      beta         = as.numeric(fit$beta[1L]),
      pred         = as.numeric(pr$pred[1L]),
      pred_ci_lb   = as.numeric(pr$ci.lb[1L]),
      pred_ci_ub   = as.numeric(pr$ci.ub[1L]),
      coef_table   = list(
        estimate = as.numeric(cs$estimate),
        se       = as.numeric(cs$se),
        stat     = as.numeric(if (identical(estimate_test, "knha")) cs$tval else cs$zval),
        df       = if (identical(estimate_test, "knha") && "df" %in% names(cs)) as.numeric(cs$df) else rep(NA_real_, nrow(cs)),
        pval     = as.numeric(cs$pval),
        ci_lb    = as.numeric(cs$ci.lb),
        ci_ub    = as.numeric(cs$ci.ub)
      ),
      fitstats     = list(
        logLik   = fs[1L],
        deviance = fs[2L],
        AIC      = fs[3L],
        BIC      = fs[4L],
        AICc     = fs[5L]
      ),
      vcov         = as.numeric(vc[1L, 1L]),
      tau2         = as.numeric(fit$tau2),
      se_tau2      = as.numeric(fit$se.tau2 %||% NA_real_),
      I2           = as.numeric(fit$I2 %||% NA_real_),
      H2           = as.numeric(fit$H2 %||% NA_real_),
      resid_ci     = if (!is.null(resid_ci)) {
        list(
          est   = as.numeric(resid_ci[, 1L]),
          ci_lb = as.numeric(resid_ci[, 2L]),
          ci_ub = as.numeric(resid_ci[, 3L])
        )
      } else {
        NULL
      },
      rstd_z       = if (!is.null(rs)) as.numeric(rs$z) else rep(NA_real_, k_used),
      loglik_val   = as.numeric(stats::logLik(fit)[1L])
    )
  }

cochrane_classical_asymmetry_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, method_code, estimate_test, ci_level) {
    fit <- suppressWarnings(metafor::rma(
      yi      = as.numeric(yi),
      sei     = as.numeric(sei),
      method  = method_code,
      mods    = jaspNg::jasp_safe_formula(intercept = TRUE),
      test    = estimate_test,
      level   = as.numeric(ci_level) * 100.0,
      control = list(maxiter = 500)
    ))
    rk <- tryCatch(suppressWarnings(metafor::ranktest(fit)), error = function(e) NULL)
    rg <- tryCatch(suppressWarnings(metafor::regtest(fit)), error = function(e) NULL)
    list(
      rank_tau  = if (!is.null(rk)) as.numeric(rk$tau) else NA_real_,
      rank_pval = if (!is.null(rk)) as.numeric(rk$pval) else NA_real_,
      reg_pred  = if (!is.null(rg)) as.character(rg$predictor)[1L] else "sei",
      reg_stat  = if (!is.null(rg)) as.numeric(rg$zval) else NA_real_,
      reg_pval  = if (!is.null(rg)) as.numeric(rg$pval) else NA_real_,
      reg_err   = if (is.null(rg)) "Regression test could not be computed for this model." else NULL
    )
  }

cochrane_classical_casewise_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, slab, method_code, estimate_test, ci_level) {
    fit <- suppressWarnings(metafor::rma(
      yi      = as.numeric(yi),
      sei     = as.numeric(sei),
      slab    = as.character(slab),
      method  = method_code,
      mods    = jaspNg::jasp_safe_formula(intercept = TRUE),
      test    = estimate_test,
      level   = as.numeric(ci_level) * 100.0,
      control = list(maxiter = 500)
    ))
    influ <- tryCatch(
      suppressWarnings(metafor::influence.rma.uni(fit)),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(influ$error)) return(list(error = influ$error))
    iv <- influ$inf
    list(
      slab     = as.character(iv$slab),
      is_infl  = as.logical(influ$is.infl),
      rstudent = as.numeric(iv$rstudent),
      dffits   = as.numeric(iv$dffits),
      cook_d   = as.numeric(iv$cook.d),
      cov_r    = as.numeric(iv$cov.r),
      tau2_del = as.numeric(iv$tau2.del),
      QE_del   = as.numeric(iv$QE.del),
      hat      = as.numeric(iv$hat),
      weight   = as.numeric(iv$weight)
    )
  }

cochrane_classical_fsn_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei) {
    res <- tryCatch(
      suppressWarnings(metafor::fsn(x = as.numeric(yi), sei = as.numeric(sei))),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(res$error)) return(list(error = res$error))
    list(
      type  = as.character(res$type)[1L],
      fsnum = as.numeric(res$fsnum),
      alpha = as.numeric(res$alpha),
      pval  = as.numeric(res$pval)
    )
  }

cochrane_classical_profile_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, method_code, estimate_test, ci_level) {
    if (identical(method_code, "FE")) {
      return(list(not_applicable = TRUE))
    }
    fit <- suppressWarnings(metafor::rma(
      yi      = as.numeric(yi),
      sei     = as.numeric(sei),
      method  = method_code,
      mods    = jaspNg::jasp_safe_formula(intercept = TRUE),
      test    = estimate_test,
      level   = as.numeric(ci_level) * 100.0,
      control = list(maxiter = 500)
    ))
    vc_ci <- tryCatch(suppressWarnings(stats::confint(fit)), error = function(e) NULL)
    vc_lb <- NA_real_
    vc_ub <- NA_real_
    if (!is.null(vc_ci) && is.matrix(vc_ci$random)) {
      vc_lb <- min(fit$tau2, vc_ci$random[1L, 2L], na.rm = TRUE)
      vc_ub <- max(0.1, fit$tau2, vc_ci$random[1L, 3L], na.rm = TRUE)
    }
    if (!is.finite(vc_lb) || !is.finite(vc_ub)) {
      se_t2 <- as.numeric(fit$se.tau2 %||% NA_real_)
      if (is.finite(se_t2)) {
        vc_lb <- max(0.0, fit$tau2 - 1.96 * se_t2)
        vc_ub <- max(0.1, fit$tau2 + 1.96 * se_t2)
      }
    }
    if (!is.finite(vc_lb) || !is.finite(vc_ub)) {
      vc_lb <- max(0.0, fit$tau2 / 4.0)
      vc_ub <- max(0.1, fit$tau2 * 4.0)
    }
    vcs <- seq(vc_lb, vc_ub, length.out = 20L)
    lls <- vapply(vcs, function(v) {
      jaspNg::jasp_check_cancelled()
      r <- tryCatch(
        suppressWarnings(metafor::rma.uni(
          yi        = fit$yi,
          vi        = fit$vi,
          mods      = fit$X,
          intercept = FALSE,
          method    = fit$method,
          weighted  = fit$weighted,
          test      = estimate_test,
          level     = fit$level,
          control   = fit$control,
          tau2      = v
        )),
        error = function(e) NULL
      )
      if (is.null(r)) NA_real_ else as.numeric(stats::logLik(r)[1L])
    }, numeric(1L))
    list(
      not_applicable = FALSE,
      tau2_grid      = vcs,
      ll_grid        = lls,
      est_tau2       = as.numeric(fit$tau2),
      est_ll         = as.numeric(stats::logLik(fit)[1L]),
      is_reml        = identical(method_code, "REML")
    )
  }

cochrane_classical_trimfill_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, slab, method_code, estimate_test, ci_level) {
    fit <- suppressWarnings(metafor::rma(
      yi      = as.numeric(yi),
      sei     = as.numeric(sei),
      slab    = as.character(slab),
      method  = method_code,
      mods    = jaspNg::jasp_safe_formula(intercept = TRUE),
      test    = estimate_test,
      level   = as.numeric(ci_level) * 100.0,
      control = list(maxiter = 500)
    ))
    tf <- tryCatch(
      suppressWarnings(metafor::trimfill(fit)),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(tf$error)) return(list(error = tf$error))

    pr <- stats::predict(tf)
    z_crit <- stats::qnorm((1.0 - as.numeric(ci_level)) / 2.0, lower.tail = FALSE)
    not_na <- as.logical(tf$not.na)
    yi_u <- as.numeric(tf$yi)
    vi_u <- as.numeric(tf$vi)
    sei_u <- sqrt(vi_u)
    rs <- tryCatch(suppressWarnings(stats::rstandard(tf)), error = function(e) NULL)

    list(
      k0         = as.integer(tf$k0),
      side       = as.character(tf$side %||% "")[1L],
      k          = as.integer(tf$k),
      yi         = yi_u,
      vi         = vi_u,
      sei        = sei_u,
      ci_lb      = yi_u - z_crit * sei_u,
      ci_ub      = yi_u + z_crit * sei_u,
      slab       = as.character(tf$slab[not_na]),
      fill       = as.logical(tf$fill[not_na]),
      weights    = as.numeric(stats::weights(tf)),
      beta       = as.numeric(tf$beta[1L]),
      se         = as.numeric(tf$se[1L]),
      pval       = as.numeric(tf$pval[1L]),
      pred       = as.numeric(pr$pred[1L]),
      pred_ci_lb = as.numeric(pr$ci.lb[1L]),
      pred_ci_ub = as.numeric(pr$ci.ub[1L]),
      tau2       = as.numeric(tf$tau2),
      rstd_z     = if (!is.null(rs)) as.numeric(rs$z) else rep(NA_real_, length(yi_u))
    )
  }

# ── Emit Classical Tables & Plots for a Single Subset (Pooled or Individual) ─

.cochrane_emit_classical_unit <- function(target_report, sub_df, opts, outcome_kind, id_prefix = "") {
  pfx <- function(name) {
    if (nzchar(id_prefix)) paste0(id_prefix, "_", name) else name
  }

  # Sort studies for display/forest/casewise ordering
  sorted_df <- .cochrane_sort_studies(sub_df, opts$forest_plot_order)

  if (nrow(sorted_df) < 2L) {
    target_report$callout(
      id      = pfx("insufficient_studies"),
      title   = "Meta-Analyses",
      content = "At least two effect size estimates are required to compute a meta-analysis.",
      level   = "warning"
    )
    return(invisible(NULL))
  }

  es_label <- .cochrane_plot_var_label("effectSize", outcome_kind, opts$analyze_as)

  # Optional descriptive distribution plots
  if (isTRUE(opts$plot_effect_sizes)) {
    es_vals <- sorted_df$effectSize[is.finite(sorted_df$effectSize)]
    if (length(es_vals) < 3L) {
      target_report$callout(
        id      = pfx("effect_size_plot_err"),
        title   = es_label,
        content = "Plotting not possible: Number of observations is < 3.",
        level   = "warning"
      )
    } else {
      spec_es <- .cochrane_plot_distribution(
        values         = es_vals,
        var_label      = es_label,
        bin_width_type = opts$bin_width_type,
        number_of_bins = opts$number_of_bins,
        show_density   = opts$dist_plot_density,
        show_rug       = opts$dist_plot_rug,
        width          = opts$plot_width,
        height         = opts$plot_height
      )
      target_report$plot(pfx("effect_size_plot"), es_label, spec_es,
                         width = opts$plot_width, height = opts$plot_height)
    }
  }

  if (isTRUE(opts$plot_sample_sizes)) {
    ss_vals <- sorted_df$sampleSize[is.finite(sorted_df$sampleSize)]
    if (length(ss_vals) < 3L) {
      target_report$callout(
        id      = pfx("sample_size_plot_err"),
        title   = "Sample Size",
        content = "Plotting not possible: Number of observations is < 3.",
        level   = "warning"
      )
    } else {
      spec_ss <- .cochrane_plot_distribution(
        values         = ss_vals,
        var_label      = "Sample Size",
        bin_width_type = opts$bin_width_type,
        number_of_bins = opts$number_of_bins,
        show_density   = opts$dist_plot_density,
        show_rug       = opts$dist_plot_rug,
        width          = opts$plot_width,
        height         = opts$plot_height
      )
      target_report$plot(pfx("sample_size_plot"), "Sample Size", spec_ss,
                         width = opts$plot_width, height = opts$plot_height)
    }
  }

  # Fit classical meta-analysis via cached step
  # Pass canonical (unsorted by forestPlotOrder) vectors into the RMA fit step so toggling
  # forestPlotOrder hits CAS 100%, then apply display permutation to per-study vectors!
  method_code <- .cochrane_rma_method_code(opts$method)
  ci_lvl <- as.numeric(opts$coefficient_ci_level)
  fit <- cochrane_fit_classical_rma_step(
    yi            = sub_df$effectSize,
    sei           = sub_df$effectSizeSe,
    slab          = sub_df$studyLabel,
    method_code   = method_code,
    estimate_test = opts$estimate_test,
    ci_level      = ci_lvl
  )

  # Permutation mapping sub_df[fit$not_na] -> sorted order for forest plot
  kept_df <- sub_df[fit$not_na, , drop = FALSE]
  sort_perm <- switch(as.character(opts$forest_plot_order)[1L],
    "yearAscending"        = order(kept_df$studyYear),
    "yearDescending"       = order(kept_df$studyYear, decreasing = TRUE),
    "effectSizeAscending"  = order(kept_df$effectSize),
    "effectSizeDescending" = order(kept_df$effectSize, decreasing = TRUE),
    seq_len(nrow(kept_df))
  )

  # 1. Fixed and Random Effects table
  target_report$table(
    id      = pfx("fix_rand_table"),
    title   = "Fixed and Random Effects",
    columns = list(
      jaspNg::jasp_col("name",  "",   "string"),
      jaspNg::jasp_col("qstat", "Q",  "number"),
      jaspNg::jasp_col("df",    "df", "int"),
      jaspNg::jasp_col("pval",  "p",  "pvalue")
    ),
    rows    = list(
      list(name = "Omnibus test of Model Coefficients", qstat = fit$QM, df = as.integer(fit$m), pval = fit$QMp),
      list(name = "Test of Residual Heterogeneity",     qstat = fit$QE, df = as.integer(fit$k - fit$p), pval = fit$QEp)
    ),
    footnotes = c(
      "p-values are approximate.",
      sprintf("The model was estimated using %s method.", opts$method)
    )
  )

  # 2. Coefficients table
  ci_overtitle <- sprintf("%s%% Confidence Interval", .cochrane_fmt_ci_pct(ci_lvl))
  if (isTRUE(opts$coefficient_estimate)) {
    cols <- list(
      jaspNg::jasp_col("name", "",               "string"),
      jaspNg::jasp_col("est",  "Estimate",       "number"),
      jaspNg::jasp_col("se",   "Standard Error", "number")
    )
    if (identical(opts$estimate_test, "knha")) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("tval", "t",  "number")
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("df",   "df", "number")
    } else {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("zval", "z",  "number")
    }
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
    if (isTRUE(opts$coefficient_ci)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_overtitle)
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_overtitle)
    }

    ct <- fit$coef_table
    row <- list(
      name = "intercept",
      est  = ct$estimate[1L],
      se   = ct$se[1L],
      pval = ct$pval[1L]
    )
    if (identical(opts$estimate_test, "knha")) {
      row$tval <- ct$stat[1L]
      row$df   <- ct$df[1L]
    } else {
      row$zval <- ct$stat[1L]
    }
    if (isTRUE(opts$coefficient_ci)) {
      row$lower <- ct$ci_lb[1L]
      row$upper <- ct$ci_ub[1L]
    }

    fn_test <- if (identical(opts$estimate_test, "knha")) {
      "Knapp and Hartung test adjustment."
    } else {
      "Wald test."
    }
    target_report$table(
      id        = pfx("coeff_table"),
      title     = "Coefficients",
      columns   = cols,
      rows      = list(row),
      footnotes = c(fn_test)
    )
  }

  # 2b. Transformed Coefficients table (Dichotomous log scales)
  norm_as <- .cochrane_normalize_analyze_as(opts$analyze_as)
  if (identical(outcome_kind, "dichotomous") && norm_as %in% c("logOr", "logPor", "logRr")) {
    exp_title <- sprintf(
      "Transformed Coefficients: %s",
      .cochrane_dichotomous_es_label(opts$analyze_as, exponentiated = TRUE)
    )
    ct <- fit$coef_table
    target_report$table(
      id      = pfx("coeff_table_exp"),
      title   = exp_title,
      columns = list(
        jaspNg::jasp_col("name",  "",         "string"),
        jaspNg::jasp_col("est",   "Estimate", "number"),
        jaspNg::jasp_col("lower", "Lower",    "number", overtitle = ci_overtitle),
        jaspNg::jasp_col("upper", "Upper",    "number", overtitle = ci_overtitle)
      ),
      rows    = list(list(
        name  = "intercept",
        est   = exp(ct$estimate[1L]),
        lower = exp(ct$ci_lb[1L]),
        upper = exp(ct$ci_ub[1L])
      ))
    )
  }

  # 3. Fit measures table
  if (isTRUE(opts$fit_measure)) {
    fs <- fit$fitstats
    target_report$table(
      id      = pfx("fit_measures_table"),
      title   = "Fit measures",
      columns = list(
        jaspNg::jasp_col("name",   "",          "string"),
        jaspNg::jasp_col("method", method_code, "number")
      ),
      rows    = list(
        list(name = "Log-Likelihood", method = fs$logLik),
        list(name = "Deviance",       method = fs$deviance),
        list(name = "AIC",            method = fs$AIC),
        list(name = "BIC",            method = fs$BIC),
        list(name = "AICc",           method = fs$AICc)
      )
    )
  }

  # 4. Residual Heterogeneity Estimates table (when method != FE)
  if (isTRUE(opts$residual_parameter) && !identical(method_code, "FE")) {
    rcols <- list(
      jaspNg::jasp_col("name", "",         "string"),
      jaspNg::jasp_col("est",  "Estimate", "number")
    )
    if (isTRUE(opts$coefficient_ci)) {
      rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_overtitle)
      rcols[[length(rcols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_overtitle)
    }
    r_names <- c("\u03c4\u00b2", "\u03c4", "I\u00b2 (%)", "H\u00b2")
    if (!is.null(fit$resid_ci)) {
      r_est <- fit$resid_ci$est
      r_lo  <- fit$resid_ci$ci_lb
      r_hi  <- fit$resid_ci$ci_ub
    } else {
      r_est <- c(fit$tau2, sqrt(max(0.0, fit$tau2)), fit$I2, fit$H2)
      r_lo  <- rep(NA_real_, 4L)
      r_hi  <- rep(NA_real_, 4L)
    }
    r_rows <- lapply(seq_len(4L), function(i) {
      rr <- list(name = r_names[i], est = r_est[i])
      if (isTRUE(opts$coefficient_ci)) {
        rr$lower <- r_lo[i]
        rr$upper <- r_hi[i]
      }
      rr
    })
    target_report$table(
      id      = pfx("residual_table"),
      title   = "Residual Heterogeneity Estimates",
      columns = rcols,
      rows    = r_rows
    )
  }

  # 5. Parameter Covariances table
  if (isTRUE(opts$covariance_matrix)) {
    target_report$table(
      id      = pfx("cov_mat_table"),
      title   = "Parameter Covariances",
      columns = list(
        jaspNg::jasp_col("name",      "",          "string"),
        jaspNg::jasp_col("intercept", "intercept", "number")
      ),
      rows    = list(list(name = "intercept", intercept = fit$vcov))
    )
  }

  # 6 & 7. Funnel plot asymmetry tests (Rank + Egger's Regression)
  if (isTRUE(opts$funnel_plot_rank_test_asymmetry) || isTRUE(opts$funnel_plot_regression_test_asymmetry)) {
    asym <- cochrane_classical_asymmetry_step(
      yi            = sub_df$effectSize,
      sei           = sub_df$effectSizeSe,
      method_code   = method_code,
      estimate_test = opts$estimate_test,
      ci_level      = ci_lvl
    )
    if (isTRUE(opts$funnel_plot_rank_test_asymmetry)) {
      target_report$table(
        id      = pfx("rank_test_table"),
        title   = "Rank correlation test for Funnel plot asymmetry",
        columns = list(
          jaspNg::jasp_col("name",    "",               "string"),
          jaspNg::jasp_col("kendall", "Kendall's \u03c4", "number"),
          jaspNg::jasp_col("pval",    "p",              "pvalue")
        ),
        rows    = list(list(name = "Rank test", kendall = asym$rank_tau, pval = asym$rank_pval))
      )
    }
    if (isTRUE(opts$funnel_plot_regression_test_asymmetry)) {
      stat_lbl <- if (identical(opts$estimate_test, "knha")) "t" else "z"
      target_report$table(
        id      = pfx("reg_test_table"),
        title   = "Regression test for Funnel plot asymmetry (\"Egger's test\")",
        columns = list(
          jaspNg::jasp_col("name", "",       "string"),
          jaspNg::jasp_col("test", stat_lbl, "number"),
          jaspNg::jasp_col("pval", "p",      "pvalue")
        ),
        rows    = list(list(name = asym$reg_pred, test = asym$reg_stat, pval = asym$reg_pval)),
        footnotes = if (!is.null(asym$reg_err)) c(asym$reg_err) else NULL
      )
    }
  }

  # 8. Influence Measures (Casewise diagnostics)
  if (isTRUE(opts$casewise_diagnostics)) {
    cw <- cochrane_classical_casewise_step(
      yi            = sub_df$effectSize,
      sei           = sub_df$effectSizeSe,
      slab          = sub_df$studyLabel,
      method_code   = method_code,
      estimate_test = opts$estimate_test,
      ci_level      = ci_lvl
    )
    if (!is.null(cw$error)) {
      target_report$callout(pfx("casewise_err"), cw$error, level = "warning", title = "Influence Measures")
    } else {
      ord_cw <- if (length(cw$slab) == length(sort_perm)) sort_perm else seq_along(cw$slab)
      has_infl <- any(!is.na(cw$is_infl) & cw$is_infl)
      cw_rows <- lapply(ord_cw, function(i) {
        nm <- cw$slab[i]
        if (!is.na(cw$is_infl[i]) && isTRUE(cw$is_infl[i])) nm <- paste0(nm, "*")
        list(
          name   = nm,
          sdRes  = cw$rstudent[i],
          dfFits = cw$dffits[i],
          cook   = cw$cook_d[i],
          cov    = cw$cov_r[i],
          tau2   = cw$tau2_del[i],
          QE     = cw$QE_del[i],
          hat    = cw$hat[i],
          weight = cw$weight[i]
        )
      })
      target_report$table(
        id      = pfx("casewise_table"),
        title   = "Influence Measures",
        columns = list(
          jaspNg::jasp_col("name",   "",                "string"),
          jaspNg::jasp_col("sdRes",  "Std. Residual",   "number"),
          jaspNg::jasp_col("dfFits", "DFFITS",          "number"),
          jaspNg::jasp_col("cook",   "Cook's Distance", "number"),
          jaspNg::jasp_col("cov",    "Cov. Ratio",      "number"),
          jaspNg::jasp_col("tau2",   "\u03c4\u00b2(-i)", "number"),
          jaspNg::jasp_col("QE",     "QE(-i)",          "number"),
          jaspNg::jasp_col("hat",    "Hat",             "number"),
          jaspNg::jasp_col("weight", "Weight",          "number")
        ),
        rows      = cw_rows,
        footnotes = if (has_infl) c("Cases marked with * are influential.") else NULL
      )
    }
  }

  # 9. File Drawer Analysis (Fail-safe N)
  if (isTRUE(opts$fail_safe_n)) {
    fsn <- cochrane_classical_fsn_step(yi = sub_df$effectSize, sei = sub_df$effectSizeSe)
    if (!is.null(fsn$error)) {
      target_report$callout(pfx("fsn_err"), fsn$error, level = "warning", title = "File Drawer Analysis")
    } else {
      target_report$table(
        id      = pfx("fail_safe_table"),
        title   = "File Drawer Analysis",
        columns = list(
          jaspNg::jasp_col("name",  "",                      "string"),
          jaspNg::jasp_col("fsnum", "Fail-safe N",           "number"),
          jaspNg::jasp_col("alpha", "Target Significance",   "number"),
          jaspNg::jasp_col("pval",  "Observed Significance", "pvalue")
        ),
        rows    = list(list(name = fsn$type, fsnum = fsn$fsnum, alpha = fsn$alpha, pval = fsn$pval))
      )
    }
  }

  # 10. Plots (Forest, Funnel, Profile, Diagnostics, Trim-Fill)
  any_plot <- isTRUE(opts$forest_plot) || isTRUE(opts$funnel_plot) ||
    isTRUE(opts$profile_plot) || isTRUE(opts$diagnostic_plot) || isTRUE(opts$trim_fill_analysis)
  if (any_plot) {
    .cochrane_add_section(target_report, pfx("plots"), "Plots", function(sec) {
      summary_lbl <- if (identical(method_code, "FE")) "FE Model" else "RE Model"

      if (isTRUE(opts$forest_plot)) {
        spec_f <- .cochrane_plot_classical_forest(
          study_labels  = fit$slab[sort_perm],
          yi            = fit$yi[sort_perm],
          ci_lo         = fit$ci_lb_study[sort_perm],
          ci_hi         = fit$ci_ub_study[sort_perm],
          weights_pct   = fit$weights[sort_perm],
          is_added      = kept_df$isAdded[sort_perm],
          summary_label = summary_lbl,
          summary_est   = fit$pred,
          summary_lo    = fit$pred_ci_lb,
          summary_hi    = fit$pred_ci_ub,
          x_label       = es_label,
          show_labels   = opts$forest_plot_label,
          width         = max(520L, opts$plot_width)
        )
        eff_h <- max(220L, min(900L, 26L * (fit$k + 1L) + 60L))
        sec$plot(pfx("forest_plot"), "Forest Plot", spec_f,
                 width = max(520L, opts$plot_width), height = eff_h)
      }

      if (isTRUE(opts$funnel_plot)) {
        spec_fun <- .cochrane_plot_funnel(
          yi           = fit$yi,
          sei          = fit$sei,
          study_labels = fit$slab,
          refline      = fit$beta,
          ci_level     = ci_lvl,
          x_label      = es_label,
          width        = opts$plot_width,
          height       = max(340L, opts$plot_height)
        )
        sec$plot(pfx("funnel_plot"), "Funnel Plot", spec_fun,
                 width = opts$plot_width, height = max(340L, opts$plot_height))
      }

      if (isTRUE(opts$diagnostic_plot)) {
        .cochrane_add_section(sec, pfx("diagnostic_plots"), "Diagnostic Plots", function(dsec) {
          spec_rad <- .cochrane_plot_radial(
            yi           = fit$yi,
            vi           = fit$vi,
            study_labels = fit$slab,
            beta         = fit$beta,
            tau2         = fit$tau2,
            ci_level     = ci_lvl,
            is_fe        = identical(method_code, "FE"),
            width        = opts$plot_width,
            height       = max(320L, opts$plot_height)
          )
          if (!is.null(spec_rad)) {
            dsec$plot(pfx("radial_plot"), "Radial Plot", spec_rad,
                      width = opts$plot_width, height = max(320L, opts$plot_height))
          }
          if (isTRUE(opts$diagnostic_qq_plot)) {
            z_ok <- fit$rstd_z[is.finite(fit$rstd_z)]
            if (length(z_ok) >= 2L) {
              spec_qq <- jaspGraphsNg::jg_qq_plot(
                residuals   = z_ok,
                x_label     = "Theoretical Quantiles",
                y_label     = "Sample Quantiles",
                standardize = FALSE,
                ci_level    = ci_lvl,
                selectable  = FALSE,
                width       = opts$plot_width,
                height      = opts$plot_height
              )
              dsec$plot(pfx("qq_plot"), "Normal Q-Q Plot", spec_qq,
                        width = opts$plot_width, height = opts$plot_height)
            }
          } else {
            spec_sr <- .cochrane_plot_stand_resid(
              z_resid      = fit$rstd_z[sort_perm],
              study_labels = fit$slab[sort_perm],
              width        = opts$plot_width,
              height       = opts$plot_height
            )
            if (!is.null(spec_sr)) {
              dsec$plot(pfx("stand_resid_plot"), "Standardized Residuals", spec_sr,
                        width = opts$plot_width, height = opts$plot_height)
            }
          }
        })
      }

      if (isTRUE(opts$profile_plot)) {
        prof <- cochrane_classical_profile_step(
          yi            = sub_df$effectSize,
          sei           = sub_df$effectSizeSe,
          method_code   = method_code,
          estimate_test = opts$estimate_test,
          ci_level      = ci_lvl
        )
        if (isTRUE(prof$not_applicable)) {
          sec$callout(
            pfx("profile_fe_note"),
            "Profile likelihood plot for \u03c4\u00b2 is not applicable to Fixed Effects models.",
            level = "info",
            title = "Log-Likelihood for \u03c4\u00b2"
          )
        } else {
          spec_pr <- .cochrane_plot_profile(
            tau2_grid = prof$tau2_grid,
            ll_grid   = prof$ll_grid,
            est_tau2  = prof$est_tau2,
            est_ll    = prof$est_ll,
            is_reml   = prof$is_reml,
            width     = opts$plot_width,
            height    = opts$plot_height
          )
          if (!is.null(spec_pr)) {
            sec$plot(pfx("profile_plot"), "Log-Likelihood for \u03c4\u00b2", spec_pr,
                     width = opts$plot_width, height = opts$plot_height)
          }
        }
      }

      if (isTRUE(opts$trim_fill_analysis)) {
        tf <- cochrane_classical_trimfill_step(
          yi            = sub_df$effectSize,
          sei           = sub_df$effectSizeSe,
          slab          = sub_df$studyLabel,
          method_code   = method_code,
          estimate_test = opts$estimate_test,
          ci_level      = ci_lvl
        )
        if (!is.null(tf$error)) {
          sec$callout(pfx("trim_fill_err"), tf$error, level = "warning", title = "Trim-Fill Analysis")
        } else {
          .cochrane_add_section(sec, pfx("trim_fill"), "Trim-Fill Analysis", function(tfsec) {
            tfsec$table(
              id      = pfx("trim_fill_summary"),
              title   = "Trim-Fill Summary",
              columns = list(
                jaspNg::jasp_col("side",  "Side",               "string"),
                jaspNg::jasp_col("k0",    "Imputed Studies",    "int"),
                jaspNg::jasp_col("est",   "Adjusted Estimate",  "number"),
                jaspNg::jasp_col("se",    "Standard Error",     "number"),
                jaspNg::jasp_col("pval",  "p",                  "pvalue"),
                jaspNg::jasp_col("lower", "Lower",              "number", overtitle = ci_overtitle),
                jaspNg::jasp_col("upper", "Upper",              "number", overtitle = ci_overtitle)
              ),
              rows    = list(list(
                side  = if (nzchar(tf$side)) tf$side else "none",
                k0    = as.integer(tf$k0),
                est   = tf$pred,
                se    = tf$se,
                pval  = tf$pval,
                lower = tf$pred_ci_lb,
                upper = tf$pred_ci_ub
              ))
            )

            spec_tf_forest <- .cochrane_plot_classical_forest(
              study_labels  = tf$slab,
              yi            = tf$yi,
              ci_lo         = tf$ci_lb,
              ci_hi         = tf$ci_ub,
              weights_pct   = tf$weights,
              is_added      = tf$fill,
              summary_label = summary_lbl,
              summary_est   = tf$pred,
              summary_lo    = tf$pred_ci_lb,
              summary_hi    = tf$pred_ci_ub,
              x_label       = es_label,
              show_labels   = opts$forest_plot_label,
              width         = max(520L, opts$plot_width)
            )
            tfsec$plot(pfx("trim_fill_forest"), "Trim-Fill Forest Plot", spec_tf_forest,
                       width = max(520L, opts$plot_width),
                       height = max(220L, min(900L, 26L * (tf$k + 1L) + 60L)))

            spec_tf_funnel <- .cochrane_plot_funnel(
              yi           = tf$yi,
              sei          = tf$sei,
              study_labels = tf$slab,
              refline      = tf$beta,
              ci_level     = ci_lvl,
              is_imputed   = tf$fill,
              x_label      = es_label,
              width        = opts$plot_width,
              height       = max(340L, opts$plot_height)
            )
            tfsec$plot(pfx("trim_fill_funnel"), "Trim-Fill Funnel Plot", spec_tf_funnel,
                       width = opts$plot_width, height = max(340L, opts$plot_height))
          })
        }
      }
    })
  }

  invisible(NULL)
}

.cochrane_run_classical <- function(data, opts, outcome_kind = c("continuous", "dichotomous")) {
  outcome_kind <- match.arg(outcome_kind)
  report <- jaspNg::jasp_report()

  db <- .cochrane_load_database(outcome_kind)
  catalog_info <- .cochrane_search_catalog(
    db                = db,
    selection_type    = opts$selection_type,
    topics_selected   = opts$topics_selected,
    keywords_selected = opts$keywords_selected,
    keywords_search   = opts$keywords_search,
    text_search       = opts$text_search
  )

  dataset <- .cochrane_select_dataset(
    db                  = db,
    outcome_kind        = outcome_kind,
    reviews_opt         = opts$reviews,
    analyze_as          = opts$analyze_as,
    change_target_group = opts$change_target_group,
    target_group_opt    = opts$target_group,
    add_study           = opts$add_study,
    additional_studies  = opts$additional_studies,
    data                = data
  )

  .cochrane_emit_overview_table(report, db, dataset, catalog_info = catalog_info)

  # Compact invisible catalog metadata for NEO R Syntax / MCP inspection
  report$data(
    id   = "cochrane_catalog",
    data = list(
      outcomeKind     = outcome_kind,
      selectionType   = opts$selection_type,
      totalTopics     = as.integer(catalog_info$n_topics),
      matchedReviews  = as.integer(catalog_info$n_matched_reviews),
      selectedStudies = if (is.null(dataset)) 0L else as.integer(nrow(dataset))
    )
  )

  # Export selected dataset(s) as live workspace tab(s) (zero host disk writes!)
  .cochrane_export_datasets(report, dataset, opts, data = data)

  if (is.null(dataset) || nrow(dataset) == 0L) {
    return(report)
  }

  if (identical(opts$analyze_data, "individually")) {
    base_df <- dataset[!dataset$isAdded, , drop = FALSE]
    uniq_df <- base_df[!duplicated(base_df$titleMetaAnalysis), , drop = FALSE]
    uniq_df <- uniq_df[order(uniq_df$order), , drop = FALSE]
    titles <- uniq_df$titleMetaAnalysis
    n_tot <- length(titles)

    # Loop OUTSIDE jasp_step() calls so adding/reordering/removing one meta-analysis
    # never invalidates cached results for untouched meta-analyses!
    pb <- jaspNg::jasp_progress("Analyzing Cochrane meta-analyses", total = n_tot)
    for (idx in seq_len(n_tot)) {
      jaspNg::jasp_check_cancelled()
      ma_title <- titles[idx]
      sub_df <- dataset[dataset$isAdded | dataset$titleMetaAnalysis == ma_title, , drop = FALSE]
      rownames(sub_df) <- NULL
      sec_id <- paste0("ma_", idx, "_", jaspNg::jasp_slug_id(ma_title))
      .cochrane_add_section(report, sec_id, ma_title, function(sec) {
        .cochrane_emit_classical_unit(sec, sub_df, opts, outcome_kind, id_prefix = paste0("ma", idx))
      })
      pb$advance(1, message = sprintf("Analyzed %s (%d/%d)", ma_title, idx, n_tot))
    }
    pb$finish()
  } else {
    .cochrane_emit_classical_unit(report, dataset, opts, outcome_kind, id_prefix = "")
  }

  report
}

#' Classical Continuous Outcomes Cochrane Meta-Analysis (NEO R NG SDK).
#' @export
CochraneContinuousClassicalMetaAnalysis <- jaspNg::jasp_analysis(
  "CochraneContinuousClassicalMetaAnalysis",
  options    = CochraneClassicalOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .cochrane_run_classical(data, opts, outcome_kind = "continuous")
}

#' Classical Dichotomous Outcomes Cochrane Meta-Analysis (NEO R NG SDK).
#' @export
CochraneDichotomousClassicalMetaAnalysis <- jaspNg::jasp_analysis(
  "CochraneDichotomousClassicalMetaAnalysis",
  options    = CochraneClassicalOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .cochrane_run_classical(data, opts, outcome_kind = "dichotomous")
}
