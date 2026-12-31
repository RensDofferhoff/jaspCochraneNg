# Classical Cochrane Meta-Analyses (`metafor::rma`) with granular BLAKE3 CAS steps.

.cochrane_fit_rma_raw <- function(yi, sei, method_code, estimate_test, ci_level, slab = NULL) {
  yi_num  <- as.numeric(yi)
  sei_num <- as.numeric(sei)
  mods_f  <- jaspNg::jasp_safe_formula(intercept = TRUE)
  lvl     <- as.numeric(ci_level) * 100.0
  jaspNg::jasp_with_sandbox_guards(
    if (is.null(slab)) {
      metafor::rma(
        yi = yi_num, sei = sei_num, method = method_code,
        mods = mods_f, test = estimate_test, level = lvl, control = list(maxiter = 500)
      )
    } else {
      metafor::rma(
        yi = yi_num, sei = sei_num, slab = as.character(slab), method = method_code,
        mods = mods_f, test = estimate_test, level = lvl, control = list(maxiter = 500)
      )
    },
    single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
  )
}

cochrane_fit_classical_rma_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, slab, method_code, estimate_test, ci_level) {
    fit <- tryCatch(
      .cochrane_fit_rma_raw(yi, sei, method_code, estimate_test, ci_level, slab = slab),
      error = function(e) {
        jaspNg::jasp_validation_error(sprintf(
          "The metafor package could not fit the model: %s", conditionMessage(e)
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
    rs <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(stats::rstandard(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
    resid_ci <- if (!identical(method_code, "FE")) {
      tryCatch(
        jaspNg::jasp_with_sandbox_guards(
          stats::confint(fit, digits = 12, level = as.numeric(ci_level))$random,
          single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
        ),
        error = function(e) NULL
      )
    } else {
      NULL
    }

    not_na   <- as.logical(fit$not.na)
    k_used   <- as.integer(fit$k)
    z_crit   <- stats::qnorm((1.0 - as.numeric(ci_level)) / 2.0, lower.tail = FALSE)
    yi_used  <- as.numeric(fit$yi)
    vi_used  <- as.numeric(fit$vi)
    sei_used <- sqrt(vi_used)

    list(
      k             = k_used,
      p             = as.integer(fit$p),
      m             = as.integer(fit$m),
      method_code   = method_code,
      estimate_test = estimate_test,
      ci_level      = as.numeric(ci_level),
      not_na        = not_na,
      yi            = yi_used,
      vi            = vi_used,
      sei           = sei_used,
      ci_lb_study   = yi_used - z_crit * sei_used,
      ci_ub_study   = yi_used + z_crit * sei_used,
      slab          = as.character(fit$slab[not_na]),
      weights       = wt,
      QM            = as.numeric(fit$QM),
      QMp           = as.numeric(fit$QMp),
      QE            = as.numeric(fit$QE),
      QEp           = as.numeric(fit$QEp),
      beta          = as.numeric(fit$beta[1L]),
      pred          = as.numeric(pr$pred[1L]),
      pred_ci_lb    = as.numeric(pr$ci.lb[1L]),
      pred_ci_ub    = as.numeric(pr$ci.ub[1L]),
      coef_table    = list(
        estimate = as.numeric(cs$estimate),
        se       = as.numeric(cs$se),
        stat     = as.numeric(if (identical(estimate_test, "knha")) cs$tval else cs$zval),
        df       = if (identical(estimate_test, "knha") && "df" %in% names(cs)) as.numeric(cs$df) else rep(NA_real_, nrow(cs)),
        pval     = as.numeric(cs$pval),
        ci_lb    = as.numeric(cs$ci.lb),
        ci_ub    = as.numeric(cs$ci.ub)
      ),
      fitstats      = list(logLik = fs[1L], deviance = fs[2L], AIC = fs[3L], BIC = fs[4L], AICc = fs[5L]),
      vcov          = as.numeric(vc[1L, 1L]),
      tau2          = as.numeric(fit$tau2),
      se_tau2       = as.numeric(fit$se.tau2 %||% NA_real_),
      I2            = as.numeric(fit$I2 %||% NA_real_),
      H2            = as.numeric(fit$H2 %||% NA_real_),
      resid_ci      = if (!is.null(resid_ci)) {
        list(est = as.numeric(resid_ci[, 1L]), ci_lb = as.numeric(resid_ci[, 2L]), ci_ub = as.numeric(resid_ci[, 3L]))
      } else {
        NULL
      },
      rstd_z        = if (!is.null(rs)) as.numeric(rs$z) else rep(NA_real_, k_used),
      loglik_val    = as.numeric(stats::logLik(fit)[1L])
    )
  }

cochrane_classical_asymmetry_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, method_code, estimate_test, ci_level) {
    fit <- .cochrane_fit_rma_raw(yi, sei, method_code, estimate_test, ci_level)
    rk <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(metafor::ranktest(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
    rg <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(metafor::regtest(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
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
    fit <- .cochrane_fit_rma_raw(yi, sei, method_code, estimate_test, ci_level, slab = slab)
    influ <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(metafor::influence.rma.uni(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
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
      jaspNg::jasp_with_sandbox_guards(
        metafor::fsn(x = as.numeric(yi), sei = as.numeric(sei)),
        single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
      ),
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
    if (identical(method_code, "FE")) return(list(not_applicable = TRUE))
    fit <- .cochrane_fit_rma_raw(yi, sei, method_code, estimate_test, ci_level)

    vc_ci <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(stats::confint(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
    vc_lb <- NA_real_; vc_ub <- NA_real_
    if (!is.null(vc_ci) && is.matrix(vc_ci$random)) {
      vc_lb <- min(fit$tau2, vc_ci$random[1L, 2L], na.rm = TRUE)
      vc_ub <- max(0.1, fit$tau2, vc_ci$random[1L, 3L], na.rm = TRUE)
    }
    if (!is.finite(vc_lb) || !is.finite(vc_ub)) {
      se_t2 <- as.numeric(fit$se.tau2 %||% NA_real_)
      if (is.finite(se_t2)) {
        vc_lb <- max(0.0, fit$tau2 - 1.96 * se_t2)
        vc_ub <- max(0.1, fit$tau2 + 1.96 * se_t2)
      } else {
        vc_lb <- max(0.0, fit$tau2 / 4.0)
        vc_ub <- max(0.1, fit$tau2 * 4.0)
      }
    }

    vcs <- seq(vc_lb, vc_ub, length.out = 20L)
    lls <- vapply(vcs, function(v) {
      jaspNg::jasp_check_cancelled()
      r <- tryCatch(
        jaspNg::jasp_with_sandbox_guards(
          metafor::rma.uni(
            yi = fit$yi, vi = fit$vi, mods = fit$X, intercept = FALSE,
            method = fit$method, weighted = fit$weighted, test = estimate_test,
            level = fit$level, control = fit$control, tau2 = v
          ),
          single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
        ),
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
    fit <- .cochrane_fit_rma_raw(yi, sei, method_code, estimate_test, ci_level, slab = slab)
    tf <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(metafor::trimfill(fit), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(tf$error)) return(list(error = tf$error))

    pr <- stats::predict(tf)
    z_crit <- stats::qnorm((1.0 - as.numeric(ci_level)) / 2.0, lower.tail = FALSE)
    not_na <- as.logical(tf$not.na)
    yi_u <- as.numeric(tf$yi); vi_u <- as.numeric(tf$vi); sei_u <- sqrt(vi_u)
    rs <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(stats::rstandard(tf), single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )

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
  pfx <- .cochrane_make_pfx(id_prefix)
  if (!.cochrane_check_min_studies(target_report, sub_df, pfx)) return(invisible(NULL))

  es_label <- .cochrane_plot_var_label("effectSize", outcome_kind, opts$analyze_as)
  .cochrane_emit_distribution_plots(target_report, sub_df, opts, outcome_kind, pfx)

  # Pass canonical (unsorted by forestPlotOrder) vectors into the RMA fit step so toggling
  # forestPlotOrder hits CAS 100%, then apply display permutation to per-study vectors.
  method_code <- .cochrane_rma_method_code(opts$method)
  ci_lvl <- as.numeric(opts$coefficient_ci_level)
  fit <- cochrane_fit_classical_rma_step(
    yi = sub_df$effectSize, sei = sub_df$effectSizeSe, slab = sub_df$studyLabel,
    method_code = method_code, estimate_test = opts$estimate_test, ci_level = ci_lvl
  )

  kept_df <- sub_df[fit$not_na, , drop = FALSE]
  sort_perm <- .cochrane_study_order(kept_df, opts$forest_plot_order)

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
    rows    = jaspNg::jasp_df_to_rows(data.frame(
      name  = c("Omnibus test of Model Coefficients", "Test of Residual Heterogeneity"),
      qstat = c(fit$QM, fit$QE),
      df    = c(as.integer(fit$m), as.integer(fit$k - fit$p)),
      pval  = c(fit$QMp, fit$QEp),
      stringsAsFactors = FALSE
    )),
    footnotes = c(
      "p-values are approximate.",
      sprintf("The model was estimated using %s method.", opts$method)
    )
  )

  # 2. Coefficients table
  ci_overtitle <- sprintf("%s%% Confidence Interval", .cochrane_fmt_ci_pct(ci_lvl))
  ct <- fit$coef_table
  if (isTRUE(opts$coefficient_estimate)) {
    is_knha <- identical(opts$estimate_test, "knha")
    cols <- list(
      jaspNg::jasp_col("name", "",               "string"),
      jaspNg::jasp_col("est",  "Estimate",       "number"),
      jaspNg::jasp_col("se",   "Standard Error", "number")
    )
    if (is_knha) {
      cols <- c(cols, list(jaspNg::jasp_col("tval", "t", "number"), jaspNg::jasp_col("df", "df", "number")))
    } else {
      cols <- c(cols, list(jaspNg::jasp_col("zval", "z", "number")))
    }
    cols <- c(cols, list(jaspNg::jasp_col("pval", "p", "pvalue")))
    if (isTRUE(opts$coefficient_ci)) {
      cols <- c(cols, list(
        jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_overtitle),
        jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_overtitle)
      ))
    }

    row <- list(name = "intercept", est = ct$estimate[1L], se = ct$se[1L], pval = ct$pval[1L])
    if (is_knha) {
      row$tval <- ct$stat[1L]; row$df <- ct$df[1L]
    } else {
      row$zval <- ct$stat[1L]
    }
    if (isTRUE(opts$coefficient_ci)) {
      row$lower <- ct$ci_lb[1L]; row$upper <- ct$ci_ub[1L]
    }

    target_report$table(
      id        = pfx("coeff_table"),
      title     = "Coefficients",
      columns   = cols,
      rows      = list(row),
      footnotes = c(if (is_knha) "Knapp and Hartung test adjustment." else "Wald test.")
    )
  }

  # 2b. Transformed Coefficients table (Dichotomous log scales)
  if (identical(outcome_kind, "dichotomous") &&
      .cochrane_normalize_analyze_as(opts$analyze_as) %in% c("logOr", "logPor", "logRr")) {
    target_report$table(
      id      = pfx("coeff_table_exp"),
      title   = sprintf("Transformed Coefficients: %s", .cochrane_dichotomous_es_label(opts$analyze_as, exponentiated = TRUE)),
      columns = list(
        jaspNg::jasp_col("name",  "",         "string"),
        jaspNg::jasp_col("est",   "Estimate", "number"),
        jaspNg::jasp_col("lower", "Lower",    "number", overtitle = ci_overtitle),
        jaspNg::jasp_col("upper", "Upper",    "number", overtitle = ci_overtitle)
      ),
      rows    = list(list(
        name = "intercept", est = exp(ct$estimate[1L]),
        lower = exp(ct$ci_lb[1L]), upper = exp(ct$ci_ub[1L])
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
      rows    = jaspNg::jasp_df_to_rows(data.frame(
        name   = c("Log-Likelihood", "Deviance", "AIC", "BIC", "AICc"),
        method = c(fs$logLik, fs$deviance, fs$AIC, fs$BIC, fs$AICc),
        stringsAsFactors = FALSE
      ))
    )
  }

  # 4. Residual Heterogeneity Estimates table (when method != FE)
  if (isTRUE(opts$residual_parameter) && !identical(method_code, "FE")) {
    rcols <- list(
      jaspNg::jasp_col("name", "",         "string"),
      jaspNg::jasp_col("est",  "Estimate", "number")
    )
    r_df <- data.frame(
      name = c("\u03c4\u00b2", "\u03c4", "I\u00b2 (%)", "H\u00b2"),
      est  = if (!is.null(fit$resid_ci)) fit$resid_ci$est else c(fit$tau2, sqrt(max(0.0, fit$tau2)), fit$I2, fit$H2),
      stringsAsFactors = FALSE
    )
    if (isTRUE(opts$coefficient_ci)) {
      rcols <- c(rcols, list(
        jaspNg::jasp_col("lower", "Lower", "number", overtitle = ci_overtitle),
        jaspNg::jasp_col("upper", "Upper", "number", overtitle = ci_overtitle)
      ))
      r_df$lower <- if (!is.null(fit$resid_ci)) fit$resid_ci$ci_lb else rep(NA_real_, 4L)
      r_df$upper <- if (!is.null(fit$resid_ci)) fit$resid_ci$ci_ub else rep(NA_real_, 4L)
    }
    target_report$table(
      id = pfx("residual_table"), title = "Residual Heterogeneity Estimates",
      columns = rcols, rows = jaspNg::jasp_df_to_rows(r_df)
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
      yi = sub_df$effectSize, sei = sub_df$effectSizeSe,
      method_code = method_code, estimate_test = opts$estimate_test, ci_level = ci_lvl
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
      target_report$table(
        id      = pfx("reg_test_table"),
        title   = "Regression test for Funnel plot asymmetry (\"Egger's test\")",
        columns = list(
          jaspNg::jasp_col("name", "", "string"),
          jaspNg::jasp_col("test", if (identical(opts$estimate_test, "knha")) "t" else "z", "number"),
          jaspNg::jasp_col("pval", "p", "pvalue")
        ),
        rows      = list(list(name = asym$reg_pred, test = asym$reg_stat, pval = asym$reg_pval)),
        footnotes = if (!is.null(asym$reg_err)) c(asym$reg_err) else NULL
      )
    }
  }

  # 8. Influence Measures (Casewise diagnostics)
  if (isTRUE(opts$casewise_diagnostics)) {
    cw <- cochrane_classical_casewise_step(
      yi = sub_df$effectSize, sei = sub_df$effectSizeSe, slab = sub_df$studyLabel,
      method_code = method_code, estimate_test = opts$estimate_test, ci_level = ci_lvl
    )
    if (!is.null(cw$error)) {
      target_report$callout(pfx("casewise_err"), cw$error, level = "warning", title = "Influence Measures")
    } else {
      ord_cw <- if (length(cw$slab) == length(sort_perm)) sort_perm else seq_along(cw$slab)
      infl_flag <- !is.na(cw$is_infl[ord_cw]) & cw$is_infl[ord_cw]
      cw_df <- data.frame(
        name   = ifelse(infl_flag, paste0(cw$slab[ord_cw], "*"), cw$slab[ord_cw]),
        sdRes  = cw$rstudent[ord_cw],
        dfFits = cw$dffits[ord_cw],
        cook   = cw$cook_d[ord_cw],
        cov    = cw$cov_r[ord_cw],
        tau2   = cw$tau2_del[ord_cw],
        QE     = cw$QE_del[ord_cw],
        hat    = cw$hat[ord_cw],
        weight = cw$weight[ord_cw],
        stringsAsFactors = FALSE
      )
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
        rows      = jaspNg::jasp_df_to_rows(cw_df),
        footnotes = if (any(infl_flag)) c("Cases marked with * are influential.") else NULL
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

  # 10. Plots (Forest, Funnel, Diagnostics, Profile, Trim-Fill)
  any_plot <- isTRUE(opts$forest_plot) || isTRUE(opts$funnel_plot) ||
    isTRUE(opts$profile_plot) || isTRUE(opts$diagnostic_plot) || isTRUE(opts$trim_fill_analysis)
  if (any_plot) {
    .cochrane_add_section(target_report, pfx("plots"), "Plots", function(sec) {
      summary_lbl <- if (identical(method_code, "FE")) "FE Model" else "RE Model"

      if (isTRUE(opts$forest_plot)) {
        fw <- max(520L, opts$plot_width)
        fh <- max(220L, min(900L, 26L * (fit$k + 1L) + 60L))
        spec_f <- .cochrane_plot_classical_forest(
          study_labels = fit$slab[sort_perm], yi = fit$yi[sort_perm],
          ci_lo = fit$ci_lb_study[sort_perm], ci_hi = fit$ci_ub_study[sort_perm],
          weights_pct = fit$weights[sort_perm], is_added = kept_df$isAdded[sort_perm],
          summary_label = summary_lbl, summary_est = fit$pred,
          summary_lo = fit$pred_ci_lb, summary_hi = fit$pred_ci_ub,
          x_label = es_label, show_labels = opts$forest_plot_label, width = fw
        )
        sec$plot(pfx("forest_plot"), "Forest Plot", spec_f, width = fw, height = fh)
      }

      if (isTRUE(opts$funnel_plot)) {
        fh <- max(340L, opts$plot_height)
        spec_fun <- .cochrane_plot_funnel(
          yi = fit$yi, sei = fit$sei, study_labels = fit$slab, refline = fit$beta,
          ci_level = ci_lvl, x_label = es_label, width = opts$plot_width, height = fh
        )
        sec$plot(pfx("funnel_plot"), "Funnel Plot", spec_fun, width = opts$plot_width, height = fh)
      }

      if (isTRUE(opts$diagnostic_plot)) {
        .cochrane_add_section(sec, pfx("diagnostic_plots"), "Diagnostic Plots", function(dsec) {
          rh <- max(320L, opts$plot_height)
          spec_rad <- .cochrane_plot_radial(
            yi = fit$yi, vi = fit$vi, study_labels = fit$slab, beta = fit$beta,
            tau2 = fit$tau2, ci_level = ci_lvl, is_fe = identical(method_code, "FE"),
            width = opts$plot_width, height = rh
          )
          if (!is.null(spec_rad)) dsec$plot(pfx("radial_plot"), "Radial Plot", spec_rad, width = opts$plot_width, height = rh)

          if (isTRUE(opts$diagnostic_qq_plot)) {
            z_ok <- fit$rstd_z[is.finite(fit$rstd_z)]
            if (length(z_ok) >= 2L) {
              spec_qq <- jaspGraphsNg::jg_qq_plot(
                residuals = z_ok, x_label = "Theoretical Quantiles", y_label = "Sample Quantiles",
                standardize = FALSE, ci_level = ci_lvl, selectable = FALSE,
                width = opts$plot_width, height = opts$plot_height
              )
              dsec$plot(pfx("qq_plot"), "Normal Q-Q Plot", spec_qq, width = opts$plot_width, height = opts$plot_height)
            }
          } else {
            spec_sr <- .cochrane_plot_stand_resid(
              z_resid = fit$rstd_z[sort_perm], study_labels = fit$slab[sort_perm],
              width = opts$plot_width, height = opts$plot_height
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
          yi = sub_df$effectSize, sei = sub_df$effectSizeSe,
          method_code = method_code, estimate_test = opts$estimate_test, ci_level = ci_lvl
        )
        if (isTRUE(prof$not_applicable)) {
          sec$callout(
            pfx("profile_fe_note"),
            "Profile likelihood plot for \u03c4\u00b2 is not applicable to Fixed Effects models.",
            level = "info", title = "Log-Likelihood for \u03c4\u00b2"
          )
        } else {
          spec_pr <- .cochrane_plot_profile(
            tau2_grid = prof$tau2_grid, ll_grid = prof$ll_grid,
            est_tau2 = prof$est_tau2, est_ll = prof$est_ll,
            is_reml = prof$is_reml, width = opts$plot_width, height = opts$plot_height
          )
          if (!is.null(spec_pr)) {
            sec$plot(pfx("profile_plot"), "Log-Likelihood for \u03c4\u00b2", spec_pr,
                     width = opts$plot_width, height = opts$plot_height)
          }
        }
      }

      if (isTRUE(opts$trim_fill_analysis)) {
        tf <- cochrane_classical_trimfill_step(
          yi = sub_df$effectSize, sei = sub_df$effectSizeSe, slab = sub_df$studyLabel,
          method_code = method_code, estimate_test = opts$estimate_test, ci_level = ci_lvl
        )
        if (!is.null(tf$error)) {
          sec$callout(pfx("trim_fill_err"), tf$error, level = "warning", title = "Trim-Fill Analysis")
        } else {
          .cochrane_add_section(sec, pfx("trim_fill"), "Trim-Fill Analysis", function(tfsec) {
            tfsec$table(
              id      = pfx("trim_fill_summary"),
              title   = "Trim-Fill Summary",
              columns = list(
                jaspNg::jasp_col("side",  "Side",              "string"),
                jaspNg::jasp_col("k0",    "Imputed Studies",   "int"),
                jaspNg::jasp_col("est",   "Adjusted Estimate", "number"),
                jaspNg::jasp_col("se",    "Standard Error",    "number"),
                jaspNg::jasp_col("pval",  "p",                 "pvalue"),
                jaspNg::jasp_col("lower", "Lower",             "number", overtitle = ci_overtitle),
                jaspNg::jasp_col("upper", "Upper",             "number", overtitle = ci_overtitle)
              ),
              rows    = list(list(
                side = if (nzchar(tf$side)) tf$side else "none", k0 = as.integer(tf$k0),
                est = tf$pred, se = tf$se, pval = tf$pval, lower = tf$pred_ci_lb, upper = tf$pred_ci_ub
              ))
            )

            fw <- max(520L, opts$plot_width)
            fh <- max(220L, min(900L, 26L * (tf$k + 1L) + 60L))
            spec_tf_forest <- .cochrane_plot_classical_forest(
              study_labels = tf$slab, yi = tf$yi, ci_lo = tf$ci_lb, ci_hi = tf$ci_ub,
              weights_pct = tf$weights, is_added = tf$fill,
              summary_label = summary_lbl, summary_est = tf$pred,
              summary_lo = tf$pred_ci_lb, summary_hi = tf$pred_ci_ub,
              x_label = es_label, show_labels = opts$forest_plot_label,
              group_labels = c("Observed", "Imputed (Trim-Fill)"), width = fw
            )
            tfsec$plot(pfx("trim_fill_forest"), "Trim-Fill Forest Plot", spec_tf_forest, width = fw, height = fh)

            fun_h <- max(340L, opts$plot_height)
            spec_tf_funnel <- .cochrane_plot_funnel(
              yi = tf$yi, sei = tf$sei, study_labels = tf$slab, refline = tf$beta,
              ci_level = ci_lvl, is_imputed = tf$fill, x_label = es_label,
              width = opts$plot_width, height = fun_h
            )
            tfsec$plot(pfx("trim_fill_funnel"), "Trim-Fill Funnel Plot", spec_tf_funnel,
                       width = opts$plot_width, height = fun_h)
          })
        }
      }
    })
  }

  invisible(NULL)
}

.cochrane_run_classical <- function(data, opts, outcome_kind = c("continuous", "dichotomous")) {
  .cochrane_run_analysis(
    data           = data,
    opts           = opts,
    outcome_kind   = outcome_kind,
    unit_fn        = .cochrane_emit_classical_unit,
    progress_label = "Analyzing Cochrane meta-analyses"
  )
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
