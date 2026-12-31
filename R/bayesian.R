# Bayesian Cochrane Meta-Analyses (`metaBMA::meta_bma` / `meta_ordered`, pinned `cores = 1L`)
# with granular BLAKE3 CAS steps and zero external pointers in cached state.

# Pack ONLY statistical/prior/MCMC/seed fields into a plain list so toggling any
# display/BF/plot option preserves a 100% CAS warm hit without re-running Stan.
.cochrane_bma_fit_config <- function(opts) {
  list(
    model                 = as.character(opts$model)[1L],
    constrained_direction = as.character(opts$constrained_random_direction)[1L],
    prior_models          = c(
      as.numeric(opts$prior_model_probability_fixed_null),
      as.numeric(opts$prior_model_probability_fixed_alternative),
      as.numeric(opts$prior_model_probability_random_null),
      as.numeric(opts$prior_model_probability_random_alternative)
    ),
    prior_effect_size     = as.character(opts$prior_effect_size)[1L],
    cauchy_location       = as.numeric(opts$cauchy_location),
    cauchy_scale          = as.numeric(opts$cauchy_scale),
    normal_mean           = as.numeric(opts$normal_mean),
    normal_sd             = as.numeric(opts$normal_sd),
    t_location            = as.numeric(opts$t_location),
    t_scale               = as.numeric(opts$t_scale),
    t_df                  = as.numeric(opts$t_df),
    trunc_lower           = isTRUE(opts$truncation_lower_bound),
    trunc_lower_val       = as.numeric(opts$truncation_lower_bound_value),
    trunc_upper           = isTRUE(opts$truncation_upper_bound),
    trunc_upper_val       = as.numeric(opts$truncation_upper_bound_value),
    prior_standard_error  = as.character(opts$prior_standard_error)[1L],
    inv_gamma_shape       = as.numeric(opts$inverse_gamma_shape),
    inv_gamma_scale       = as.numeric(opts$inverse_gamma_scale),
    half_t_scale          = as.numeric(opts$half_t_scale),
    half_t_df             = as.numeric(opts$half_t_df),
    bf_comp               = as.character(opts$bayes_factor_computation)[1L],
    bridge_samples        = as.integer(opts$bridge_sampling_samples),
    samples               = as.integer(opts$samples),
    chains                = as.integer(opts$chains),
    set_seed              = isTRUE(opts$set_seed),
    seed                  = as.integer(opts$seed)
  )
}

.cochrane_build_bma_priors <- function(cfg) {
  lower_es <- if (isTRUE(cfg$trunc_lower)) cfg$trunc_lower_val else -Inf
  upper_es <- if (isTRUE(cfg$trunc_upper)) cfg$trunc_upper_val else Inf
  if (lower_es >= upper_es) {
    jaspNg::jasp_validation_error("The prior lower bound is not smaller than the upper bound.")
  }

  if (identical(cfg$prior_effect_size, "cauchy")) {
    fam_es <- "t"; par_es <- c(cfg$cauchy_location, cfg$cauchy_scale, 1.0)
  } else if (identical(cfg$prior_effect_size, "normal")) {
    fam_es <- "norm"; par_es <- c(cfg$normal_mean, cfg$normal_sd)
  } else {
    fam_es <- "t"; par_es <- c(cfg$t_location, cfg$t_scale, cfg$t_df)
  }

  if (identical(cfg$prior_standard_error, "inverseGamma")) {
    fam_se <- "invgamma"; par_se <- c(cfg$inv_gamma_shape, cfg$inv_gamma_scale)
  } else {
    fam_se <- "t"; par_se <- c(0.0, cfg$half_t_scale, cfg$half_t_df)
  }

  d_prior   <- metaBMA::prior(fam_es, par_es, lower_es, upper_es)
  tau_prior <- metaBMA::prior(fam_se, par_se, 0.0)

  if (identical(cfg$model, "constrainedRandom")) {
    if (identical(cfg$constrained_direction, "positive") && any(d_prior(seq(-1.0, -1e-5, by = 0.001)) > 0)) {
      jaspNg::jasp_validation_error("Your prior contains negative values.")
    }
    if (identical(cfg$constrained_direction, "negative") && any(d_prior(seq(1e-5, 1.0, by = 0.001)) > 0)) {
      jaspNg::jasp_validation_error("Your prior contains positive values.")
    }
  }

  list(d = d_prior, tau = tau_prior, lower_es = lower_es, upper_es = upper_es)
}

.cochrane_bma_prior_grid <- function(prior_fn, type = c("ES", "SE"),
                                     model = "averaging", constrained_direction = "positive") {
  type <- match.arg(type)
  par <- as.numeric(attr(prior_fn, "param"))
  p1 <- par[1L]; p2 <- par[2L]
  if (identical(type, "ES")) {
    xlim_left <- p1 - 5.0 * p2; xlim_right <- p1 + 5.0 * p2
    if (identical(model, "constrainedRandom") && identical(constrained_direction, "positive")) xlim_left <- 0.0
    if (identical(model, "constrainedRandom") && identical(constrained_direction, "negative")) xlim_right <- 0.0
  } else {
    xlim_left <- 0.0; xlim_right <- max(0.5, p1 + 5.0 * p2)
  }
  x <- seq(xlim_left - 0.05, xlim_right + 0.05, length.out = 300L)
  y <- tryCatch(as.numeric(prior_fn(x)), error = function(e) rep(0.0, length(x)))
  y[!is.finite(y)] <- 0.0
  list(x = x, y = y)
}

.cochrane_bma_calc_bf_heterogeneity <- function(prior_models, posterior_models, logml = NULL) {
  post_r  <- as.numeric(posterior_models["random_H0"] + posterior_models["random_H1"])
  post_f  <- as.numeric(posterior_models["fixed_H0"]  + posterior_models["fixed_H1"])
  prior_r <- as.numeric(prior_models[3L] + prior_models[4L])
  prior_f <- as.numeric(prior_models[1L] + prior_models[2L])
  prior_odds <- prior_r / prior_f

  if (is.finite(post_r) && is.finite(post_f) && post_f > 0 && post_r > 0 && is.finite(prior_odds) && prior_odds > 0) {
    bf <- (post_r / post_f) / prior_odds
    return(list(bf = bf, log_bf = log(bf)))
  }
  if (!is.null(logml) && length(logml) >= 4L && all(is.finite(logml[1:4]))) {
    lp_f <- jaspBayesNg::jb_logaddexp(log(prior_models[1L]) + logml["fixed_H0"],  log(prior_models[2L]) + logml["fixed_H1"])
    lp_r <- jaspBayesNg::jb_logaddexp(log(prior_models[3L]) + logml["random_H0"], log(prior_models[4L]) + logml["random_H1"])
    log_bf <- as.numeric((lp_r - lp_f) - log(prior_odds))
    return(list(bf = jaspBayesNg::jb_safe_exp(log_bf), log_bf = log_bf))
  }
  list(bf = NA_real_, log_bf = NA_real_)
}

.cochrane_bma_model_row_key <- function(model) {
  switch(as.character(model)[1L],
    "constrainedRandom" = "ordered", "averaging" = "averaged", "random" = "random", "fixed"
  )
}

.cochrane_bma_model_prob_spec <- function(mod_type) {
  switch(as.character(mod_type)[1L],
    "fixed"             = list(idx = 1:2, keys = c("fixed_H0", "fixed_H1"),
                               labels = c("Fixed H\u2080", "Fixed H\u2081")),
    "random"            = list(idx = 3:4, keys = c("random_H0", "random_H1"),
                               labels = c("Random H\u2080", "Random H\u2081")),
    "constrainedRandom" = list(idx = 1:4, keys = NULL,
                               labels = c("Fixed H\u2080", "Fixed H\u2081", "Ordered H\u2081", "Random H\u2081")),
    list(idx = 1:4, keys = c("fixed_H0", "fixed_H1", "random_H0", "random_H1"),
         labels = c("Fixed H\u2080", "Fixed H\u2081", "Random H\u2080", "Random H\u2081"))
  )
}

.cochrane_bma_dstudy <- function(fit, mod_type) {
  if (identical(mod_type, "constrainedRandom")) {
    list(mean = fit$ordered$dstudy_mean, lo = fit$ordered$dstudy_lo,
         hi = fit$ordered$dstudy_hi, se = fit$ordered$dstudy_se)
  } else {
    fit$random_dstudy
  }
}

.cochrane_bma_eval_density_grid <- function(anchor, half_width, post_fn, prior_fn,
                                            lower_clip = -Inf, upper_clip = Inf, n = 401L) {
  lo <- max(lower_clip, anchor - half_width)
  hi <- min(upper_clip, anchor + half_width)
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) { lo <- -2.0; hi <- 2.0 }
  x <- seq(lo, hi, length.out = as.integer(n))
  y_post  <- tryCatch(as.numeric(post_fn(x)),  error = function(e) rep(0.0, length(x)))
  y_prior <- tryCatch(as.numeric(prior_fn(x)), error = function(e) rep(0.0, length(x)))
  y_post[!is.finite(y_post)]   <- 0.0
  y_prior[!is.finite(y_prior)] <- 0.0
  list(
    x         = x,
    y_post    = y_post,
    y_prior   = y_prior,
    prior_at0 = tryCatch(as.numeric(prior_fn(0.0)), error = function(e) NA_real_),
    post_at0  = tryCatch(as.numeric(post_fn(0.0)),  error = function(e) NA_real_)
  )
}

.cochrane_bma_fit_raw <- function(yi, sei, cfg, priors) {
  is_ordered <- identical(cfg$model, "constrainedRandom")
  logml      <- if (identical(cfg$bf_comp, "bridgeSampling")) "stan" else "integrate"
  logml_iter <- if (identical(cfg$bf_comp, "bridgeSampling")) cfg$bridge_samples else 5000L
  stan_seed  <- if (isTRUE(cfg$set_seed)) cfg$seed else sample.int(.Machine$integer.max, 1L)

  jaspNg::jasp_with_optional_seed(cfg$set_seed, cfg$seed, {
    tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        if (!is_ordered) {
          metaBMA::meta_bma(
            y = yi, SE = sei, prior = cfg$prior_models, d = priors$d, tau = priors$tau,
            logml = logml, logml_iter = logml_iter, iter = cfg$samples, chains = cfg$chains,
            cores = 1L, seed = stan_seed, refresh = 0L, silent_stan = TRUE
          )
        } else {
          metaBMA::meta_ordered(
            y = yi, SE = sei, d = priors$d, tau = priors$tau,
            iter = cfg$samples, chains = cfg$chains,
            cores = 1L, seed = stan_seed, refresh = 0L, silent_stan = TRUE
          )
        },
        single_core = TRUE, null_device = TRUE, quiet = TRUE, suppress_warnings = TRUE
      ),
      error = function(e) {
        prefix <- if (is_ordered) {
          "The constrained random-effects model could not be fit (%s)."
        } else {
          "The Bayesian meta-analysis model could not be fit (%s)."
        }
        jaspNg::jasp_validation_error(sprintf(
          paste(prefix, "Please check that at least 2 valid studies are present and that any truncated prior is consistent with the data."),
          conditionMessage(e)
        ))
      }
    )
  })
}

# Pure CAS-cached step: returns ONLY plain R numerics/matrices/lists (NO stanfit externalptrs!).
cochrane_fit_bma_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, cfg) {
    yi <- as.numeric(yi); sei <- as.numeric(sei)
    ok <- is.finite(yi) & is.finite(sei) & sei > 0
    if (sum(ok) < 2L) {
      jaspNg::jasp_validation_error("At least two studies with finite effect sizes and positive standard errors are required.")
    }
    yi <- yi[ok]; sei <- sei[ok]

    if (identical(cfg$model, "constrainedRandom")) {
      if (identical(cfg$constrained_direction, "positive") && all(yi < 0)) {
        jaspNg::jasp_validation_error("No positive effect sizes found for positive constrained random effects model.")
      }
      if (identical(cfg$constrained_direction, "negative") && all(yi > 0)) {
        jaspNg::jasp_validation_error("No negative effect sizes found for negative constrained random effects model.")
      }
    } else if (all(cfg$prior_models == 0)) {
      jaspNg::jasp_validation_error("You cannot set all the prior model probabilities to zero.")
    }

    priors <- .cochrane_build_bma_priors(cfg)
    jaspNg::jasp_check_cancelled()
    res <- .cochrane_bma_fit_raw(yi, sei, cfg, priors)

    # Extract compact serializable summaries & density grids (zero Stan external pointers!)
    k <- length(yi)
    dstudy_idx <- seq.int(3L, length.out = k)
    extract_stan_dstudy <- function(stanfit_obj) {
      sm <- jaspNg::jasp_with_sandbox_guards(
        rstan::summary(stanfit_obj)$summary,
        single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
      )
      list(
        mean = as.numeric(sm[dstudy_idx, "mean"]),
        lo   = as.numeric(sm[dstudy_idx, "2.5%"]),
        hi   = as.numeric(sm[dstudy_idx, "97.5%"]),
        se   = as.numeric(sm[dstudy_idx, "se_mean"])
      )
    }

    rand_dstudy <- extract_stan_dstudy(res$meta$random$stanfit_dstudy)
    anchor_bma <- as.numeric(res$estimates[.cochrane_bma_model_row_key(if (identical(cfg$model, "constrainedRandom")) "constrainedRandom" else "averaging"), 1L])
    anchor_tau <- as.numeric(res$meta$random$estimates["tau", "mean"])

    ordered_out <- NULL
    if (identical(cfg$model, "constrainedRandom")) {
      ord_ds <- extract_stan_dstudy(res$meta$ordered$stanfit_dstudy)
      ord_est <- res$meta$ordered$estimates
      anchor_ord <- as.numeric(ord_est["tau", "mean"])
      x_ord_lo <- if (identical(cfg$constrained_direction, "positive")) -0.05 else anchor_ord - 4.0
      x_ord_hi <- if (identical(cfg$constrained_direction, "positive")) anchor_ord + 4.0 else 0.05
      ordered_out <- list(
        estimates   = as.matrix(ord_est),
        dstudy_mean = ord_ds$mean,
        dstudy_lo   = ord_ds$lo,
        dstudy_hi   = ord_ds$hi,
        dstudy_se   = ord_ds$se,
        d_grid      = .cochrane_bma_eval_density_grid(
          anchor = 0.5 * (x_ord_lo + x_ord_hi), half_width = 0.5 * (x_ord_hi - x_ord_lo),
          post_fn = res$meta$ordered$posterior_d, prior_fn = res$meta$ordered$prior_d,
          lower_clip = x_ord_lo, upper_clip = x_ord_hi
        ),
        tau_grid    = .cochrane_bma_eval_density_grid(
          anchor = max(0.0, anchor_ord), half_width = max(2.0, anchor_ord + 2.0),
          post_fn = res$meta$ordered$posterior_tau, prior_fn = res$meta$ordered$prior_tau,
          lower_clip = -0.05, upper_clip = anchor_ord + 4.0
        )
      )
    }

    list(
      ok_mask          = ok,
      k                = k,
      yi               = yi,
      sei              = sei,
      model            = cfg$model,
      bma_estimates    = as.matrix(res$estimates),
      fixed_estimates  = as.matrix(res$meta$fixed$estimates),
      random_estimates = as.matrix(res$meta$random$estimates),
      random_dstudy    = rand_dstudy,
      ordered          = ordered_out,
      logml            = as.numeric(res$logml),
      logml_names      = names(res$logml),
      prior_models     = as.numeric(res$prior_models),
      posterior_models = as.numeric(res$posterior_models),
      posterior_names  = names(res$posterior_models),
      bf_matrix        = as.matrix(res$BF),
      inclusion_bf     = if (!is.null(res$inclusion)) as.numeric(res$inclusion$incl.BF) else NA_real_,
      fixed_bf         = if (!is.null(res$meta$fixed$BF)) as.matrix(res$meta$fixed$BF) else NULL,
      random_bf        = if (!is.null(res$meta$random$BF)) as.matrix(res$meta$random$BF) else NULL,
      bma_d_grid       = .cochrane_bma_eval_density_grid(anchor_bma, 2.0, res$posterior_d, res$meta$fixed$prior_d),
      fixed_d_grid     = .cochrane_bma_eval_density_grid(as.numeric(res$meta$fixed$estimates["d", 1L]), 2.0, res$meta$fixed$posterior_d, res$meta$fixed$prior_d),
      random_d_grid    = .cochrane_bma_eval_density_grid(as.numeric(res$meta$random$estimates["d", 1L]), 2.0, res$meta$random$posterior_d, res$meta$random$prior_d),
      random_tau_grid  = .cochrane_bma_eval_density_grid(
        anchor = max(0.0, anchor_tau), half_width = max(2.0, anchor_tau + 2.0),
        post_fn = res$meta$random$posterior_tau, prior_fn = res$meta$random$prior_tau,
        lower_clip = -0.05, upper_clip = anchor_tau + 4.0
      )
    )
  }

cochrane_bma_sequential_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(full_fit, cfg) {
    yi <- full_fit$yi; sei <- full_fit$sei; n <- length(yi)
    priors <- .cochrane_build_bma_priors(cfg)

    # Deterministic grid integration for prior summary (step 1)
    gx <- seq(-10.0, 10.0, length.out = 20001L)
    gd <- tryCatch(as.numeric(priors$d(gx)), error = function(e) rep(0.0, length(gx)))
    gd[!is.finite(gd) | gd < 0] <- 0.0
    if (sum(gd) > 0) {
      w <- gd / sum(gd)
      prior_mean <- sum(gx * w)
      pq <- jaspBayesNg::jb_weighted_quantiles(gx, gd, c(0.025, 0.975))
      prior_lo <- pq[1L]; prior_hi <- pq[2L]
    } else {
      prior_mean <- 0.0; prior_lo <- -1.96; prior_hi <- 1.96
    }

    mean_v  <- numeric(n); lo_v <- numeric(n); hi_v <- numeric(n)
    bf_es   <- rep(1.0, n); lbf_es <- rep(0.0, n)
    bf_se   <- rep(1.0, n); lbf_se <- rep(0.0, n)
    pmp_mat <- matrix(NA_real_, nrow = n, ncol = length(full_fit$prior_models))

    mean_v[1L] <- prior_mean; lo_v[1L] <- prior_lo; hi_v[1L] <- prior_hi
    pmp_mat[1L, ] <- full_fit$prior_models

    row_key <- .cochrane_bma_model_row_key(cfg$model)
    extract_step_metrics <- function(est_mat, bf_mat, incl_bf, p_prior, p_post, logml_vec, logml_nms) {
      if (!is.null(logml_nms)) names(logml_vec) <- logml_nms
      post_named <- if (is.null(names(p_post))) stats::setNames(p_post, logml_nms) else p_post
      diff_ml <- function(a, b, fb) if (!is.null(logml_vec)) as.numeric(logml_vec[a] - logml_vec[b]) else log(fb)

      if (identical(cfg$model, "averaging")) {
        b1 <- as.numeric(incl_bf); lb1 <- if (is.finite(b1) && b1 > 0) log(b1) else NA_real_
        het <- .cochrane_bma_calc_bf_heterogeneity(p_prior, post_named, logml_vec)
        b2 <- het$bf; lb2 <- het$log_bf
      } else if (identical(cfg$model, "fixed")) {
        b1 <- as.numeric(bf_mat["fixed_H1", "fixed_H0"]); lb1 <- diff_ml("fixed_H1", "fixed_H0", b1)
        b2 <- 1.0; lb2 <- 0.0
      } else if (identical(cfg$model, "random")) {
        b1 <- as.numeric(bf_mat["random_H1", "random_H0"]); lb1 <- diff_ml("random_H1", "random_H0", b1)
        b2 <- as.numeric(bf_mat["random_H1", "fixed_H1"]);  lb2 <- diff_ml("random_H1", "fixed_H1", b2)
      } else {
        b1 <- as.numeric(bf_mat["ordered", "null"]);  lb1 <- diff_ml("ordered", "null", b1)
        b2 <- as.numeric(bf_mat["ordered", "fixed"]); lb2 <- diff_ml("ordered", "fixed", b2)
      }

      list(
        mean = as.numeric(est_mat[row_key, "mean"]),
        lo = as.numeric(est_mat[row_key, "2.5%"]), hi = as.numeric(est_mat[row_key, "97.5%"]),
        bf_es = b1, lbf_es = lb1, bf_se = b2, lbf_se = lb2, post = as.numeric(p_post)
      )
    }

    store_step <- function(idx, m) {
      mean_v[idx] <<- m$mean; lo_v[idx] <<- m$lo; hi_v[idx] <<- m$hi
      bf_es[idx]  <<- m$bf_es; lbf_es[idx] <<- m$lbf_es
      bf_se[idx]  <<- m$bf_se; lbf_se[idx] <<- m$lbf_se
      pmp_mat[idx, ] <<- m$post
    }

    if (n > 2L) {
      for (i in 2L:(n - 1L)) {
        jaspNg::jasp_check_cancelled()
        sub_res <- .cochrane_bma_fit_raw(yi[seq_len(i)], sei[seq_len(i)], cfg, priors)
        store_step(i, extract_step_metrics(
          sub_res$estimates, sub_res$BF,
          if (!is.null(sub_res$inclusion)) sub_res$inclusion$incl.BF else NA_real_,
          sub_res$prior_models, sub_res$posterior_models, sub_res$logml, names(sub_res$logml)
        ))
      }
    }

    # Final step n reuses full_fit
    store_step(n, extract_step_metrics(
      full_fit$bma_estimates, full_fit$bf_matrix, full_fit$inclusion_bf,
      full_fit$prior_models, stats::setNames(full_fit$posterior_models, full_fit$posterior_names),
      full_fit$logml, full_fit$logml_names
    ))

    list(mean = mean_v, lo = lo_v, hi = hi_v, bf_es = bf_es, lbf_es = lbf_es,
         bf_se = bf_se, lbf_se = lbf_se, pmp_mat = pmp_mat)
  }

# ── Emit Bayesian Prior Plots (works even before selecting a meta-analysis) ──

.cochrane_emit_bma_prior_plots <- function(target_report, opts, id_prefix = "") {
  if (!isTRUE(opts$prior_plot)) return(invisible(NULL))
  pfx <- .cochrane_make_pfx(id_prefix)
  cfg <- .cochrane_bma_fit_config(opts)
  priors <- .cochrane_build_bma_priors(cfg)

  .cochrane_add_section(target_report, pfx("prior_plots"), "Prior", function(psec) {
    g_es <- .cochrane_bma_prior_grid(priors$d, "ES", cfg$model, cfg$constrained_direction)
    sp_es <- .cochrane_plot_bma_prior(
      x = g_es$x, density = g_es$y, parameter_label = "Effect size \u03bc",
      zero_line = TRUE, width = opts$plot_width, height = opts$plot_height
    )
    if (!is.null(sp_es)) psec$plot(pfx("prior_es_plot"), "Effect Size", sp_es, width = opts$plot_width, height = opts$plot_height)

    if (!identical(cfg$model, "fixed")) {
      g_se <- .cochrane_bma_prior_grid(priors$tau, "SE", cfg$model, cfg$constrained_direction)
      sp_se <- .cochrane_plot_bma_prior(
        x = g_se$x, density = g_se$y, parameter_label = "Heterogeneity \u03c4",
        zero_line = FALSE, width = opts$plot_width, height = opts$plot_height
      )
      if (!is.null(sp_se)) psec$plot(pfx("prior_se_plot"), "Heterogeneity", sp_se, width = opts$plot_width, height = opts$plot_height)
    }
  })
  invisible(NULL)
}

.cochrane_emit_bma_pp_plot <- function(ppsec, id, title, primary_g, param_label,
                                       extra_grids, mean_est, cri, bf_val, opts) {
  keep_g <- primary_g$y_post > 1e-4
  if (sum(keep_g) < 5L) keep_g <- rep(TRUE, length(primary_g$x))
  xg <- primary_g$x[keep_g]
  yp <- primary_g$y_post[keep_g]
  y0 <- primary_g$y_prior[keep_g]

  extra_curves <- NULL
  if (length(extra_grids) > 0L) {
    extra_curves <- list()
    for (nm in names(extra_grids)) {
      eg <- extra_grids[[nm]]
      ke <- eg$x >= min(xg) & eg$x <= max(xg)
      if (sum(ke) >= 2L) extra_curves[[nm]] <- data.frame(x = eg$x[ke], density = eg$y_post[ke])
    }
    if (length(extra_curves) == 0L) extra_curves <- NULL
  }

  lbf_val <- if (is.finite(bf_val) && bf_val > 0) log(bf_val) else NA_real_
  spec <- .cochrane_plot_bma_prior_posterior(
    x                    = xg,
    prior_density        = y0,
    posterior_density    = yp,
    parameter_label      = param_label,
    extra_curves         = extra_curves,
    show_additional_info = opts$prior_posterior_additional_info,
    show_cri             = opts$prior_posterior_ci,
    bf10                 = bf_val,
    log_bf10             = lbf_val,
    bf_type              = opts$bayes_factor_type,
    mean_est             = mean_est,
    ci_lower             = cri[1L],
    ci_upper             = cri[2L],
    width                = opts$plot_width,
    height               = opts$plot_height
  )
  if (!is.null(spec)) ppsec$plot(id, title, spec, width = opts$plot_width, height = opts$plot_height)
}

# ── Emit Bayesian Tables & Plots for a Single Subset (Pooled or Individual) ──

.cochrane_emit_bayesian_unit <- function(target_report, sub_df, opts, outcome_kind, id_prefix = "") {
  pfx <- .cochrane_make_pfx(id_prefix)
  if (!.cochrane_check_min_studies(target_report, sub_df, pfx)) return(invisible(NULL))

  .cochrane_emit_distribution_plots(target_report, sub_df, opts, outcome_kind, pfx)

  bma_cfg <- .cochrane_bma_fit_config(opts)
  fit <- cochrane_fit_bma_step(yi = sub_df$effectSize, sei = sub_df$effectSizeSe, cfg = bma_cfg)

  kept_df     <- sub_df[fit$ok_mask, , drop = FALSE]
  post_named  <- stats::setNames(fit$posterior_models, fit$posterior_names)
  logml_named <- stats::setNames(fit$logml, fit$logml_names)
  mod_type    <- bma_cfg$model

  # 1. Posterior Estimates per Model table
  mu_sym <- "\u03bc"; tau_sym <- "\u03c4"
  bf_title <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type)

  if (identical(mod_type, "averaging")) {
    het_bf     <- .cochrane_bma_calc_bf_heterogeneity(fit$prior_models, post_named, logml_named)
    row_models <- c("Fixed effects", "Random effects", "Random effects", "Averaged", "Averaged")
    row_params <- c(mu_sym, mu_sym, tau_sym, mu_sym, tau_sym)
    row_mean   <- c(fit$bma_estimates["fixed", "mean"], fit$bma_estimates["random", "mean"],
                    fit$random_estimates["tau", "mean"], fit$bma_estimates["averaged", "mean"], NA_real_)
    row_sd     <- c(fit$bma_estimates["fixed", "sd"], fit$bma_estimates["random", "sd"],
                    fit$random_estimates["tau", "sd"], fit$bma_estimates["averaged", "sd"], NA_real_)
    row_lo     <- c(fit$bma_estimates["fixed", "2.5%"], fit$bma_estimates["random", "2.5%"],
                    fit$random_estimates["tau", "2.5%"], fit$bma_estimates["averaged", "2.5%"], NA_real_)
    row_hi     <- c(fit$bma_estimates["fixed", "97.5%"], fit$bma_estimates["random", "97.5%"],
                    fit$random_estimates["tau", "97.5%"], fit$bma_estimates["averaged", "97.5%"], NA_real_)
    row_bf10   <- c(fit$bf_matrix["fixed_H1", "fixed_H0"], fit$bf_matrix["random_H1", "random_H0"],
                    fit$bf_matrix["random_H1", "fixed_H1"], fit$inclusion_bf, het_bf$bf)
    is_mu_row  <- c(TRUE, TRUE, FALSE, TRUE, FALSE)
  } else if (identical(mod_type, "random")) {
    row_models <- c("Random effects", "Random effects")
    row_params <- c(mu_sym, tau_sym)
    row_mean   <- as.numeric(fit$random_estimates[c("d", "tau"), "mean"])
    row_sd     <- as.numeric(fit$random_estimates[c("d", "tau"), "sd"])
    row_lo     <- as.numeric(fit$random_estimates[c("d", "tau"), "2.5%"])
    row_hi     <- as.numeric(fit$random_estimates[c("d", "tau"), "97.5%"])
    row_bf10   <- c(fit$bf_matrix["random_H1", "random_H0"], fit$bf_matrix["random_H1", "fixed_H1"])
    is_mu_row  <- c(TRUE, FALSE)
  } else if (identical(mod_type, "fixed")) {
    row_models <- c("Fixed effects")
    row_params <- c(mu_sym)
    row_mean   <- as.numeric(fit$fixed_estimates["d", "mean"])
    row_sd     <- as.numeric(fit$fixed_estimates["d", "sd"])
    row_lo     <- as.numeric(fit$fixed_estimates["d", "2.5%"])
    row_hi     <- as.numeric(fit$fixed_estimates["d", "97.5%"])
    row_bf10   <- as.numeric(fit$bf_matrix["fixed_H1", "fixed_H0"])
    is_mu_row  <- c(TRUE)
  } else {
    ord_est    <- fit$ordered$estimates
    row_models <- c("Fixed effects", "Ordered effects", "Ordered effects", "Random effects", "Random effects")
    row_params <- c(mu_sym, mu_sym, tau_sym, mu_sym, tau_sym)
    row_mean   <- c(fit$bma_estimates["fixed", "mean"], ord_est["average_effect", "mean"],
                    ord_est["tau", "mean"], fit$random_estimates["d", "mean"], fit$random_estimates["tau", "mean"])
    row_sd     <- c(fit$bma_estimates["fixed", "sd"], ord_est["average_effect", "sd"],
                    ord_est["tau", "sd"], fit$random_estimates["d", "sd"], fit$random_estimates["tau", "sd"])
    row_lo     <- c(fit$bma_estimates["fixed", "2.5%"], ord_est["average_effect", "2.5%"],
                    ord_est["tau", "2.5%"], fit$random_estimates["d", "2.5%"], fit$random_estimates["tau", "2.5%"])
    row_hi     <- c(fit$bma_estimates["fixed", "97.5%"], ord_est["average_effect", "97.5%"],
                    ord_est["tau", "97.5%"], fit$random_estimates["d", "97.5%"], fit$random_estimates["tau", "97.5%"])
    row_bf10   <- c(fit$bf_matrix["fixed", "null"], fit$bf_matrix["ordered", "null"],
                    fit$bf_matrix["ordered", "fixed"], fit$bf_matrix["random", "null"], fit$bf_matrix["random", "fixed"])
    is_mu_row  <- c(TRUE, TRUE, FALSE, TRUE, FALSE)
  }

  bma_df <- data.frame(
    model = row_models, parameter = row_params, ES = row_mean, SD = row_sd,
    lb = row_lo, ub = row_hi, BF = jaspBayesNg::jb_recode_bf(row_bf10, bf_type = opts$bayes_factor_type),
    stringsAsFactors = FALSE
  )

  fns <- if (identical(mod_type, "fixed")) {
    c("\u03bc is the group-level effect size.")
  } else {
    c("\u03bc and \u03c4 are the group-level effect size and standard deviation, respectively.")
  }
  if (identical(mod_type, "averaging")) {
    fns <- c(
      fns,
      "Averaged posterior estimates are based on models assuming an effect to be present; inclusion Bayes factors compare across all four models.",
      "Model averaged posterior estimates for \u03c4 are not available."
    )
  } else if (identical(mod_type, "constrainedRandom")) {
    cre_bf <- jaspBayesNg::jb_recode_bf(as.numeric(fit$bf_matrix["ordered", "random"]), bf_type = opts$bayes_factor_type)
    fns <- c(fns, sprintf("Bayes factor for ordered effects H\u2081 versus unconstrained random effects H\u2081 is %.3f.", cre_bf))
  }

  target_report$table(
    id      = pfx("bma_table"),
    title   = "Posterior Estimates per Model",
    columns = list(
      jaspNg::jasp_col("model",     "",       "string"),
      jaspNg::jasp_col("parameter", "",       "string"),
      jaspNg::jasp_col("ES",        "Mean",   "number"),
      jaspNg::jasp_col("SD",        "SD",     "number"),
      jaspNg::jasp_col("lb",        "Lower",  "number", overtitle = "95% Credible Interval"),
      jaspNg::jasp_col("ub",        "Upper",  "number", overtitle = "95% Credible Interval"),
      jaspNg::jasp_col("BF",        bf_title, "number")
    ),
    rows      = jaspNg::jasp_df_to_rows(bma_df),
    footnotes = fns
  )

  # 1b. Transformed Posterior Estimates (Dichotomous log scales)
  if (identical(outcome_kind, "dichotomous") &&
      .cochrane_normalize_analyze_as(opts$analyze_as) %in% c("logOr", "logPor", "logRr")) {
    mu_idx <- which(is_mu_row)
    target_report$table(
      id      = pfx("bma_table_exp"),
      title   = sprintf("Transformed Posterior Estimates per Model: %s", .cochrane_dichotomous_es_label(opts$analyze_as, exponentiated = TRUE)),
      columns = list(
        jaspNg::jasp_col("model",     "",         "string"),
        jaspNg::jasp_col("parameter", "",         "string"),
        jaspNg::jasp_col("ES",        "Estimate", "number"),
        jaspNg::jasp_col("lb",        "Lower",    "number", overtitle = "95% Credible Interval"),
        jaspNg::jasp_col("ub",        "Upper",    "number", overtitle = "95% Credible Interval")
      ),
      rows    = jaspNg::jasp_df_to_rows(data.frame(
        model = row_models[mu_idx], parameter = row_params[mu_idx],
        ES = exp(row_mean[mu_idx]), lb = exp(row_lo[mu_idx]), ub = exp(row_hi[mu_idx]),
        stringsAsFactors = FALSE
      ))
    )
  }

  mp_spec <- .cochrane_bma_model_prob_spec(mod_type)

  # 2. Model Probabilities table
  if (isTRUE(opts$model_probability)) {
    mp_post <- if (is.null(mp_spec$keys)) as.numeric(fit$posterior_models[mp_spec$idx]) else as.numeric(post_named[mp_spec$keys])
    target_report$table(
      id      = pfx("model_probability_table"),
      title   = "Model Probabilities",
      columns = list(
        jaspNg::jasp_col("model",     "",          "string"),
        jaspNg::jasp_col("priorProb", "Prior",     "number"),
        jaspNg::jasp_col("postProb",  "Posterior", "number")
      ),
      rows    = jaspNg::jasp_df_to_rows(data.frame(
        model = mp_spec$labels, priorProb = fit$prior_models[mp_spec$idx], postProb = mp_post,
        stringsAsFactors = FALSE
      ))
    )
  }

  # 3. Effect Sizes per Study table
  est_src <- .cochrane_bma_dstudy(fit, mod_type)
  if (isTRUE(opts$effect_size_per_study)) {
    use_est <- !identical(mod_type, "fixed")
    es_cols <- list(
      jaspNg::jasp_col("study",      "",         "string"),
      jaspNg::jasp_col("observedES", "Observed", "number")
    )
    es_df <- data.frame(study = kept_df$studyLabel, observedES = fit$yi, stringsAsFactors = FALSE)
    if (use_est) {
      es_cols <- c(es_cols, list(
        jaspNg::jasp_col("estimatedES",    "Mean",  "number", overtitle = "Estimated"),
        jaspNg::jasp_col("estimatedLower", "Lower", "number", overtitle = "Estimated"),
        jaspNg::jasp_col("estimatedUpper", "Upper", "number", overtitle = "Estimated")
      ))
      es_df$estimatedES    <- est_src$mean
      es_df$estimatedLower <- est_src$lo
      es_df$estimatedUpper <- est_src$hi
    }
    fn_es <- if (identical(mod_type, "constrainedRandom")) {
      c("Posterior mean and 95% credible interval estimates from the constrained random effects model.")
    } else if (use_est) {
      c("Posterior mean and 95% credible interval estimates from the random effects model.")
    } else {
      NULL
    }
    target_report$table(
      id = pfx("effect_size_per_study_table"), title = "Effect Sizes per Study",
      columns = es_cols, rows = jaspNg::jasp_df_to_rows(es_df), footnotes = fn_es
    )
  }

  # 4. Prior plots
  .cochrane_emit_bma_prior_plots(target_report, opts, id_prefix = id_prefix)

  # 5. Prior and Posterior plots
  if (isTRUE(opts$prior_posterior)) {
    .cochrane_add_section(target_report, pfx("prior_posterior"), "Prior and Posteriors", function(ppsec) {
      primary_g <- switch(mod_type,
        "fixed" = fit$fixed_d_grid, "random" = fit$random_d_grid,
        "constrainedRandom" = fit$ordered$d_grid, fit$bma_d_grid
      )
      extra_es <- if (isTRUE(opts$prior_posterior_fixed_and_random) && mod_type %in% c("averaging", "constrainedRandom")) {
        list("Fixed H\u2081" = fit$fixed_d_grid, "Random H\u2081" = fit$random_d_grid)
      } else {
        list()
      }
      rk_es <- .cochrane_bma_model_row_key(mod_type)
      bf_es_val <- switch(mod_type,
        "fixed" = as.numeric(fit$bf_matrix["fixed_H1", "fixed_H0"]),
        "random" = as.numeric(fit$bf_matrix["random_H1", "random_H0"]),
        "constrainedRandom" = as.numeric(fit$bf_matrix["ordered", "null"]),
        as.numeric(fit$inclusion_bf)
      )
      .cochrane_emit_bma_pp_plot(
        ppsec, pfx("prior_posterior_es"), "Effect size", primary_g, "Effect size \u03bc",
        extra_grids = extra_es,
        mean_est    = as.numeric(fit$bma_estimates[rk_es, "mean"]),
        cri         = as.numeric(fit$bma_estimates[rk_es, c("2.5%", "97.5%")]),
        bf_val      = bf_es_val, opts = opts
      )

      if (!identical(mod_type, "fixed")) {
        is_ord <- identical(mod_type, "constrainedRandom")
        tau_est_mat <- if (is_ord) fit$ordered$estimates else fit$random_estimates
        .cochrane_emit_bma_pp_plot(
          ppsec, pfx("prior_posterior_se"), "Heterogeneity",
          primary_g   = if (is_ord) fit$ordered$tau_grid else fit$random_tau_grid,
          param_label = "Heterogeneity \u03c4",
          extra_grids = if (isTRUE(opts$prior_posterior_fixed_and_random) && is_ord) list("Random H\u2081" = fit$random_tau_grid) else list(),
          mean_est    = as.numeric(tau_est_mat["tau", "mean"]),
          cri         = as.numeric(tau_est_mat["tau", c("2.5%", "97.5%")]),
          bf_val      = as.numeric(if (is_ord) fit$bf_matrix["ordered", "fixed"] else fit$bf_matrix["random_H1", "fixed_H1"]),
          opts        = opts
        )
      }
    })
  }

  # Sequential results (computed on demand only when cumulative forest or sequential plots requested)
  need_seq <- isTRUE(opts$cumulative_forest_plot) || isTRUE(opts$bf_sequential_plot) ||
    isTRUE(opts$model_probability_sequential_plot)
  seq_res <- if (need_seq) cochrane_bma_sequential_step(full_fit = fit, cfg = bma_cfg) else NULL

  # 6. Forest plot & Cumulative forest plot
  if (isTRUE(opts$forest_plot) || isTRUE(opts$cumulative_forest_plot)) {
    .cochrane_add_section(target_report, pfx("forest_plots"), "Forest Plot", function(fsec) {
      if (isTRUE(opts$forest_plot)) {
        sort_perm <- .cochrane_study_order(kept_df, opts$forest_plot_order)
        z95 <- stats::qnorm(0.975)
        obs_es <- fit$yi[sort_perm]; obs_se <- fit$sei[sort_perm]
        eff_mode <- if (identical(mod_type, "fixed")) "observed" else opts$forest_plot_effect
        has_est <- !identical(mod_type, "fixed")

        d_keys <- switch(mod_type,
          "averaging"         = c("fixed", "random", "averaged"),
          "random"            = c("random"),
          "fixed"             = c("fixed"),
          c("fixed", "ordered", "random")
        )
        d_lbl <- switch(mod_type,
          "averaging"         = c("Fixed effects", "Random effects", "Averaged"),
          "random"            = c("Random effects"),
          "fixed"             = c("Fixed effects"),
          c("Fixed effects", "Ordered effects", "Random effects")
        )
        fp_title <- switch(eff_mode,
          "estimated" = "Estimated study effects",
          "both"      = "Observed and estimated study effects",
          "Observed study effects"
        )
        fw <- max(540L, opts$plot_width)
        fh <- max(220L, min(960L, 28L * (fit$k + length(d_lbl)) + 60L))
        spec_fp <- .cochrane_plot_bma_forest(
          study_labels   = kept_df$studyLabel[sort_perm],
          obs_es         = obs_es,
          obs_lo         = obs_es - z95 * obs_se,
          obs_hi         = obs_es + z95 * obs_se,
          obs_w          = 1.0 / (obs_se^2),
          est_es         = if (has_est) est_src$mean[sort_perm] else NULL,
          est_lo         = if (has_est) est_src$lo[sort_perm] else NULL,
          est_hi         = if (has_est) est_src$hi[sort_perm] else NULL,
          est_w          = if (has_est) 1.0 / pmax(est_src$se[sort_perm]^2, 1e-12) else NULL,
          is_added       = kept_df$isAdded[sort_perm],
          diamond_labels = d_lbl,
          diamond_es     = as.numeric(fit$bma_estimates[d_keys, "mean"]),
          diamond_lo     = as.numeric(fit$bma_estimates[d_keys, "2.5%"]),
          diamond_hi     = as.numeric(fit$bma_estimates[d_keys, "97.5%"]),
          effect_mode    = eff_mode,
          x_label        = "Effect size \u03bc",
          show_labels    = opts$forest_plot_label,
          width          = fw
        )
        fsec$plot(pfx("forest_plot"), fp_title, spec_fp, width = fw, height = fh)
      }

      if (isTRUE(opts$cumulative_forest_plot) && !is.null(seq_res)) {
        sl <- kept_df$studyLabel
        step_lbls <- paste0("+ ", sl)
        if (length(step_lbls) >= 2L) step_lbls[2L] <- sprintf("+ %s & %s", sl[1L], sl[2L])
        step_lbls[1L] <- "Prior"

        idx_keep <- if (isTRUE(opts$cumulative_forest_plot_prior)) seq_along(step_lbls) else seq.int(2L, length(step_lbls))
        cw <- max(520L, opts$plot_width)
        ch <- max(220L, min(860L, 28L * length(idx_keep) + 60L))
        spec_cf <- .cochrane_plot_bma_cum_forest(
          step_labels = step_lbls[idx_keep], mean_vals = seq_res$mean[idx_keep],
          ci_lo = seq_res$lo[idx_keep], ci_hi = seq_res$hi[idx_keep], width = cw
        )
        fsec$plot(pfx("cum_forest_plot"), "Cumulative forest plot", spec_cf, width = cw, height = ch)
      }
    })
  }

  # 7. Sequential Analysis plots
  if ((isTRUE(opts$bf_sequential_plot) || isTRUE(opts$model_probability_sequential_plot)) && !is.null(seq_res)) {
    .cochrane_add_section(target_report, pfx("sequential_plots"), "Sequential Analysis", function(ssec) {
      n_vec <- seq_len(fit$k)
      emit_seq_bf <- function(id, err_id, title, bf_v, lbf_v, err_msg) {
        if (any(!is.finite(lbf_v))) {
          ssec$callout(pfx(err_id), err_msg, level = "warning", title = title)
        } else {
          spec <- jaspGraphsNg::jg_bf_sequential(
            n = n_vec, bf10 = bf_v, log_bf10 = lbf_v, hypothesis = "two-sided",
            bf_type = opts$bayes_factor_type, show_evidence_bands = TRUE, show_pizza = TRUE,
            width = opts$plot_width, height = opts$plot_height
          )
          ssec$plot(pfx(id), title, spec, width = opts$plot_width, height = opts$plot_height)
        }
      }

      if (isTRUE(opts$bf_sequential_plot)) {
        emit_seq_bf("seq_bf_es", "seq_bf_es_err", "Bayes factors effect size",
                    seq_res$bf_es, seq_res$lbf_es,
                    "Plotting failed: The Bayes factors contain non-finite values.")
        if (!identical(mod_type, "fixed")) {
          emit_seq_bf("seq_bf_se", "seq_bf_se_err", "Bayes factors heterogeneity",
                      seq_res$bf_se, seq_res$lbf_se,
                      "Plotting failed: The heterogeneity Bayes factors contain non-finite values.")
        }
      }

      if (isTRUE(opts$model_probability_sequential_plot)) {
        pmp_h <- max(320L, opts$plot_height)
        spec_pmp <- .cochrane_plot_bma_seq_pmp(
          n_studies_vec = c(0L, seq.int(2L, fit$k)),
          prob_matrix   = seq_res$pmp_mat[, mp_spec$idx, drop = FALSE],
          model_labels  = mp_spec$labels,
          width         = opts$plot_width,
          height        = pmp_h
        )
        ssec$plot(pfx("seq_pmp"), "Posterior model probabilities", spec_pmp, width = opts$plot_width, height = pmp_h)
      }
    })
  }

  invisible(NULL)
}

.cochrane_run_bayesian <- function(data, opts, outcome_kind = c("continuous", "dichotomous")) {
  .cochrane_run_analysis(
    data           = data,
    opts           = opts,
    outcome_kind   = outcome_kind,
    unit_fn        = .cochrane_emit_bayesian_unit,
    progress_label = "Analyzing Cochrane Bayesian meta-analyses",
    before_load    = function(report, opts, kind) {
      if (identical(kind, "dichotomous")) {
        report$callout(
          id      = "prior_warning",
          title   = "Prior Distribution Notice",
          content = "Please note that the default prior distributions for the effect sizes and heterogeneity were not developed for dichotomous outcomes. As a consequence, the Bayes factors for the presence/absence of the effect/heterogeneity are not guaranteed to behave well.",
          level   = "warning"
        )
      }
    },
    on_empty       = function(report, opts) {
      .cochrane_emit_bma_prior_plots(report, opts, id_prefix = "")
    }
  )
}

#' Bayesian Continuous Outcomes Cochrane Meta-Analysis (NEO R NG SDK).
#' @export
CochraneContinuousBayesianMetaAnalysis <- jaspNg::jasp_analysis(
  "CochraneContinuousBayesianMetaAnalysis",
  options    = CochraneBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .cochrane_run_bayesian(data, opts, outcome_kind = "continuous")
}

#' Bayesian Dichotomous Outcomes Cochrane Meta-Analysis (NEO R NG SDK).
#' @export
CochraneDichotomousBayesianMetaAnalysis <- jaspNg::jasp_analysis(
  "CochraneDichotomousBayesianMetaAnalysis",
  options    = CochraneBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .cochrane_run_bayesian(data, opts, outcome_kind = "dichotomous")
}
