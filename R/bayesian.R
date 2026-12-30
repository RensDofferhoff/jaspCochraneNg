# Bayesian Cochrane Meta-Analyses (`metaBMA::meta_bma` / `meta_ordered`, pinned `cores = 1L`)
# with granular BLAKE3 CAS steps and zero external pointers in cached state.

.cochrane_build_bma_priors <- function(prior_effect_size,
                                       cauchy_location, cauchy_scale,
                                       normal_mean, normal_sd,
                                       t_location, t_scale, t_df,
                                       trunc_lower, trunc_lower_val,
                                       trunc_upper, trunc_upper_val,
                                       prior_standard_error,
                                       inv_gamma_shape, inv_gamma_scale,
                                       half_t_scale, half_t_df,
                                       model, constrained_direction) {
  lower_es <- if (isTRUE(trunc_lower)) as.numeric(trunc_lower_val) else -Inf
  upper_es <- if (isTRUE(trunc_upper)) as.numeric(trunc_upper_val) else Inf

  if (lower_es >= upper_es) {
    jaspNg::jasp_validation_error("The prior lower bound is not smaller than the upper bound.")
  }

  if (identical(prior_effect_size, "cauchy")) {
    fam_es <- "t"
    par_es <- c(as.numeric(cauchy_location), as.numeric(cauchy_scale), 1.0)
  } else if (identical(prior_effect_size, "normal")) {
    fam_es <- "norm"
    par_es <- c(as.numeric(normal_mean), as.numeric(normal_sd))
  } else {
    fam_es <- "t"
    par_es <- c(as.numeric(t_location), as.numeric(t_scale), as.numeric(t_df))
  }

  if (identical(prior_standard_error, "inverseGamma")) {
    fam_se <- "invgamma"
    par_se <- c(as.numeric(inv_gamma_shape), as.numeric(inv_gamma_scale))
  } else {
    fam_se <- "t"
    par_se <- c(0.0, as.numeric(half_t_scale), as.numeric(half_t_df))
  }

  d_prior <- metaBMA::prior(fam_es, par_es, lower_es, upper_es)
  tau_prior <- metaBMA::prior(fam_se, par_se, 0.0)

  if (identical(model, "constrainedRandom") && identical(constrained_direction, "positive")) {
    x_neg <- seq(-1.0, -1e-5, by = 0.001)
    if (any(d_prior(x_neg) > 0)) {
      jaspNg::jasp_validation_error("Your prior contains negative values.")
    }
  }
  if (identical(model, "constrainedRandom") && identical(constrained_direction, "negative")) {
    x_pos <- seq(1e-5, 1.0, by = 0.001)
    if (any(d_prior(x_pos) > 0)) {
      jaspNg::jasp_validation_error("Your prior contains positive values.")
    }
  }

  list(d = d_prior, tau = tau_prior, lower_es = lower_es, upper_es = upper_es)
}

.cochrane_bma_prior_grid <- function(prior_fn, type = c("ES", "SE"),
                                     model = "averaging", constrained_direction = "positive") {
  type <- match.arg(type)
  par <- attr(prior_fn, "param")
  p1 <- as.numeric(par[1L])
  p2 <- as.numeric(par[2L])

  if (identical(type, "ES")) {
    xlim_left <- p1 - 5.0 * p2
    xlim_right <- p1 + 5.0 * p2
    if (identical(model, "constrainedRandom") && identical(constrained_direction, "positive")) {
      xlim_left <- 0.0
    } else if (identical(model, "constrainedRandom") && identical(constrained_direction, "negative")) {
      xlim_right <- 0.0
    }
  } else {
    xlim_left <- 0.0
    xlim_right <- max(0.5, p1 + 5.0 * p2)
  }

  x <- seq(xlim_left - 0.05, xlim_right + 0.05, length.out = 300L)
  y <- tryCatch(as.numeric(prior_fn(x)), error = function(e) rep(0.0, length(x)))
  y[!is.finite(y)] <- 0.0
  list(x = x, y = y)
}

.cochrane_bma_calc_bf_heterogeneity <- function(prior_models, posterior_models, logml = NULL) {
  post_r <- as.numeric(posterior_models["random_H0"] + posterior_models["random_H1"])
  post_f <- as.numeric(posterior_models["fixed_H0"]  + posterior_models["fixed_H1"])
  prior_r <- as.numeric(prior_models[3L] + prior_models[4L])
  prior_f <- as.numeric(prior_models[1L] + prior_models[2L])

  prior_odds <- prior_r / prior_f
  if (is.finite(post_r) && is.finite(post_f) && post_f > 0 && post_r > 0 && is.finite(prior_odds) && prior_odds > 0) {
    bf <- (post_r / post_f) / prior_odds
    return(list(bf = bf, log_bf = log(bf)))
  }
  # Log-sum-exp fallback when posterior_models underflows to 0
  if (!is.null(logml) && length(logml) >= 4L && all(is.finite(logml[1:4]))) {
    lse2 <- function(a, b) {
      m <- max(a, b)
      if (!is.finite(m)) return(-Inf)
      m + log(exp(a - m) + exp(b - m))
    }
    lp_f <- lse2(log(prior_models[1L]) + logml["fixed_H0"],  log(prior_models[2L]) + logml["fixed_H1"])
    lp_r <- lse2(log(prior_models[3L]) + logml["random_H0"], log(prior_models[4L]) + logml["random_H1"])
    log_bf <- as.numeric((lp_r - lp_f) - log(prior_odds))
    return(list(bf = exp(log_bf), log_bf = log_bf))
  }
  list(bf = NA_real_, log_bf = NA_real_)
}

.cochrane_bma_model_row_key <- function(model) {
  switch(as.character(model)[1L],
    "constrainedRandom" = "ordered",
    "averaging"         = "averaged",
    "random"            = "random",
    "fixed"
  )
}

.cochrane_bma_eval_density_grid <- function(anchor, half_width, post_fn, prior_fn,
                                            lower_clip = -Inf, upper_clip = Inf, n = 401L) {
  lo <- max(lower_clip, anchor - half_width)
  hi <- min(upper_clip, anchor + half_width)
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) {
    lo <- -2.0
    hi <- 2.0
  }
  x <- seq(lo, hi, length.out = as.integer(n))
  y_post <- tryCatch(as.numeric(post_fn(x)), error = function(e) rep(0.0, length(x)))
  y_prior <- tryCatch(as.numeric(prior_fn(x)), error = function(e) rep(0.0, length(x)))
  y_post[!is.finite(y_post)] <- 0.0
  y_prior[!is.finite(y_prior)] <- 0.0
  list(
    x         = x,
    y_post    = y_post,
    y_prior   = y_prior,
    prior_at0 = tryCatch(as.numeric(prior_fn(0.0)), error = function(e) NA_real_),
    post_at0  = tryCatch(as.numeric(post_fn(0.0)), error = function(e) NA_real_)
  )
}

.cochrane_bma_fit_raw <- function(yi, sei, model, constrained_direction,
                                  prior_models_vec, d_prior, tau_prior,
                                  bf_comp, bridge_samples, samples, chains,
                                  set_seed, seed) {
  logml <- if (identical(bf_comp, "bridgeSampling")) "stan" else "integrate"
  logml_iter <- if (identical(bf_comp, "bridgeSampling")) as.integer(bridge_samples) else 5000L
  stan_seed <- if (isTRUE(set_seed)) as.integer(seed) else sample.int(.Machine$integer.max, 1L)

  jaspNg::jasp_with_optional_seed(set_seed, seed, {
    if (!identical(model, "constrainedRandom")) {
      res <- tryCatch(
        suppressWarnings(metaBMA::meta_bma(
          y           = yi,
          SE          = sei,
          prior       = prior_models_vec,
          d           = d_prior,
          tau         = tau_prior,
          logml       = logml,
          logml_iter  = logml_iter,
          iter        = as.integer(samples),
          chains      = as.integer(chains),
          cores       = 1L,
          seed        = stan_seed,
          refresh     = 0L,
          silent_stan = TRUE
        )),
        error = function(e) {
          jaspNg::jasp_validation_error(sprintf(
            "The Bayesian meta-analysis model could not be fit (%s). Please check that at least 2 valid studies are present and that any truncated prior is consistent with the data.",
            conditionMessage(e)
          ))
        }
      )
      res
    } else {
      res <- tryCatch(
        suppressWarnings(metaBMA::meta_ordered(
          y           = yi,
          SE          = sei,
          d           = d_prior,
          tau         = tau_prior,
          iter        = as.integer(samples),
          chains      = as.integer(chains),
          cores       = 1L,
          seed        = stan_seed,
          refresh     = 0L,
          silent_stan = TRUE
        )),
        error = function(e) {
          jaspNg::jasp_validation_error(sprintf(
            "The constrained random-effects model could not be fit (%s). Please check that at least 2 valid studies are present and that the truncated prior is consistent with the data.",
            conditionMessage(e)
          ))
        }
      )
      res
    }
  })
}

# Pure CAS-cached step: returns ONLY plain R numerics/matrices/lists (NO stanfit externalptrs!)
cochrane_fit_bma_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, model, constrained_direction,
           prior_f0, prior_f1, prior_r0, prior_r1,
           prior_effect_size,
           cauchy_location, cauchy_scale,
           normal_mean, normal_sd,
           t_location, t_scale, t_df,
           trunc_lower, trunc_lower_val,
           trunc_upper, trunc_upper_val,
           prior_standard_error,
           inv_gamma_shape, inv_gamma_scale,
           half_t_scale, half_t_df,
           bf_comp, bridge_samples, samples, chains,
           set_seed, seed) {
    yi <- as.numeric(yi)
    sei <- as.numeric(sei)
    ok <- is.finite(yi) & is.finite(sei) & sei > 0
    if (sum(ok) < 2L) {
      jaspNg::jasp_validation_error("At least two studies with finite effect sizes and positive standard errors are required.")
    }
    yi <- yi[ok]
    sei <- sei[ok]

    if (identical(model, "constrainedRandom") && identical(constrained_direction, "positive") && all(yi < 0)) {
      jaspNg::jasp_validation_error("No positive effect sizes found for positive constrained random effects model.")
    }
    if (identical(model, "constrainedRandom") && identical(constrained_direction, "negative") && all(yi > 0)) {
      jaspNg::jasp_validation_error("No negative effect sizes found for negative constrained random effects model.")
    }

    prior_vec <- c(as.numeric(prior_f0), as.numeric(prior_f1), as.numeric(prior_r0), as.numeric(prior_r1))
    if (all(prior_vec == 0) && !identical(model, "constrainedRandom")) {
      jaspNg::jasp_validation_error("You cannot set all the prior model probabilities to zero.")
    }

    priors <- .cochrane_build_bma_priors(
      prior_effect_size     = prior_effect_size,
      cauchy_location       = cauchy_location,
      cauchy_scale          = cauchy_scale,
      normal_mean           = normal_mean,
      normal_sd             = normal_sd,
      t_location            = t_location,
      t_scale               = t_scale,
      t_df                  = t_df,
      trunc_lower           = trunc_lower,
      trunc_lower_val       = trunc_lower_val,
      trunc_upper           = trunc_upper,
      trunc_upper_val       = trunc_upper_val,
      prior_standard_error  = prior_standard_error,
      inv_gamma_shape       = inv_gamma_shape,
      inv_gamma_scale       = inv_gamma_scale,
      half_t_scale          = half_t_scale,
      half_t_df             = half_t_df,
      model                 = model,
      constrained_direction = constrained_direction
    )

    jaspNg::jasp_check_cancelled()
    res <- .cochrane_bma_fit_raw(
      yi                    = yi,
      sei                   = sei,
      model                 = model,
      constrained_direction = constrained_direction,
      prior_models_vec      = prior_vec,
      d_prior               = priors$d,
      tau_prior             = priors$tau,
      bf_comp               = bf_comp,
      bridge_samples        = bridge_samples,
      samples               = samples,
      chains                = chains,
      set_seed              = set_seed,
      seed                  = seed
    )

    # Extract compact serializable summaries & density grids (zero Stan external pointers!)
    k <- length(yi)
    rand_sum <- suppressWarnings(rstan::summary(res$meta$random$stanfit_dstudy)$summary)
    dstudy_idx <- seq.int(3L, length.out = k)

    anchor_bma <- if (identical(model, "constrainedRandom")) {
      as.numeric(res$estimates["ordered", 1L])
    } else {
      as.numeric(res$estimates["averaged", 1L])
    }
    anchor_fix <- as.numeric(res$meta$fixed$estimates["d", 1L])
    anchor_rnd <- as.numeric(res$meta$random$estimates["d", 1L])
    anchor_tau <- as.numeric(res$meta$random$estimates["tau", "mean"])

    bma_d_grid <- .cochrane_bma_eval_density_grid(
      anchor = anchor_bma, half_width = 2.0,
      post_fn = res$posterior_d, prior_fn = res$meta$fixed$prior_d
    )
    fixed_d_grid <- .cochrane_bma_eval_density_grid(
      anchor = anchor_fix, half_width = 2.0,
      post_fn = res$meta$fixed$posterior_d, prior_fn = res$meta$fixed$prior_d
    )
    random_d_grid <- .cochrane_bma_eval_density_grid(
      anchor = anchor_rnd, half_width = 2.0,
      post_fn = res$meta$random$posterior_d, prior_fn = res$meta$random$prior_d
    )
    random_tau_grid <- .cochrane_bma_eval_density_grid(
      anchor = max(0.0, anchor_tau), half_width = max(2.0, anchor_tau + 2.0),
      post_fn = res$meta$random$posterior_tau, prior_fn = res$meta$random$prior_tau,
      lower_clip = -0.05, upper_clip = anchor_tau + 4.0
    )

    ordered_out <- NULL
    if (identical(model, "constrainedRandom")) {
      ord_sum <- suppressWarnings(rstan::summary(res$meta$ordered$stanfit_dstudy)$summary)
      ord_est <- res$meta$ordered$estimates
      anchor_ord <- as.numeric(ord_est["tau", "mean"])
      x_ord_lo <- if (identical(constrained_direction, "positive")) -0.05 else anchor_ord - 4.0
      x_ord_hi <- if (identical(constrained_direction, "positive")) anchor_ord + 4.0 else 0.05
      ord_d_grid <- .cochrane_bma_eval_density_grid(
        anchor = 0.5 * (x_ord_lo + x_ord_hi), half_width = 0.5 * (x_ord_hi - x_ord_lo),
        post_fn = res$meta$ordered$posterior_d, prior_fn = res$meta$ordered$prior_d,
        lower_clip = x_ord_lo, upper_clip = x_ord_hi
      )
      ord_tau_grid <- .cochrane_bma_eval_density_grid(
        anchor = max(0.0, anchor_ord), half_width = max(2.0, anchor_ord + 2.0),
        post_fn = res$meta$ordered$posterior_tau, prior_fn = res$meta$ordered$prior_tau,
        lower_clip = -0.05, upper_clip = anchor_ord + 4.0
      )
      ordered_out <- list(
        estimates   = as.matrix(ord_est),
        dstudy_mean = as.numeric(ord_sum[dstudy_idx, "mean"]),
        dstudy_lo   = as.numeric(ord_sum[dstudy_idx, "2.5%"]),
        dstudy_hi   = as.numeric(ord_sum[dstudy_idx, "97.5%"]),
        dstudy_se   = as.numeric(ord_sum[dstudy_idx, "se_mean"]),
        d_grid      = ord_d_grid,
        tau_grid    = ord_tau_grid
      )
    }

    list(
      ok_mask          = ok,
      k                = k,
      yi               = yi,
      sei              = sei,
      model            = model,
      bma_estimates    = as.matrix(res$estimates),
      fixed_estimates  = as.matrix(res$meta$fixed$estimates),
      random_estimates = as.matrix(res$meta$random$estimates),
      random_dstudy    = list(
        mean = as.numeric(rand_sum[dstudy_idx, "mean"]),
        lo   = as.numeric(rand_sum[dstudy_idx, "2.5%"]),
        hi   = as.numeric(rand_sum[dstudy_idx, "97.5%"]),
        se   = as.numeric(rand_sum[dstudy_idx, "se_mean"])
      ),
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
      bma_d_grid       = bma_d_grid,
      fixed_d_grid     = fixed_d_grid,
      random_d_grid    = random_d_grid,
      random_tau_grid  = random_tau_grid
    )
  }

cochrane_bma_sequential_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(full_fit, model, constrained_direction,
           prior_f0, prior_f1, prior_r0, prior_r1,
           prior_effect_size,
           cauchy_location, cauchy_scale,
           normal_mean, normal_sd,
           t_location, t_scale, t_df,
           trunc_lower, trunc_lower_val,
           trunc_upper, trunc_upper_val,
           prior_standard_error,
           inv_gamma_shape, inv_gamma_scale,
           half_t_scale, half_t_df,
           bf_comp, bridge_samples, samples, chains,
           set_seed, seed) {
    yi <- full_fit$yi
    sei <- full_fit$sei
    n <- length(yi)

    priors <- .cochrane_build_bma_priors(
      prior_effect_size     = prior_effect_size,
      cauchy_location       = cauchy_location,
      cauchy_scale          = cauchy_scale,
      normal_mean           = normal_mean,
      normal_sd             = normal_sd,
      t_location            = t_location,
      t_scale               = t_scale,
      t_df                  = t_df,
      trunc_lower           = trunc_lower,
      trunc_lower_val       = trunc_lower_val,
      trunc_upper           = trunc_upper,
      trunc_upper_val       = trunc_upper_val,
      prior_standard_error  = prior_standard_error,
      inv_gamma_shape       = inv_gamma_shape,
      inv_gamma_scale       = inv_gamma_scale,
      half_t_scale          = half_t_scale,
      half_t_df             = half_t_df,
      model                 = model,
      constrained_direction = constrained_direction
    )
    prior_vec <- c(as.numeric(prior_f0), as.numeric(prior_f1), as.numeric(prior_r0), as.numeric(prior_r1))

    # Deterministic grid integration for prior summary (step 1)
    gx <- seq(-10.0, 10.0, length.out = 20001L)
    gd <- tryCatch(as.numeric(priors$d(gx)), error = function(e) rep(0.0, length(gx)))
    gd[!is.finite(gd) | gd < 0] <- 0.0
    if (sum(gd) > 0) {
      w <- gd / sum(gd)
      cdf <- cumsum(w)
      prior_mean <- sum(gx * w)
      prior_lo <- gx[which(cdf >= 0.025)[1L]]
      prior_hi <- gx[which(cdf >= 0.975)[1L]]
    } else {
      prior_mean <- 0.0
      prior_lo <- -1.96
      prior_hi <- 1.96
    }

    mean_v <- numeric(n)
    lo_v   <- numeric(n)
    hi_v   <- numeric(n)
    bf_es  <- rep(1.0, n)
    lbf_es <- rep(0.0, n)
    bf_se  <- rep(1.0, n)
    lbf_se <- rep(0.0, n)
    pmp_mat <- matrix(NA_real_, nrow = n, ncol = length(full_fit$prior_models))

    mean_v[1L] <- prior_mean
    lo_v[1L]   <- prior_lo
    hi_v[1L]   <- prior_hi
    pmp_mat[1L, ] <- full_fit$prior_models

    row_key <- .cochrane_bma_model_row_key(model)

    extract_step_metrics <- function(est_mat, bf_mat, incl_bf, p_prior, p_post, logml_vec, logml_nms) {
      if (!is.null(logml_nms)) names(logml_vec) <- logml_nms
      post_named <- p_post
      if (is.null(names(post_named))) names(post_named) <- logml_nms

      if (identical(model, "averaging")) {
        b1 <- as.numeric(incl_bf)
        lb1 <- if (is.finite(b1) && b1 > 0) log(b1) else NA_real_
        het <- .cochrane_bma_calc_bf_heterogeneity(p_prior, post_named, logml_vec)
        b2 <- het$bf
        lb2 <- het$log_bf
      } else if (identical(model, "fixed")) {
        b1 <- as.numeric(bf_mat["fixed_H1", "fixed_H0"])
        lb1 <- if (!is.null(logml_vec)) as.numeric(logml_vec["fixed_H1"] - logml_vec["fixed_H0"]) else log(b1)
        b2 <- 1.0
        lb2 <- 0.0
      } else if (identical(model, "random")) {
        b1 <- as.numeric(bf_mat["random_H1", "random_H0"])
        lb1 <- if (!is.null(logml_vec)) as.numeric(logml_vec["random_H1"] - logml_vec["random_H0"]) else log(b1)
        b2 <- as.numeric(bf_mat["random_H1", "fixed_H1"])
        lb2 <- if (!is.null(logml_vec)) as.numeric(logml_vec["random_H1"] - logml_vec["fixed_H1"]) else log(b2)
      } else {
        b1 <- as.numeric(bf_mat["ordered", "null"])
        lb1 <- if (!is.null(logml_vec)) as.numeric(logml_vec["ordered"] - logml_vec["null"]) else log(b1)
        b2 <- as.numeric(bf_mat["ordered", "fixed"])
        lb2 <- if (!is.null(logml_vec)) as.numeric(logml_vec["ordered"] - logml_vec["fixed"]) else log(b2)
      }

      list(
        mean = as.numeric(est_mat[row_key, "mean"]),
        lo   = as.numeric(est_mat[row_key, "2.5%"]),
        hi   = as.numeric(est_mat[row_key, "97.5%"]),
        bf_es = b1, lbf_es = lb1,
        bf_se = b2, lbf_se = lb2,
        post = as.numeric(p_post)
      )
    }

    if (n > 2L) {
      for (i in 2L:(n - 1L)) {
        jaspNg::jasp_check_cancelled()
        sub_res <- .cochrane_bma_fit_raw(
          yi                    = yi[seq_len(i)],
          sei                   = sei[seq_len(i)],
          model                 = model,
          constrained_direction = constrained_direction,
          prior_models_vec      = prior_vec,
          d_prior               = priors$d,
          tau_prior             = priors$tau,
          bf_comp               = bf_comp,
          bridge_samples        = bridge_samples,
          samples               = samples,
          chains                = chains,
          set_seed              = set_seed,
          seed                  = seed
        )
        m_i <- extract_step_metrics(
          est_mat   = sub_res$estimates,
          bf_mat    = sub_res$BF,
          incl_bf   = if (!is.null(sub_res$inclusion)) sub_res$inclusion$incl.BF else NA_real_,
          p_prior   = sub_res$prior_models,
          p_post    = sub_res$posterior_models,
          logml_vec = sub_res$logml,
          logml_nms = names(sub_res$logml)
        )
        mean_v[i]  <- m_i$mean
        lo_v[i]    <- m_i$lo
        hi_v[i]    <- m_i$hi
        bf_es[i]   <- m_i$bf_es
        lbf_es[i]  <- m_i$lbf_es
        bf_se[i]   <- m_i$bf_se
        lbf_se[i]  <- m_i$lbf_se
        pmp_mat[i, ] <- m_i$post
      }
    }

    # Final step n reuses full_fit!
    post_n <- stats::setNames(full_fit$posterior_models, full_fit$posterior_names)
    m_n <- extract_step_metrics(
      est_mat   = full_fit$bma_estimates,
      bf_mat    = full_fit$bf_matrix,
      incl_bf   = full_fit$inclusion_bf,
      p_prior   = full_fit$prior_models,
      p_post    = post_n,
      logml_vec = full_fit$logml,
      logml_nms = full_fit$logml_names
    )
    mean_v[n]  <- m_n$mean
    lo_v[n]    <- m_n$lo
    hi_v[n]    <- m_n$hi
    bf_es[n]   <- m_n$bf_es
    lbf_es[n]  <- m_n$lbf_es
    bf_se[n]   <- m_n$bf_se
    lbf_se[n]  <- m_n$lbf_se
    pmp_mat[n, ] <- m_n$post

    list(
      mean    = mean_v,
      lo      = lo_v,
      hi      = hi_v,
      bf_es   = bf_es,
      lbf_es  = lbf_es,
      bf_se   = bf_se,
      lbf_se  = lbf_se,
      pmp_mat = pmp_mat
    )
  }

# ── Emit Bayesian Prior Plots (works even before selecting a meta-analysis) ──

.cochrane_emit_bma_prior_plots <- function(target_report, opts, id_prefix = "") {
  if (!isTRUE(opts$prior_plot)) return(invisible(NULL))
  pfx <- function(name) if (nzchar(id_prefix)) paste0(id_prefix, "_", name) else name

  priors <- .cochrane_build_bma_priors(
    prior_effect_size     = opts$prior_effect_size,
    cauchy_location       = opts$cauchy_location,
    cauchy_scale          = opts$cauchy_scale,
    normal_mean           = opts$normal_mean,
    normal_sd             = opts$normal_sd,
    t_location            = opts$t_location,
    t_scale               = opts$t_scale,
    t_df                  = opts$t_df,
    trunc_lower           = opts$truncation_lower_bound,
    trunc_lower_val       = opts$truncation_lower_bound_value,
    trunc_upper           = opts$truncation_upper_bound,
    trunc_upper_val       = opts$truncation_upper_bound_value,
    prior_standard_error  = opts$prior_standard_error,
    inv_gamma_shape       = opts$inverse_gamma_shape,
    inv_gamma_scale       = opts$inverse_gamma_scale,
    half_t_scale          = opts$half_t_scale,
    half_t_df             = opts$half_t_df,
    model                 = opts$model,
    constrained_direction = opts$constrained_random_direction
  )

  .cochrane_add_section(target_report, pfx("prior_plots"), "Prior", function(psec) {
    g_es <- .cochrane_bma_prior_grid(priors$d, "ES", opts$model, opts$constrained_random_direction)
    sp_es <- .cochrane_plot_bma_prior(
      x = g_es$x, density = g_es$y, parameter_label = "Effect size \u03bc",
      zero_line = TRUE, width = opts$plot_width, height = opts$plot_height
    )
    if (!is.null(sp_es)) {
      psec$plot(pfx("prior_es_plot"), "Effect Size", sp_es,
                width = opts$plot_width, height = opts$plot_height)
    }
    if (!identical(opts$model, "fixed")) {
      g_se <- .cochrane_bma_prior_grid(priors$tau, "SE", opts$model, opts$constrained_random_direction)
      sp_se <- .cochrane_plot_bma_prior(
        x = g_se$x, density = g_se$y, parameter_label = "Heterogeneity \u03c4",
        zero_line = FALSE, width = opts$plot_width, height = opts$plot_height
      )
      if (!is.null(sp_se)) {
        psec$plot(pfx("prior_se_plot"), "Heterogeneity", sp_se,
                  width = opts$plot_width, height = opts$plot_height)
      }
    }
  })
  invisible(NULL)
}

# ── Emit Bayesian Tables & Plots for a Single Subset (Pooled or Individual) ──

.cochrane_emit_bayesian_unit <- function(target_report, sub_df, opts, outcome_kind, id_prefix = "") {
  pfx <- function(name) if (nzchar(id_prefix)) paste0(id_prefix, "_", name) else name

  if (nrow(sub_df) < 2L) {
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
    es_vals <- sub_df$effectSize[is.finite(sub_df$effectSize)]
    if (length(es_vals) < 3L) {
      target_report$callout(pfx("effect_size_plot_err"), "Plotting not possible: Number of observations is < 3.",
                            level = "warning", title = es_label)
    } else {
      spec_es <- .cochrane_plot_distribution(
        es_vals, es_label, opts$bin_width_type, opts$number_of_bins,
        opts$dist_plot_density, opts$dist_plot_rug, opts$plot_width, opts$plot_height
      )
      target_report$plot(pfx("effect_size_plot"), es_label, spec_es,
                         width = opts$plot_width, height = opts$plot_height)
    }
  }
  if (isTRUE(opts$plot_sample_sizes)) {
    ss_vals <- sub_df$sampleSize[is.finite(sub_df$sampleSize)]
    if (length(ss_vals) < 3L) {
      target_report$callout(pfx("sample_size_plot_err"), "Plotting not possible: Number of observations is < 3.",
                            level = "warning", title = "Sample Size")
    } else {
      spec_ss <- .cochrane_plot_distribution(
        ss_vals, "Sample Size", opts$bin_width_type, opts$number_of_bins,
        opts$dist_plot_density, opts$dist_plot_rug, opts$plot_width, opts$plot_height
      )
      target_report$plot(pfx("sample_size_plot"), "Sample Size", spec_ss,
                         width = opts$plot_width, height = opts$plot_height)
    }
  }

  # Fit Bayesian meta-analysis via cached step (display/BF/plot toggles hit CAS!)
  fit <- cochrane_fit_bma_step(
    yi                    = sub_df$effectSize,
    sei                   = sub_df$effectSizeSe,
    model                 = opts$model,
    constrained_direction = opts$constrained_random_direction,
    prior_f0              = opts$prior_model_probability_fixed_null,
    prior_f1              = opts$prior_model_probability_fixed_alternative,
    prior_r0              = opts$prior_model_probability_random_null,
    prior_r1              = opts$prior_model_probability_random_alternative,
    prior_effect_size     = opts$prior_effect_size,
    cauchy_location       = opts$cauchy_location,
    cauchy_scale          = opts$cauchy_scale,
    normal_mean           = opts$normal_mean,
    normal_sd             = opts$normal_sd,
    t_location            = opts$t_location,
    t_scale               = opts$t_scale,
    t_df                  = opts$t_df,
    trunc_lower           = opts$truncation_lower_bound,
    trunc_lower_val       = opts$truncation_lower_bound_value,
    trunc_upper           = opts$truncation_upper_bound,
    trunc_upper_val       = opts$truncation_upper_bound_value,
    prior_standard_error  = opts$prior_standard_error,
    inv_gamma_shape       = opts$inverse_gamma_shape,
    inv_gamma_scale       = opts$inverse_gamma_scale,
    half_t_scale          = opts$half_t_scale,
    half_t_df             = opts$half_t_df,
    bf_comp               = opts$bayes_factor_computation,
    bridge_samples        = opts$bridge_sampling_samples,
    samples               = opts$samples,
    chains                = opts$chains,
    set_seed              = opts$set_seed,
    seed                  = opts$seed
  )

  kept_df <- sub_df[fit$ok_mask, , drop = FALSE]
  post_named <- stats::setNames(fit$posterior_models, fit$posterior_names)
  logml_named <- stats::setNames(fit$logml, fit$logml_names)

  # 1. Posterior Estimates per Model table
  mu_sym <- "\u03bc"
  tau_sym <- "\u03c4"
  bf_title <- .cochrane_bf_col_title(opts$bayes_factor_type)
  mod_type <- opts$model

  if (identical(mod_type, "averaging")) {
    het_bf <- .cochrane_bma_calc_bf_heterogeneity(fit$prior_models, post_named, logml_named)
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
    row_bf10   <- c(fit$bf_matrix["fixed_H1", "fixed_H0"],
                    fit$bf_matrix["random_H1", "random_H0"],
                    fit$bf_matrix["random_H1", "fixed_H1"],
                    fit$inclusion_bf,
                    het_bf$bf)
    is_mu_row  <- c(TRUE, TRUE, FALSE, TRUE, FALSE)
  } else if (identical(mod_type, "random")) {
    row_models <- c("Random effects", "Random effects")
    row_params <- c(mu_sym, tau_sym)
    row_mean   <- as.numeric(fit$random_estimates[c("d", "tau"), "mean"])
    row_sd     <- as.numeric(fit$random_estimates[c("d", "tau"), "sd"])
    row_lo     <- as.numeric(fit$random_estimates[c("d", "tau"), "2.5%"])
    row_hi     <- as.numeric(fit$random_estimates[c("d", "tau"), "97.5%"])
    row_bf10   <- c(fit$bf_matrix["random_H1", "random_H0"],
                    fit$bf_matrix["random_H1", "fixed_H1"])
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
    ord_est <- fit$ordered$estimates
    row_models <- c("Fixed effects", "Ordered effects", "Ordered effects", "Random effects", "Random effects")
    row_params <- c(mu_sym, mu_sym, tau_sym, mu_sym, tau_sym)
    row_mean   <- c(fit$bma_estimates["fixed", "mean"],
                    ord_est["average_effect", "mean"], ord_est["tau", "mean"],
                    fit$random_estimates["d", "mean"], fit$random_estimates["tau", "mean"])
    row_sd     <- c(fit$bma_estimates["fixed", "sd"],
                    ord_est["average_effect", "sd"], ord_est["tau", "sd"],
                    fit$random_estimates["d", "sd"], fit$random_estimates["tau", "sd"])
    row_lo     <- c(fit$bma_estimates["fixed", "2.5%"],
                    ord_est["average_effect", "2.5%"], ord_est["tau", "2.5%"],
                    fit$random_estimates["d", "2.5%"], fit$random_estimates["tau", "2.5%"])
    row_hi     <- c(fit$bma_estimates["fixed", "97.5%"],
                    ord_est["average_effect", "97.5%"], ord_est["tau", "97.5%"],
                    fit$random_estimates["d", "97.5%"], fit$random_estimates["tau", "97.5%"])
    row_bf10   <- c(fit$bf_matrix["fixed", "null"],
                    fit$bf_matrix["ordered", "null"],
                    fit$bf_matrix["ordered", "fixed"],
                    fit$bf_matrix["random", "null"],
                    fit$bf_matrix["random", "fixed"])
    is_mu_row  <- c(TRUE, TRUE, FALSE, TRUE, FALSE)
  }

  convert_bf <- function(x) {
    if (identical(opts$bayes_factor_type, "BF01")) return(1.0 / x)
    if (identical(opts$bayes_factor_type, "LogBF10")) return(log(x))
    x
  }
  row_bf_disp <- convert_bf(row_bf10)

  bma_rows <- lapply(seq_along(row_models), function(i) {
    list(
      model     = row_models[i],
      parameter = row_params[i],
      ES        = row_mean[i],
      SD        = row_sd[i],
      lb        = row_lo[i],
      ub        = row_hi[i],
      BF        = row_bf_disp[i]
    )
  })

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
    cre_bf <- convert_bf(as.numeric(fit$bf_matrix["ordered", "random"]))
    fns <- c(fns, sprintf("Bayes factor for ordered effects H\u2081 versus unconstrained random effects H\u2081 is %.3f.", cre_bf))
  }

  target_report$table(
    id      = pfx("bma_table"),
    title   = "Posterior Estimates per Model",
    columns = list(
      jaspNg::jasp_col("model",     "",      "string"),
      jaspNg::jasp_col("parameter", "",      "string"),
      jaspNg::jasp_col("ES",        "Mean",  "number"),
      jaspNg::jasp_col("SD",        "SD",    "number"),
      jaspNg::jasp_col("lb",        "Lower", "number", overtitle = "95% Credible Interval"),
      jaspNg::jasp_col("ub",        "Upper", "number", overtitle = "95% Credible Interval"),
      jaspNg::jasp_col("BF",        bf_title, "number")
    ),
    rows      = bma_rows,
    footnotes = fns
  )

  # 1b. Transformed Posterior Estimates (Dichotomous log scales)
  norm_as <- .cochrane_normalize_analyze_as(opts$analyze_as)
  if (identical(outcome_kind, "dichotomous") && norm_as %in% c("logOr", "logPor", "logRr")) {
    exp_title <- sprintf(
      "Transformed Posterior Estimates per Model: %s",
      .cochrane_dichotomous_es_label(opts$analyze_as, exponentiated = TRUE)
    )
    mu_idx <- which(is_mu_row)
    exp_rows <- lapply(mu_idx, function(i) {
      list(
        model     = row_models[i],
        parameter = row_params[i],
        ES        = exp(row_mean[i]),
        lb        = exp(row_lo[i]),
        ub        = exp(row_hi[i])
      )
    })
    target_report$table(
      id      = pfx("bma_table_exp"),
      title   = exp_title,
      columns = list(
        jaspNg::jasp_col("model",     "",         "string"),
        jaspNg::jasp_col("parameter", "",         "string"),
        jaspNg::jasp_col("ES",        "Estimate", "number"),
        jaspNg::jasp_col("lb",        "Lower",    "number", overtitle = "95% Credible Interval"),
        jaspNg::jasp_col("ub",        "Upper",    "number", overtitle = "95% Credible Interval")
      ),
      rows    = exp_rows
    )
  }

  # 2. Model Probabilities table
  if (isTRUE(opts$model_probability)) {
    if (identical(mod_type, "averaging")) {
      mp_labels <- c("Fixed H\u2080", "Fixed H\u2081", "Random H\u2080", "Random H\u2081")
      mp_prior  <- fit$prior_models[1:4]
      mp_post   <- as.numeric(post_named[c("fixed_H0", "fixed_H1", "random_H0", "random_H1")])
    } else if (identical(mod_type, "fixed")) {
      mp_labels <- c("Fixed H\u2080", "Fixed H\u2081")
      mp_prior  <- fit$prior_models[1:2]
      mp_post   <- as.numeric(post_named[c("fixed_H0", "fixed_H1")])
    } else if (identical(mod_type, "random")) {
      mp_labels <- c("Random H\u2080", "Random H\u2081")
      mp_prior  <- fit$prior_models[3:4]
      mp_post   <- as.numeric(post_named[c("random_H0", "random_H1")])
    } else {
      mp_labels <- c("Fixed H\u2080", "Fixed H\u2081", "Ordered H\u2081", "Random H\u2081")
      mp_prior  <- fit$prior_models[1:4]
      mp_post   <- as.numeric(fit$posterior_models[1:4])
    }
    mp_rows <- lapply(seq_along(mp_labels), function(i) {
      list(model = mp_labels[i], priorProb = mp_prior[i], postProb = mp_post[i])
    })
    target_report$table(
      id      = pfx("model_probability_table"),
      title   = "Model Probabilities",
      columns = list(
        jaspNg::jasp_col("model",     "",          "string"),
        jaspNg::jasp_col("priorProb", "Prior",     "number"),
        jaspNg::jasp_col("postProb",  "Posterior", "number")
      ),
      rows    = mp_rows
    )
  }

  # 3. Effect Sizes per Study table
  if (isTRUE(opts$effect_size_per_study)) {
    es_cols <- list(
      jaspNg::jasp_col("study",      "",         "string"),
      jaspNg::jasp_col("observedES", "Observed", "number")
    )
    use_est <- !identical(mod_type, "fixed")
    if (use_est) {
      es_cols[[length(es_cols) + 1L]] <- jaspNg::jasp_col("estimatedES",    "Mean",  "number", overtitle = "Estimated")
      es_cols[[length(es_cols) + 1L]] <- jaspNg::jasp_col("estimatedLower", "Lower", "number", overtitle = "Estimated")
      es_cols[[length(es_cols) + 1L]] <- jaspNg::jasp_col("estimatedUpper", "Upper", "number", overtitle = "Estimated")
    }
    est_src <- if (identical(mod_type, "constrainedRandom")) {
      list(mean = fit$ordered$dstudy_mean, lo = fit$ordered$dstudy_lo, hi = fit$ordered$dstudy_hi)
    } else {
      list(mean = fit$random_dstudy$mean, lo = fit$random_dstudy$lo, hi = fit$random_dstudy$hi)
    }
    es_rows <- lapply(seq_len(fit$k), function(i) {
      rr <- list(study = kept_df$studyLabel[i], observedES = fit$yi[i])
      if (use_est) {
        rr$estimatedES    <- est_src$mean[i]
        rr$estimatedLower <- est_src$lo[i]
        rr$estimatedUpper <- est_src$hi[i]
      }
      rr
    })
    fn_es <- if (identical(mod_type, "constrainedRandom")) {
      c("Posterior mean and 95% credible interval estimates from the constrained random effects model.")
    } else if (use_est) {
      c("Posterior mean and 95% credible interval estimates from the random effects model.")
    } else {
      NULL
    }
    target_report$table(
      id        = pfx("effect_size_per_study_table"),
      title     = "Effect Sizes per Study",
      columns   = es_cols,
      rows      = es_rows,
      footnotes = fn_es
    )
  }

  # 4. Prior plots
  .cochrane_emit_bma_prior_plots(target_report, opts, id_prefix = id_prefix)

  # 5. Prior and Posterior plots
  if (isTRUE(opts$prior_posterior)) {
    .cochrane_add_section(target_report, pfx("prior_posterior"), "Prior and Posteriors", function(ppsec) {
      # Effect size plot
      primary_g <- switch(mod_type,
        "fixed"             = fit$fixed_d_grid,
        "random"            = fit$random_d_grid,
        "constrainedRandom" = fit$ordered$d_grid,
        fit$bma_d_grid
      )
      primary_lbl <- switch(mod_type,
        "fixed"             = "Fixed H\u2081",
        "random"            = "Random H\u2081",
        "constrainedRandom" = "Ordered H\u2081",
        "Averaged H\u2081"
      )
      keep_g <- primary_g$y_post > 1e-4
      if (sum(keep_g) < 5L) keep_g <- rep(TRUE, length(primary_g$x))
      xg <- primary_g$x[keep_g]
      yp <- primary_g$y_post[keep_g]
      y0 <- primary_g$y_prior[keep_g]

      parts_es <- list(
        data.frame(x = xg, density = yp, curve = primary_lbl, stringsAsFactors = FALSE),
        data.frame(x = xg, density = y0, curve = "Prior H\u2081", stringsAsFactors = FALSE)
      )
      ord_es <- c(primary_lbl, "Prior H\u2081")
      if (isTRUE(opts$prior_posterior_fixed_and_random) && mod_type %in% c("averaging", "constrainedRandom")) {
        f_g <- fit$fixed_d_grid
        r_g <- fit$random_d_grid
        kf <- f_g$x >= min(xg) & f_g$x <= max(xg)
        kr <- r_g$x >= min(xg) & r_g$x <= max(xg)
        if (sum(kf) >= 2L) parts_es[[length(parts_es) + 1L]] <- data.frame(x = f_g$x[kf], density = f_g$y_post[kf], curve = "Fixed H\u2081", stringsAsFactors = FALSE)
        if (sum(kr) >= 2L) parts_es[[length(parts_es) + 1L]] <- data.frame(x = r_g$x[kr], density = r_g$y_post[kr], curve = "Random H\u2081", stringsAsFactors = FALSE)
        ord_es <- c("Fixed H\u2081", "Random H\u2081", primary_lbl, "Prior H\u2081")
      }
      curves_es <- do.call(rbind, parts_es)

      rk_es <- .cochrane_bma_model_row_key(mod_type)
      cri_es <- as.numeric(fit$bma_estimates[rk_es, c("2.5%", "97.5%")])
      mean_es <- as.numeric(fit$bma_estimates[rk_es, "mean"])
      shade_es <- if (isTRUE(opts$prior_posterior_ci)) {
        idx_s <- xg >= cri_es[1L] & xg <= cri_es[2L]
        if (sum(idx_s) >= 2L) data.frame(x = xg[idx_s], density = yp[idx_s]) else NULL
      } else {
        NULL
      }
      bf_es_val <- switch(mod_type,
        "fixed"             = as.numeric(fit$bf_matrix["fixed_H1", "fixed_H0"]),
        "random"            = as.numeric(fit$bf_matrix["random_H1", "random_H0"]),
        "constrainedRandom" = as.numeric(fit$bf_matrix["ordered", "null"]),
        as.numeric(fit$inclusion_bf)
      )
      lbf_es_val <- if (is.finite(bf_es_val) && bf_es_val > 0) log(bf_es_val) else NA_real_

      spec_pp_es <- .cochrane_plot_bma_prior_posterior(
        curves_df            = curves_es,
        curve_order          = unique(ord_es),
        parameter_label      = "Effect size \u03bc",
        shade_df             = shade_es,
        show_additional_info = opts$prior_posterior_additional_info,
        bf10                 = bf_es_val,
        log_bf10             = lbf_es_val,
        bf_type              = opts$bayes_factor_type,
        mean_est             = mean_es,
        ci_lower             = cri_es[1L],
        ci_upper             = cri_es[2L],
        width                = opts$plot_width,
        height               = opts$plot_height
      )
      ppsec$plot(pfx("prior_posterior_es"), "Effect size", spec_pp_es,
                 width = opts$plot_width, height = opts$plot_height)

      # Heterogeneity plot (when model != fixed)
      if (!identical(mod_type, "fixed")) {
        tau_g <- if (identical(mod_type, "constrainedRandom")) fit$ordered$tau_grid else fit$random_tau_grid
        tau_lbl <- if (identical(mod_type, "constrainedRandom")) "Ordered H\u2081" else "Random H\u2081"
        kt <- tau_g$y_post > 1e-4
        if (sum(kt) < 5L) kt <- rep(TRUE, length(tau_g$x))
        xt <- tau_g$x[kt]
        ypt <- tau_g$y_post[kt]
        y0t <- tau_g$y_prior[kt]

        parts_se <- list(
          data.frame(x = xt, density = ypt, curve = tau_lbl, stringsAsFactors = FALSE),
          data.frame(x = xt, density = y0t, curve = "Prior H\u2081", stringsAsFactors = FALSE)
        )
        ord_se <- c(tau_lbl, "Prior H\u2081")
        if (isTRUE(opts$prior_posterior_fixed_and_random) && identical(mod_type, "constrainedRandom")) {
          rt <- fit$random_tau_grid
          kr <- rt$x >= min(xt) & rt$x <= max(xt)
          if (sum(kr) >= 2L) {
            parts_se[[length(parts_se) + 1L]] <- data.frame(x = rt$x[kr], density = rt$y_post[kr], curve = "Random H\u2081", stringsAsFactors = FALSE)
            ord_se <- c("Ordered H\u2081", "Random H\u2081", "Prior H\u2081")
          }
        }
        curves_se <- do.call(rbind, parts_se)
        tau_est_mat <- if (identical(mod_type, "constrainedRandom")) fit$ordered$estimates else fit$random_estimates
        cri_se <- as.numeric(tau_est_mat["tau", c("2.5%", "97.5%")])
        mean_se <- as.numeric(tau_est_mat["tau", "mean"])
        shade_se <- if (isTRUE(opts$prior_posterior_ci)) {
          idx_s <- xt >= cri_se[1L] & xt <= cri_se[2L]
          if (sum(idx_s) >= 2L) data.frame(x = xt[idx_s], density = ypt[idx_s]) else NULL
        } else {
          NULL
        }
        bf_se_val <- if (identical(mod_type, "constrainedRandom")) {
          as.numeric(fit$bf_matrix["ordered", "fixed"])
        } else {
          as.numeric(fit$bf_matrix["random_H1", "fixed_H1"])
        }
        lbf_se_val <- if (is.finite(bf_se_val) && bf_se_val > 0) log(bf_se_val) else NA_real_

        spec_pp_se <- .cochrane_plot_bma_prior_posterior(
          curves_df            = curves_se,
          curve_order          = unique(ord_se),
          parameter_label      = "Heterogeneity \u03c4",
          shade_df             = shade_se,
          show_additional_info = opts$prior_posterior_additional_info,
          bf10                 = bf_se_val,
          log_bf10             = lbf_se_val,
          bf_type              = opts$bayes_factor_type,
          mean_est             = mean_se,
          ci_lower             = cri_se[1L],
          ci_upper             = cri_se[2L],
          bf_label_override    = if (identical(opts$bayes_factor_type, "BF01")) "BF\u2080\u2081 (heterogeneity)" else "BF\u2081\u2080 (heterogeneity)",
          width                = opts$plot_width,
          height               = opts$plot_height
        )
        ppsec$plot(pfx("prior_posterior_se"), "Heterogeneity", spec_pp_se,
                   width = opts$plot_width, height = opts$plot_height)
      }
    })
  }

  # Sequential results (computed on demand only when cumulative forest or sequential plots requested)
  need_seq <- isTRUE(opts$cumulative_forest_plot) || isTRUE(opts$bf_sequential_plot) ||
    isTRUE(opts$model_probability_sequential_plot)
  seq_res <- NULL
  if (need_seq) {
    seq_res <- cochrane_bma_sequential_step(
      full_fit              = fit,
      model                 = opts$model,
      constrained_direction = opts$constrained_random_direction,
      prior_f0              = opts$prior_model_probability_fixed_null,
      prior_f1              = opts$prior_model_probability_fixed_alternative,
      prior_r0              = opts$prior_model_probability_random_null,
      prior_r1              = opts$prior_model_probability_random_alternative,
      prior_effect_size     = opts$prior_effect_size,
      cauchy_location       = opts$cauchy_location,
      cauchy_scale          = opts$cauchy_scale,
      normal_mean           = opts$normal_mean,
      normal_sd             = opts$normal_sd,
      t_location            = opts$t_location,
      t_scale               = opts$t_scale,
      t_df                  = opts$t_df,
      trunc_lower           = opts$truncation_lower_bound,
      trunc_lower_val       = opts$truncation_lower_bound_value,
      trunc_upper           = opts$truncation_upper_bound,
      trunc_upper_val       = opts$truncation_upper_bound_value,
      prior_standard_error  = opts$prior_standard_error,
      inv_gamma_shape       = opts$inverse_gamma_shape,
      inv_gamma_scale       = opts$inverse_gamma_scale,
      half_t_scale          = opts$half_t_scale,
      half_t_df             = opts$half_t_df,
      bf_comp               = opts$bayes_factor_computation,
      bridge_samples        = opts$bridge_sampling_samples,
      samples               = opts$samples,
      chains                = opts$chains,
      set_seed              = opts$set_seed,
      seed                  = opts$seed
    )
  }

  # 6. Forest plot & Cumulative forest plot
  if (isTRUE(opts$forest_plot) || isTRUE(opts$cumulative_forest_plot)) {
    .cochrane_add_section(target_report, pfx("forest_plots"), "Forest Plot", function(fsec) {
      if (isTRUE(opts$forest_plot)) {
        sort_perm <- switch(as.character(opts$forest_plot_order)[1L],
          "yearAscending"        = order(kept_df$studyYear),
          "yearDescending"       = order(kept_df$studyYear, decreasing = TRUE),
          "effectSizeAscending"  = order(kept_df$effectSize),
          "effectSizeDescending" = order(kept_df$effectSize, decreasing = TRUE),
          seq_len(nrow(kept_df))
        )

        z95 <- stats::qnorm(0.975)
        obs_es <- fit$yi[sort_perm]
        obs_se <- fit$sei[sort_perm]
        obs_lo <- obs_es - z95 * obs_se
        obs_hi <- obs_es + z95 * obs_se
        obs_w  <- 1.0 / (obs_se^2)

        eff_mode <- if (identical(mod_type, "fixed")) "observed" else opts$forest_plot_effect
        est_src <- if (identical(mod_type, "constrainedRandom")) {
          list(mean = fit$ordered$dstudy_mean, lo = fit$ordered$dstudy_lo,
               hi = fit$ordered$dstudy_hi, se = fit$ordered$dstudy_se)
        } else {
          fit$random_dstudy
        }
        est_es <- if (!identical(mod_type, "fixed")) est_src$mean[sort_perm] else NULL
        est_lo <- if (!identical(mod_type, "fixed")) est_src$lo[sort_perm] else NULL
        est_hi <- if (!identical(mod_type, "fixed")) est_src$hi[sort_perm] else NULL
        est_w  <- if (!identical(mod_type, "fixed")) 1.0 / pmax(est_src$se[sort_perm]^2, 1e-12) else NULL

        if (identical(mod_type, "averaging")) {
          d_lbl <- c("Fixed effects", "Random effects", "Averaged")
          d_es  <- as.numeric(fit$bma_estimates[c("fixed", "random", "averaged"), "mean"])
          d_lo  <- as.numeric(fit$bma_estimates[c("fixed", "random", "averaged"), "2.5%"])
          d_hi  <- as.numeric(fit$bma_estimates[c("fixed", "random", "averaged"), "97.5%"])
        } else if (identical(mod_type, "random")) {
          d_lbl <- c("Random effects")
          d_es  <- as.numeric(fit$bma_estimates["random", "mean"])
          d_lo  <- as.numeric(fit$bma_estimates["random", "2.5%"])
          d_hi  <- as.numeric(fit$bma_estimates["random", "97.5%"])
        } else if (identical(mod_type, "fixed")) {
          d_lbl <- c("Fixed effects")
          d_es  <- as.numeric(fit$bma_estimates["fixed", "mean"])
          d_lo  <- as.numeric(fit$bma_estimates["fixed", "2.5%"])
          d_hi  <- as.numeric(fit$bma_estimates["fixed", "97.5%"])
        } else {
          d_lbl <- c("Fixed effects", "Ordered effects", "Random effects")
          d_es  <- as.numeric(fit$bma_estimates[c("fixed", "ordered", "random"), "mean"])
          d_lo  <- as.numeric(fit$bma_estimates[c("fixed", "ordered", "random"), "2.5%"])
          d_hi  <- as.numeric(fit$bma_estimates[c("fixed", "ordered", "random"), "97.5%"])
        }

        fp_title <- switch(eff_mode,
          "estimated" = "Estimated study effects",
          "both"      = "Observed and estimated study effects",
          "Observed study effects"
        )
        spec_fp <- .cochrane_plot_bma_forest(
          study_labels   = kept_df$studyLabel[sort_perm],
          obs_es         = obs_es,
          obs_lo         = obs_lo,
          obs_hi         = obs_hi,
          obs_w          = obs_w,
          est_es         = est_es,
          est_lo         = est_lo,
          est_hi         = est_hi,
          est_w          = est_w,
          is_added       = kept_df$isAdded[sort_perm],
          diamond_labels = d_lbl,
          diamond_es     = d_es,
          diamond_lo     = d_lo,
          diamond_hi     = d_hi,
          effect_mode    = eff_mode,
          x_label        = "Effect size \u03bc",
          show_labels    = opts$forest_plot_label,
          width          = max(540L, opts$plot_width)
        )
        fsec$plot(pfx("forest_plot"), fp_title, spec_fp,
                  width = max(540L, opts$plot_width),
                  height = max(220L, min(960L, 28L * (fit$k + length(d_lbl)) + 60L)))
      }

      if (isTRUE(opts$cumulative_forest_plot) && !is.null(seq_res)) {
        sl <- kept_df$studyLabel
        step_lbls <- paste0("+ ", sl)
        if (length(step_lbls) >= 2L) {
          step_lbls[2L] <- sprintf("+ %s & %s", sl[1L], sl[2L])
        }
        step_lbls[1L] <- "Prior"

        idx_keep <- if (isTRUE(opts$cumulative_forest_plot_prior)) seq_along(step_lbls) else seq.int(2L, length(step_lbls))
        spec_cf <- .cochrane_plot_bma_cum_forest(
          step_labels = step_lbls[idx_keep],
          mean_vals   = seq_res$mean[idx_keep],
          ci_lo       = seq_res$lo[idx_keep],
          ci_hi       = seq_res$hi[idx_keep],
          width       = max(520L, opts$plot_width)
        )
        fsec$plot(pfx("cum_forest_plot"), "Cumulative forest plot", spec_cf,
                  width = max(520L, opts$plot_width),
                  height = max(220L, min(860L, 28L * length(idx_keep) + 60L)))
      }
    })
  }

  # 7. Sequential Analysis plots
  if ((isTRUE(opts$bf_sequential_plot) || isTRUE(opts$model_probability_sequential_plot)) && !is.null(seq_res)) {
    .cochrane_add_section(target_report, pfx("sequential_plots"), "Sequential Analysis", function(ssec) {
      n_vec <- seq_len(fit$k)

      if (isTRUE(opts$bf_sequential_plot)) {
        if (any(!is.finite(seq_res$lbf_es))) {
          ssec$callout(pfx("seq_bf_es_err"), "Plotting failed: The Bayes factors contain non-finite values.",
                       level = "warning", title = "Bayes factors effect size")
        } else {
          spec_seq_es <- jaspGraphsNg::jg_bf_sequential(
            n                   = n_vec,
            bf10                = seq_res$bf_es,
            log_bf10            = seq_res$lbf_es,
            hypothesis          = "two-sided",
            bf_type             = opts$bayes_factor_type,
            show_evidence_bands = TRUE,
            show_pizza          = TRUE,
            width               = opts$plot_width,
            height              = opts$plot_height
          )
          ssec$plot(pfx("seq_bf_es"), "Bayes factors effect size", spec_seq_es,
                    width = opts$plot_width, height = opts$plot_height)
        }

        if (!identical(mod_type, "fixed")) {
          if (any(!is.finite(seq_res$lbf_se))) {
            ssec$callout(pfx("seq_bf_se_err"), "Plotting failed: The heterogeneity Bayes factors contain non-finite values.",
                         level = "warning", title = "Bayes factors heterogeneity")
          } else {
            spec_seq_se <- jaspGraphsNg::jg_bf_sequential(
              n                   = n_vec,
              bf10                = seq_res$bf_se,
              log_bf10            = seq_res$lbf_se,
              hypothesis          = "two-sided",
              bf_type             = opts$bayes_factor_type,
              show_evidence_bands = TRUE,
              show_pizza          = TRUE,
              width               = opts$plot_width,
              height              = opts$plot_height
            )
            ssec$plot(pfx("seq_bf_se"), "Bayes factors heterogeneity", spec_seq_se,
                      width = opts$plot_width, height = opts$plot_height)
          }
        }
      }

      if (isTRUE(opts$model_probability_sequential_plot)) {
        n_pmp <- c(0L, seq.int(2L, fit$k))
        if (identical(mod_type, "fixed")) {
          pmp_sub <- seq_res$pmp_mat[, 1:2, drop = FALSE]
          pmp_lbls <- c("Fixed H\u2080", "Fixed H\u2081")
        } else if (identical(mod_type, "random")) {
          pmp_sub <- seq_res$pmp_mat[, 3:4, drop = FALSE]
          pmp_lbls <- c("Random H\u2080", "Random H\u2081")
        } else if (identical(mod_type, "constrainedRandom")) {
          pmp_sub <- seq_res$pmp_mat[, 1:4, drop = FALSE]
          pmp_lbls <- c("Fixed H\u2080", "Fixed H\u2081", "Ordered H\u2081", "Random H\u2081")
        } else {
          pmp_sub <- seq_res$pmp_mat[, 1:4, drop = FALSE]
          pmp_lbls <- c("Fixed H\u2080", "Fixed H\u2081", "Random H\u2080", "Random H\u2081")
        }
        spec_pmp <- .cochrane_plot_bma_seq_pmp(
          n_studies_vec = n_pmp,
          prob_matrix   = pmp_sub,
          model_labels  = pmp_lbls,
          width         = opts$plot_width,
          height        = max(320L, opts$plot_height)
        )
        ssec$plot(pfx("seq_pmp"), "Posterior model probabilities", spec_pmp,
                  width = opts$plot_width, height = max(320L, opts$plot_height))
      }
    })
  }

  invisible(NULL)
}

.cochrane_run_bayesian <- function(data, opts, outcome_kind = c("continuous", "dichotomous")) {
  outcome_kind <- match.arg(outcome_kind)
  report <- jaspNg::jasp_report()

  if (identical(outcome_kind, "dichotomous")) {
    report$callout(
      id      = "prior_warning",
      title   = "Prior Distribution Notice",
      content = "Please note that the default prior distributions for the effect sizes and heterogeneity were not developed for dichotomous outcomes. As a consequence, the Bayes factors for the presence/absence of the effect/heterogeneity are not guaranteed to behave well.",
      level   = "warning"
    )
  }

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

  .cochrane_export_datasets(report, dataset, opts, data = data)

  if (is.null(dataset) || nrow(dataset) == 0L) {
    # Prior plots can still be displayed before selecting a meta-analysis
    .cochrane_emit_bma_prior_plots(report, opts, id_prefix = "")
    return(report)
  }

  if (identical(opts$analyze_data, "individually")) {
    base_df <- dataset[!dataset$isAdded, , drop = FALSE]
    uniq_df <- base_df[!duplicated(base_df$titleMetaAnalysis), , drop = FALSE]
    uniq_df <- uniq_df[order(uniq_df$order), , drop = FALSE]
    titles <- uniq_df$titleMetaAnalysis
    n_tot <- length(titles)

    # Loop OUTSIDE jasp_step() calls for per-meta-analysis CAS independence
    pb <- jaspNg::jasp_progress("Analyzing Cochrane Bayesian meta-analyses", total = n_tot)
    for (idx in seq_len(n_tot)) {
      jaspNg::jasp_check_cancelled()
      ma_title <- titles[idx]
      sub_df <- dataset[dataset$isAdded | dataset$titleMetaAnalysis == ma_title, , drop = FALSE]
      rownames(sub_df) <- NULL
      sec_id <- paste0("ma_", idx, "_", jaspNg::jasp_slug_id(ma_title))
      .cochrane_add_section(report, sec_id, ma_title, function(sec) {
        .cochrane_emit_bayesian_unit(sec, sub_df, opts, outcome_kind, id_prefix = paste0("ma", idx))
      })
      pb$advance(1, message = sprintf("Analyzed %s (%d/%d)", ma_title, idx, n_tot))
    }
    pb$finish()
  } else {
    .cochrane_emit_bayesian_unit(report, dataset, opts, outcome_kind, id_prefix = "")
  }

  report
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
