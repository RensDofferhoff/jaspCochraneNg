# Typed QML option schemas and label/method helpers for `jaspCochraneNg`.

.cochrane_common_option_fields <- function() {
  list(
    selection_type       = jaspNg::opt_enum(
      c("selectionTopics", "selectionKeywords", "selectionTextSearch"),
      default = "selectionTopics"
    ),
    topics_selected      = jaspNg::opt_vars(default = character(0)),
    keywords_selected    = jaspNg::opt_vars(default = character(0)),
    keywords_search      = jaspNg::opt_string(default = ""),
    text_search          = jaspNg::opt_string(default = ""),
    reviews              = jaspNg::opt_list(default = list()),
    change_target_group  = jaspNg::opt_bool(default = FALSE),
    target_group         = jaspNg::opt_list(default = list()),
    analyze_data         = jaspNg::opt_enum(c("individually", "pooled"), default = "individually"),
    analyze_as           = jaspNg::opt_enum(
      c("logOr", "logPor", "logRr", "Rd", "OR", "PETO", "RR", "RD"),
      default = "logOr"
    ),
    method               = jaspNg::opt_enum(
      c(
        "Fixed Effects",
        "Maximum Likelihood",
        "Restricted ML",
        "DerSimonian-Laird",
        "Hedges",
        "Hunter-Schmidt",
        "Sidik-Jonkman",
        "Empirical Bayes",
        "Paule-Mandel"
      ),
      default = "Restricted ML"
    ),
    plot_effect_sizes    = jaspNg::opt_bool(default = FALSE),
    plot_sample_sizes    = jaspNg::opt_bool(default = FALSE),
    dist_plot_density    = jaspNg::opt_bool(default = FALSE),
    dist_plot_rug        = jaspNg::opt_bool(default = FALSE),
    bin_width_type       = jaspNg::opt_enum(
      c("sturges", "scott", "doane", "fd", "manual"),
      default = "sturges"
    ),
    number_of_bins       = jaspNg::opt_number(default = 30, min = 3, max = 10000),
    add_study            = jaspNg::opt_bool(default = FALSE),
    additional_studies   = jaspNg::opt_list(default = list()),
    export_dataset       = jaspNg::opt_bool(default = FALSE),
    export_dataset_title = jaspNg::opt_string(default = ""),
    plot_width           = jaspNg::opt_int(default = 480L, min = 100L),
    plot_height          = jaspNg::opt_int(default = 320L, min = 100L)
  )
}

CochraneClassicalOptions <- do.call(
  jaspNg::jasp_options,
  c(
    .cochrane_common_option_fields(),
    list(
      coefficient_estimate                  = jaspNg::opt_bool(default = TRUE),
      coefficient_ci                        = jaspNg::opt_bool(default = FALSE),
      coefficient_ci_level                  = jaspNg::opt_ci(default = 0.95),
      estimate_test                         = jaspNg::opt_enum(c("z", "knha"), default = "z"),
      covariance_matrix                     = jaspNg::opt_bool(default = FALSE),
      fit_measure                           = jaspNg::opt_bool(default = FALSE),
      forest_plot                           = jaspNg::opt_bool(default = FALSE),
      forest_plot_label                     = jaspNg::opt_bool(default = TRUE),
      forest_plot_order                     = jaspNg::opt_enum(
        c("yearAscending", "yearDescending", "effectSizeAscending", "effectSizeDescending"),
        default = "yearDescending"
      ),
      funnel_plot                           = jaspNg::opt_bool(default = FALSE),
      funnel_plot_rank_test_asymmetry       = jaspNg::opt_bool(default = FALSE),
      funnel_plot_regression_test_asymmetry = jaspNg::opt_bool(default = FALSE),
      residual_parameter                    = jaspNg::opt_bool(default = TRUE),
      trim_fill_analysis                    = jaspNg::opt_bool(default = FALSE),
      profile_plot                          = jaspNg::opt_bool(default = FALSE),
      diagnostic_plot                       = jaspNg::opt_bool(default = FALSE),
      diagnostic_qq_plot                    = jaspNg::opt_bool(default = TRUE),
      fail_safe_n                           = jaspNg::opt_bool(default = FALSE),
      casewise_diagnostics                  = jaspNg::opt_bool(default = FALSE)
    )
  )
)

CochraneBayesianOptions <- do.call(
  jaspNg::jasp_options,
  c(
    .cochrane_common_option_fields(),
    list(
      model                                     = jaspNg::opt_enum(
        c("fixed", "random", "averaging", "constrainedRandom"),
        default = "averaging"
      ),
      constrained_random_direction              = jaspNg::opt_enum(
        c("positive", "negative"),
        default = "positive"
      ),
      model_probability                         = jaspNg::opt_bool(default = FALSE),
      effect_size_per_study                     = jaspNg::opt_bool(default = FALSE),
      bayes_factor_type                         = jaspNg::opt_enum(
        c("BF10", "BF01", "LogBF10"),
        default = "BF10"
      ),
      forest_plot                               = jaspNg::opt_bool(default = TRUE),
      forest_plot_effect                        = jaspNg::opt_enum(
        c("observed", "estimated", "both"),
        default = "observed"
      ),
      forest_plot_label                         = jaspNg::opt_bool(default = TRUE),
      forest_plot_order                         = jaspNg::opt_enum(
        c("yearAscending", "yearDescending", "effectSizeAscending", "effectSizeDescending"),
        default = "yearDescending"
      ),
      forest_plot_row_order                     = jaspNg::opt_enum(
        c("ascending", "descending", "rowOrder"),
        default = "ascending"
      ),
      cumulative_forest_plot                    = jaspNg::opt_bool(default = FALSE),
      cumulative_forest_plot_prior              = jaspNg::opt_bool(default = FALSE),
      prior_posterior                           = jaspNg::opt_bool(default = FALSE),
      prior_posterior_additional_info           = jaspNg::opt_bool(default = FALSE),
      prior_posterior_fixed_and_random          = jaspNg::opt_bool(default = FALSE),
      prior_posterior_ci                        = jaspNg::opt_bool(default = FALSE),
      bf_sequential_plot                        = jaspNg::opt_bool(default = FALSE),
      model_probability_sequential_plot         = jaspNg::opt_bool(default = FALSE),
      prior_effect_size                         = jaspNg::opt_enum(
        c("cauchy", "normal", "t"),
        default = "cauchy"
      ),
      cauchy_location                           = jaspNg::opt_number(default = 0),
      cauchy_scale                              = jaspNg::opt_number(default = 0.707, min = 1e-6),
      normal_mean                               = jaspNg::opt_number(default = 0),
      normal_sd                                 = jaspNg::opt_number(default = 0.707, min = 1e-6),
      t_location                                = jaspNg::opt_number(default = 0),
      t_scale                                   = jaspNg::opt_number(default = 0.707, min = 1e-6),
      t_df                                      = jaspNg::opt_int(default = 1L, min = 1L),
      truncation_lower_bound                    = jaspNg::opt_bool(default = FALSE),
      truncation_lower_bound_value              = jaspNg::opt_number(default = 0),
      truncation_upper_bound                    = jaspNg::opt_bool(default = FALSE),
      truncation_upper_bound_value              = jaspNg::opt_number(default = 0),
      prior_standard_error                      = jaspNg::opt_enum(
        c("inverseGamma", "halfT"),
        default = "inverseGamma"
      ),
      inverse_gamma_shape                       = jaspNg::opt_number(default = 1, min = 1e-6),
      inverse_gamma_scale                       = jaspNg::opt_number(default = 0.15, min = 1e-6),
      half_t_scale                              = jaspNg::opt_number(default = 0.707, min = 1e-6),
      half_t_df                                 = jaspNg::opt_int(default = 1L, min = 1L),
      prior_plot                                = jaspNg::opt_bool(default = FALSE),
      prior_model_probability_fixed_null        = jaspNg::opt_number(default = 0.25, min = 0),
      prior_model_probability_fixed_alternative = jaspNg::opt_number(default = 0.25, min = 0),
      prior_model_probability_random_null       = jaspNg::opt_number(default = 0.25, min = 0),
      prior_model_probability_random_alternative = jaspNg::opt_number(default = 0.25, min = 0),
      samples                                   = jaspNg::opt_int(default = 2000L, min = 100L, max = 1000000L),
      chains                                    = jaspNg::opt_int(default = 4L, min = 1L, max = 10L),
      set_seed                                  = jaspNg::opt_bool(default = FALSE),
      seed                                      = jaspNg::opt_int(default = 1L),
      bayes_factor_computation                  = jaspNg::opt_enum(
        c("integration", "bridgeSampling"),
        default = "integration"
      ),
      bridge_sampling_samples                   = jaspNg::opt_int(default = 5000L, min = 100L, max = 1000000L)
    )
  )
)

.cochrane_normalize_analyze_as <- function(analyze_as) {
  v <- as.character(analyze_as %||% "logOr")[1L]
  switch(v,
    "OR"     = "logOr",
    "PETO"   = "logPor",
    "RR"     = "logRr",
    "RD"     = "Rd",
    "logOr"  = "logOr",
    "logPor" = "logPor",
    "logRr"  = "logRr",
    "Rd"     = "Rd",
    "logOr"
  )
}

.cochrane_escalc_measure <- function(analyze_as) {
  switch(.cochrane_normalize_analyze_as(analyze_as),
    "logOr"  = "OR",
    "logPor" = "PETO",
    "logRr"  = "RR",
    "Rd"     = "RD",
    "OR"
  )
}

.cochrane_dichotomous_es_label <- function(analyze_as, exponentiated = FALSE) {
  norm <- .cochrane_normalize_analyze_as(analyze_as)
  if (isTRUE(exponentiated)) {
    switch(norm,
      "logOr"  = "Odds Ratio",
      "logPor" = "Peto's Odds Ratio",
      "logRr"  = "Risk Ratio",
      "Rd"     = "Risk Difference",
      "Odds Ratio"
    )
  } else {
    switch(norm,
      "logOr"  = "Log(Odds Ratio)",
      "logPor" = "Log(Peto's Odds Ratio)",
      "logRr"  = "Log(Risk Ratio)",
      "Rd"     = "Risk Difference",
      "Log(Odds Ratio)"
    )
  }
}

.cochrane_plot_var_label <- function(variable, outcome_kind, analyze_as = "logOr") {
  if (identical(variable, "sampleSize")) {
    return("Sample Size")
  }
  if (identical(outcome_kind, "dichotomous")) {
    .cochrane_dichotomous_es_label(analyze_as, exponentiated = FALSE)
  } else {
    "Effect Size"
  }
}

.cochrane_rma_method_code <- function(method) {
  switch(as.character(method)[1L],
    "Fixed Effects"      = "FE",
    "Maximum Likelihood" = "ML",
    "Restricted ML"      = "REML",
    "DerSimonian-Laird"  = "DL",
    "Hedges"             = "HE",
    "Hunter-Schmidt"     = "HS",
    "Sidik-Jonkman"      = "SJ",
    "Empirical Bayes"    = "EB",
    "Paule-Mandel"       = "PM",
    "REML"
  )
}

.cochrane_bf_col_title <- function(bf_type) {
  switch(as.character(bf_type)[1L],
    "BF01"    = "BF\u2080\u2081",
    "LogBF10" = "Log(BF\u2081\u2080)",
    "BF\u2081\u2080"
  )
}

.cochrane_fmt_ci_pct <- function(ci_level) {
  v <- as.numeric(ci_level)[1L]
  if (v <= 1.0) v <- v * 100.0
  format(v, digits = 4L, drop0trailing = TRUE)
}

.cochrane_add_section <- function(report, id, title, builder_fn, collapsed_by_default = FALSE) {
  sub <- jaspNg::jasp_report(output_dir = report$.default_output_dir)
  builder_fn(sub)
  if (length(sub$.nodes) > 0L) {
    report$section(
      id                   = jaspNg::jasp_slug_id(id),
      title                = title,
      children             = sub$.nodes,
      collapsed_by_default = isTRUE(collapsed_by_default)
    )
  }
  invisible(NULL)
}

.cochrane_decode_user_text <- function(text, data = NULL) {
  if (is.null(text) || length(text) == 0L) return(character(0))
  s <- as.character(text)
  if (!is.null(data) && (is.environment(data) || is.list(data)) && is.function(data[["decode_text"]])) {
    vapply(s, function(x) {
      if (is.na(x) || !nzchar(x)) return(x)
      data$decode_text(x)
    }, character(1L), USE.NAMES = FALSE)
  } else {
    jaspNg::jasp_decode(s)
  }
}

`%||%` <- function(x, y) if (is.null(x)) y else x
