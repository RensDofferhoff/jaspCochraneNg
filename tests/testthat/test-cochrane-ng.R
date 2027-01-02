# 4-Layer Test Suite for `jaspCochraneNg` (`metafor` + `metaBMA` pinned `cores = 1L`):
#   Layer 0: jasp_check() static QML/manifest/options/enum validation + hygiene checks
#   Layer 1: Direct numerical parity against metafor::rma() and metaBMA::meta_bma()/meta_ordered()
#            for all 4 analyses (continuous/dichotomous x classical/Bayesian), RDS filtering,
#            target-group swapping, user-added studies, and live report$output_dataset() export
#   Layer 2: Step DAG & local disk CAS warm hits (classical & Bayesian display/BF/plot toggles,
#            plus loop-outside-step independence in individually mode)
#   Layer 3: D11 `_end` encoded dataset + QML {types, value} envelopes + expect_valid_document()
#            + expect_no_leaked_tokens(check_ids = TRUE) + strict Node vega-lite@6.5.0 + vega.parse()
#            compilation of ALL emitted Vega-Lite plots (0 errors, 0 warnings)

.coch_collect_plots <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .coch_collect_plots(n$children))
    }
  }
  out
}

.coch_find_vl6_node_modules <- function() {
  cand_roots <- unique(c(
    normalizePath(file.path(getwd(), "..", "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    "/home/sp42/jasp-desktop/web/node_modules/.pnpm"
  ))
  for (rt in cand_roots) {
    if (!dir.exists(rt)) next
    dirs <- list.dirs(rt, full.names = TRUE, recursive = FALSE)
    vl6 <- dirs[grepl("^vega-lite@6\\.", basename(dirs))]
    if (length(vl6) > 0L) {
      nm_dir <- file.path(vl6[1L], "node_modules")
      if (file.exists(file.path(nm_dir, "vega-lite", "build", "index.js")) &&
          file.exists(file.path(nm_dir, "vega", "index.js"))) {
        return(nm_dir)
      }
    }
  }
  NULL
}

.coch_compile_vl6_specs <- function(plot_nodes) {
  nm_dir <- .coch_find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("cochrane_vl6_specs_", fileext = ".jsonl")
  on.exit(unlink(spec_file), add = TRUE)
  lines <- vapply(plot_nodes, function(p) {
    jaspNg::jasp_to_json(list(id = p$id, title = p$title, spec = p$spec))
  }, character(1L))
  writeLines(lines, spec_file, useBytes = TRUE)

  vl_js <- file.path(nm_dir, "vega-lite", "build", "index.js")
  vg_js <- file.path(nm_dir, "vega", "index.js")
  js_code <- paste(
    'import fs from "fs";',
    sprintf('const vl = await import(%s);', jsonlite::toJSON(vl_js, auto_unbox = TRUE)),
    sprintf('const vega = await import(%s);', jsonlite::toJSON(vg_js, auto_unbox = TRUE)),
    'const raw = fs.readFileSync(process.argv[2], "utf8").trim();',
    'const items = raw ? raw.split(/\\r?\\n/).map(l => JSON.parse(l)) : [];',
    'let errs = 0, warns = 0, checked = 0;',
    'const seen = new Set();',
    'const msgs = [];',
    'for (const it of items) {',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig); checked++;',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; msgs.push("WARN " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; msgs.push("ERR " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '  } catch (e) {',
    '    errs++; msgs.push("EXC " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ checked, total: items.length, errs, warns, msgs }));',
    sep = "\n"
  )
  js_file <- tempfile("cochrane_vl6_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_code, js_file, useBytes = TRUE)

  out <- system2(node_bin, c(js_file, spec_file), stdout = TRUE, stderr = TRUE)
  parsed <- jsonlite::fromJSON(out[length(out)], simplifyVector = FALSE)
  list(
    checked = as.integer(parsed$checked),
    total   = as.integer(parsed$total),
    errs    = as.integer(parsed$errs),
    warns   = as.integer(parsed$warns),
    msgs    = unlist(parsed$msgs, use.names = FALSE)
  )
}

# Helper fixtures for Cochrane reviews
.ethanol_reviews <- list(
  list(
    value = "[Ethanol for preventing preterm birth in threatened preterm labor] Ethanol versus placebo/control",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Number of days delivery delayed"))
  ),
  list(
    value = "[Ethanol for preventing preterm birth in threatened preterm labor] Ethanol versus other tocolytic drug",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Number of days delivery delayed"))
  )
)

.action_obs_reviews <- list(
  list(
    value = "[Action observation for upper limb rehabilitation after stroke] Action observation therapy versus control: effect on ADL",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Dependence on activities of daily living"))
  )
)

.abdom_lift_reviews <- list(
  list(
    value = "[Abdominal lift for laparoscopic cholecystectomy] Abdominal wall lift with pneumoperitoneum versus pneumoperitoneum",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Operating time"))
  )
)

.acamprosate_reviews <- list(
  list(
    value = "[Acamprosate for alcohol dependence] Acamprosate versus placebo",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Side effect: Nausea"))
  )
)

.tryptophan_reviews <- list(
  list(
    value = "[Tryptophan and 5\u2010Hydroxytryptophan for depression] L-Tryptophan and 5-HTP versus placebo for the treatment of depression",
    metaAnalyses = list(list(checkMeta = TRUE, value = "Numbers of responders"))
  )
)

.dummy_df <- data.frame(x = c(1.0, 2.0, 3.0))

# Accumulate all emitted plots across Layers 1-3 for strict Node VL6 compile gate!
.all_emitted_plots <- new.env(parent = emptyenv())
.all_emitted_plots$items <- list()
.record_plots <- function(res) {
  ps <- .coch_collect_plots(res$document$nodes)
  if (length(ps) > 0L) {
    .all_emitted_plots$items <- c(.all_emitted_plots$items, ps)
  }
}

# =============================================================================
# LAYER 0: Static QML + Manifest + Options + Package Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings and package hygiene is clean", {
  warns <- jaspNg::jasp_check(jaspCochraneNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  pkg_root <- jaspNg::jasp_pkg_ui_dir("jaspCochraneNg")
  # Check manifest fields
  manifest <- jsonlite::fromJSON(file.path(pkg_root, "jasp-module.json"), simplifyVector = FALSE)
  testthat::expect_equal(manifest$protocol_version, 2L)
  testthat::expect_identical(manifest$runner, "r-ng")
  testthat::expect_identical(manifest$runtime, "r-ng")
  testthat::expect_identical(manifest$name, "jaspCochraneNg")
  testthat::expect_identical(manifest$package, "jaspCochraneNg")
  testthat::expect_setequal(
    unlist(manifest$analyses, use.names = FALSE),
    c(
      "CochraneContinuousClassicalMetaAnalysis",
      "CochraneDichotomousClassicalMetaAnalysis",
      "CochraneContinuousBayesianMetaAnalysis",
      "CochraneDichotomousBayesianMetaAnalysis"
    )
  )

  # Check CochraneInput.qml has exportDataset & exportDatasetTitle and NO FileSelector/savePath
  input_qml <- paste(readLines(file.path(pkg_root, "qml", "CochraneInput.qml"), warn = FALSE), collapse = "\n")
  testthat::expect_false(grepl("FileSelector", input_qml, fixed = TRUE))
  testthat::expect_false(grepl("savePath", input_qml, fixed = TRUE))
  testthat::expect_true(grepl('"exportDataset"', input_qml, fixed = TRUE))
  testthat::expect_true(grepl('"exportDatasetTitle"', input_qml, fixed = TRUE))

  # Check DESCRIPTION has zero forbidden legacy deps
  desc_path <- file.path(dirname(pkg_root), "DESCRIPTION")
  if (!file.exists(desc_path)) desc_path <- system.file("DESCRIPTION", package = "jaspCochraneNg")
  if (file.exists(desc_path)) {
    desc_txt <- paste(readLines(desc_path, warn = FALSE), collapse = "\n")
    for (forb in c("jaspBase", "jaspGraphs,", "jaspGraphs\n", "jaspDescriptives", "ggplot2", "svglite", "gridExtra", "jaspResults", "jaspbayes-rs")) {
      testthat::expect_false(grepl(forb, desc_txt, fixed = TRUE), info = paste("Forbidden dep:", forb))
    }
  }

  # Verify built-in RDS databases load read-only cleanly
  c_db <- jaspCochraneNg:::.cochrane_load_database("continuous")
  d_db <- jaspCochraneNg:::.cochrane_load_database("dichotomous")
  testthat::expect_true(is.data.frame(c_db$studies) && nrow(c_db$studies) > 100000L)
  testthat::expect_true(is.data.frame(d_db$studies) && nrow(d_db$studies) > 100000L)
})

# =============================================================================
# LAYER 1A: Continuous Classical Parity against metafor::rma()
# =============================================================================

testthat::test_that("Layer 1A: Continuous Classical matches metafor::rma() + added studies + exportDataset + plots", {
  # Direct oracle from continuous.RDS + added study
  c_db <- jaspCochraneNg:::.cochrane_load_database("continuous")
  rev_titles <- vapply(.ethanol_reviews, function(r) r$value, character(1L))
  sub <- c_db$studies[c_db$studies$titleReview %in% rev_titles &
                        c_db$studies$titleMetaAnalysis == "Number of days delivery delayed" &
                        c_db$studies$titleGroup == "", , drop = FALSE]
  es_ref <- suppressWarnings(metafor::escalc(
    measure = "SMD",
    m1i = sub$group1Mean, m2i = sub$group2Mean,
    sd1i = sub$group1Sd, sd2i = sub$group2Sd,
    n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
  ))
  # Added study 1: direct ES + SE; Added study 2: ES + 95% CI
  se_ci <- (0.60 - (-0.10)) / (stats::qnorm(0.975) * 2.0)
  yi_ref  <- c(as.numeric(es_ref$yi), 0.15, 0.25)
  sei_ref <- c(sqrt(as.numeric(es_ref$vi)), 0.10, se_ci)
  slab_ref <- c(
    sprintf("%s (%s vs. %s)", sub$titleStudy, sub$group1Label, sub$group2Label),
    "Added Direct", "Added CI"
  )
  rma_ref <- metafor::rma(yi = yi_ref, sei = sei_ref, slab = slab_ref, method = "REML", test = "z", level = 95, control = list(maxiter = 500))
  cs_ref <- stats::coef(summary(rma_ref))
  fs_ref <- as.numeric(metafor::fitstats(rma_ref))
  ci_ref <- stats::confint(rma_ref, digits = 12, level = 0.95)$random
  rk_ref <- metafor::ranktest(rma_ref)
  rg_ref <- metafor::regtest(rma_ref)
  fsn_ref <- metafor::fsn(x = yi_ref, sei = sei_ref)

  res <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    options = list(
      selectionType = "selectionTextSearch",
      textSearch = "ethanol",
      reviews = .ethanol_reviews,
      analyzeData = "pooled",
      method = "Restricted ML",
      estimateTest = "z",
      addStudy = TRUE,
      additionalStudies = list(
        list(studyLabel = "Added Direct", effectSize = "0.15", effectSizeSe = "0.10", lCI = "", uCI = ""),
        list(studyLabel = "Added CI",     effectSize = "0.25", effectSizeSe = "",     lCI = "-0.10", uCI = "0.60")
      ),
      coefficientEstimate = TRUE,
      coefficientCi = TRUE,
      coefficientCiLevel = 0.95,
      covarianceMatrix = TRUE,
      fitMeasure = TRUE,
      residualParameter = TRUE,
      funnelPlotRankTestAsymmetry = TRUE,
      funnelPlotRegressionTestAsymmetry = TRUE,
      casewiseDiagnostics = TRUE,
      failSafeN = TRUE,
      plotEffectSizes = TRUE,
      plotSampleSizes = TRUE,
      distPlotDensity = TRUE,
      distPlotRug = TRUE,
      binWidthType = "scott",
      forestPlot = TRUE,
      forestPlotLabel = TRUE,
      forestPlotOrder = "yearDescending",
      funnelPlot = TRUE,
      profilePlot = TRUE,
      diagnosticPlot = TRUE,
      diagnosticQqPlot = TRUE,
      trimFillAnalysis = TRUE,
      exportDataset = TRUE,
      exportDatasetTitle = "Ethanol Pooled Export"
    )
  )
  .record_plots(res)

  # Overview table (2 reviews, excludes added studies)
  ov <- res$table("selected_overview_table")
  testthat::expect_equal(length(ov$rows), 2L)
  testthat::expect_equal(ov$rows[[1L]]$nStudies + ov$rows[[2L]]$nStudies, nrow(sub))

  # Fixed and Random Effects
  fr <- res$table("fix_rand_table")
  testthat::expect_equal(fr$rows[[1L]]$qstat, as.numeric(rma_ref$QM), tolerance = 1e-6)
  testthat::expect_equal(fr$rows[[1L]]$pval,  as.numeric(rma_ref$QMp), tolerance = 1e-6)
  testthat::expect_equal(fr$rows[[2L]]$qstat, as.numeric(rma_ref$QE), tolerance = 1e-6)
  testthat::expect_equal(fr$rows[[2L]]$df,    as.integer(rma_ref$k - rma_ref$p))
  testthat::expect_equal(fr$rows[[2L]]$pval,  as.numeric(rma_ref$QEp), tolerance = 1e-6)

  # Coefficients
  ct <- res$table("coeff_table")$rows[[1L]]
  testthat::expect_equal(ct$est,   as.numeric(cs_ref$estimate), tolerance = 1e-6)
  testthat::expect_equal(ct$se,    as.numeric(cs_ref$se), tolerance = 1e-6)
  testthat::expect_equal(ct$zval,  as.numeric(cs_ref$zval), tolerance = 1e-6)
  testthat::expect_equal(ct$pval,  as.numeric(cs_ref$pval), tolerance = 1e-6)
  testthat::expect_equal(ct$lower, as.numeric(cs_ref$ci.lb), tolerance = 1e-6)
  testthat::expect_equal(ct$upper, as.numeric(cs_ref$ci.ub), tolerance = 1e-6)

  # Fit measures
  fm <- res$table("fit_measures_table")
  testthat::expect_equal(vapply(fm$rows, function(r) r$method, numeric(1L)), fs_ref, tolerance = 1e-6)

  # Residual heterogeneity
  rh <- res$table("residual_table")
  testthat::expect_equal(vapply(rh$rows, function(r) r$est, numeric(1L)), as.numeric(ci_ref[, 1L]), tolerance = 1e-5)
  testthat::expect_equal(vapply(rh$rows, function(r) r$lower, numeric(1L)), as.numeric(ci_ref[, 2L]), tolerance = 1e-5)
  testthat::expect_equal(vapply(rh$rows, function(r) r$upper, numeric(1L)), as.numeric(ci_ref[, 3L]), tolerance = 1e-5)

  # Parameter covariances
  testthat::expect_equal(res$table("cov_mat_table")$rows[[1L]]$intercept, as.numeric(stats::vcov(rma_ref)[1L, 1L]), tolerance = 1e-6)

  # Funnel asymmetry tests
  testthat::expect_equal(res$table("rank_test_table")$rows[[1L]]$kendall, as.numeric(rk_ref$tau), tolerance = 1e-6)
  testthat::expect_equal(res$table("rank_test_table")$rows[[1L]]$pval,    as.numeric(rk_ref$pval), tolerance = 1e-6)
  testthat::expect_equal(res$table("reg_test_table")$rows[[1L]]$test,     as.numeric(rg_ref$zval), tolerance = 1e-6)
  testthat::expect_equal(res$table("reg_test_table")$rows[[1L]]$pval,     as.numeric(rg_ref$pval), tolerance = 1e-6)

  # Fail-safe N & casewise count
  testthat::expect_equal(res$table("fail_safe_table")$rows[[1L]]$fsnum, as.numeric(fsn_ref$fsnum), tolerance = 1e-6)
  testthat::expect_equal(length(res$table("casewise_table")$rows), length(yi_ref))

  # Live output_dataset export (zero host disk writes!)
  ds_out <- res$output_dataset("cochrane_dataset")
  testthat::expect_true(is.data.frame(ds_out))
  testthat::expect_equal(nrow(ds_out), length(yi_ref))
  testthat::expect_setequal(
    names(ds_out),
    c("studyLabel", "effectSize", "effectSizeSe", "sampleSize", "studyYear",
      "titleReview", "titleMetaAnalysis", "titleGroup")
  )

  # Also test knha + Fixed Effects + diagnosticQqPlot = FALSE + forestPlotLabel = FALSE + target-group swap
  res_fe <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    options = list(
      reviews = .abdom_lift_reviews,
      analyzeData = "pooled",
      method = "Fixed Effects",
      estimateTest = "knha",
      changeTargetGroup = TRUE,
      targetGroup = list(list(
        value = .abdom_lift_reviews[[1L]]$value,
        metaAnalysesGroups = list(list(
          value = "Operating time",
          checkMetaGroup = "Pneumoperitoneum",
          metaAnalysesGroupChoice = list("Abdominal wall lift", "Pneumoperitoneum")
        ))
      )),
      forestPlot = TRUE,
      forestPlotLabel = FALSE,
      profilePlot = TRUE,
      diagnosticPlot = TRUE,
      diagnosticQqPlot = FALSE
    )
  )
  .record_plots(res_fe)

  # Verify target-group swap negated the effect sizes compared to unswapped!
  res_unswap <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    options = list(
      reviews = .abdom_lift_reviews,
      analyzeData = "pooled",
      method = "Fixed Effects",
      estimateTest = "knha",
      changeTargetGroup = FALSE
    )
  )
  testthat::expect_equal(
    res_fe$table("coeff_table")$rows[[1L]]$est,
    -res_unswap$table("coeff_table")$rows[[1L]]$est,
    tolerance = 1e-6
  )
  testthat::expect_true(is.finite(res_fe$table("coeff_table")$rows[[1L]]$tval))
  testthat::expect_equal(res_fe$table("coeff_table")$rows[[1L]]$df, 3.0)
})

# =============================================================================
# LAYER 1B: Dichotomous Classical Parity against metafor::rma()
# =============================================================================

testthat::test_that("Layer 1B: Dichotomous Classical matches metafor::escalc + rma across OR/PETO/RR/RD + transformed table", {
  d_db <- jaspCochraneNg:::.cochrane_load_database("dichotomous")
  sub <- d_db$studies[d_db$studies$titleReview == .acamprosate_reviews[[1L]]$value &
                        d_db$studies$titleMetaAnalysis == "Side effect: Nausea" &
                        d_db$studies$titleGroup == "", , drop = FALSE]

  for (pair in list(c("logOr", "OR"), c("logPor", "PETO"), c("logRr", "RR"), c("Rd", "RD"))) {
    opt_as <- pair[1L]
    es_m   <- pair[2L]
    es_ref <- suppressWarnings(metafor::escalc(
      measure = es_m,
      ai = sub$group1Events, ci = sub$group2Events,
      n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
    ))
    # Add 2x2 frequency study
    es_add <- suppressWarnings(metafor::escalc(measure = es_m, ai = 12, ci = 18, n1i = 50, n2i = 52))
    rma_ref <- metafor::rma(
      yi = c(as.numeric(es_ref$yi), as.numeric(es_add$yi)),
      sei = c(sqrt(as.numeric(es_ref$vi)), sqrt(as.numeric(es_add$vi))),
      method = "DL", test = "z", level = 95
    )
    cs_ref <- stats::coef(summary(rma_ref))

    res <- jaspNg::jasp_test_run(
      jaspCochraneNg::CochraneDichotomousClassicalMetaAnalysis,
      data = .dummy_df,
      options = list(
        selectionType = "selectionTopics",
        topicsSelected = list("Drugs and Alcohol"),
        reviews = .acamprosate_reviews,
        analyzeData = "pooled",
        analyzeAs = opt_as,
        method = "DerSimonian-Laird",
        addStudy = TRUE,
        additionalStudies = list(list(
          studyLabel = "Custom 2x2 Trial", effectSize = "", effectSizeSe = "",
          x1 = "12", n1 = "50", x2 = "18", n2 = "52"
        )),
        coefficientEstimate = TRUE,
        coefficientCi = TRUE,
        forestPlot = identical(opt_as, "logOr"),
        funnelPlot = identical(opt_as, "logOr"),
        plotEffectSizes = identical(opt_as, "logOr"),
        binWidthType = "manual",
        numberOfBins = 6
      )
    )
    .record_plots(res)

    ct <- res$table("coeff_table")$rows[[1L]]
    testthat::expect_equal(ct$est,   as.numeric(cs_ref$estimate), tolerance = 1e-6, info = opt_as)
    testthat::expect_equal(ct$se,    as.numeric(cs_ref$se), tolerance = 1e-6, info = opt_as)
    testthat::expect_equal(ct$lower, as.numeric(cs_ref$ci.lb), tolerance = 1e-6, info = opt_as)
    testthat::expect_equal(ct$upper, as.numeric(cs_ref$ci.ub), tolerance = 1e-6, info = opt_as)

    if (opt_as %in% c("logOr", "logPor", "logRr")) {
      exp_row <- res$table("coeff_table_exp")$rows[[1L]]
      testthat::expect_equal(exp_row$est,   exp(as.numeric(cs_ref$estimate)), tolerance = 1e-6, info = opt_as)
      testthat::expect_equal(exp_row$lower, exp(as.numeric(cs_ref$ci.lb)), tolerance = 1e-6, info = opt_as)
      testthat::expect_equal(exp_row$upper, exp(as.numeric(cs_ref$ci.ub)), tolerance = 1e-6, info = opt_as)
    } else {
      testthat::expect_false("coeff_table_exp" %in% res$node_ids)
    }
  }
})

# =============================================================================
# LAYER 1C: Continuous Bayesian Parity against metaBMA (cores = 1L)
# =============================================================================

testthat::test_that("Layer 1C: Continuous Bayesian matches metaBMA::meta_bma & meta_ordered (cores = 1L) + all plots", {
  c_db <- jaspCochraneNg:::.cochrane_load_database("continuous")
  sub <- c_db$studies[c_db$studies$titleReview == .action_obs_reviews[[1L]]$value &
                        c_db$studies$titleMetaAnalysis == "Dependence on activities of daily living" &
                        c_db$studies$titleGroup == "", , drop = FALSE]
  es_ref <- suppressWarnings(metafor::escalc(
    measure = "SMD",
    m1i = sub$group1Mean, m2i = sub$group2Mean,
    sd1i = sub$group1Sd, sd2i = sub$group2Sd,
    n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
  ))

  # Direct metaBMA::meta_bma oracle with identical seed & cores = 1L
  d_pr <- metaBMA::prior("t", c(0, 0.707, 1), -Inf, Inf)
  t_pr <- metaBMA::prior("invgamma", c(1, 0.15), 0)
  ref_bma <- jaspNg::jasp_with_seed(42L, suppressWarnings(metaBMA::meta_bma(
    y = as.numeric(es_ref$yi), SE = sqrt(as.numeric(es_ref$vi)),
    prior = c(0.25, 0.25, 0.25, 0.25),
    d = d_pr, tau = t_pr,
    logml = "integrate", logml_iter = 5000L,
    iter = 600L, chains = 2L, cores = 1L, seed = 42L, refresh = 0L, silent_stan = TRUE
  )))

  res <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousBayesianMetaAnalysis,
    data = .dummy_df,
    options = list(
      reviews = .action_obs_reviews,
      analyzeData = "pooled",
      model = "averaging",
      bayesFactorType = "BF10",
      modelProbability = TRUE,
      effectSizePerStudy = TRUE,
      priorPlot = TRUE,
      priorPosterior = TRUE,
      priorPosteriorAdditionalInfo = TRUE,
      priorPosteriorFixedAndRandom = TRUE,
      priorPosteriorCi = TRUE,
      forestPlot = TRUE,
      forestPlotEffect = "both",
      forestPlotLabel = TRUE,
      cumulativeForestPlot = TRUE,
      cumulativeForestPlotPrior = TRUE,
      bfSequentialPlot = TRUE,
      modelProbabilitySequentialPlot = TRUE,
      samples = 600L,
      chains = 2L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  .record_plots(res)

  bt <- res$table("bma_table")
  testthat::expect_equal(length(bt$rows), 5L)
  # Fixed mu
  testthat::expect_equal(bt$rows[[1L]]$ES, as.numeric(ref_bma$estimates["fixed", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bt$rows[[1L]]$BF, as.numeric(ref_bma$BF["fixed_H1", "fixed_H0"]), tolerance = 1e-6)
  # Random mu & tau
  testthat::expect_equal(bt$rows[[2L]]$ES, as.numeric(ref_bma$estimates["random", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bt$rows[[3L]]$ES, as.numeric(ref_bma$meta$random$estimates["tau", "mean"]), tolerance = 1e-6)
  # Averaged mu & blank/NULL tau estimates
  testthat::expect_equal(bt$rows[[4L]]$ES, as.numeric(ref_bma$estimates["averaged", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bt$rows[[4L]]$BF, as.numeric(ref_bma$inclusion$incl.BF), tolerance = 1e-6)
  testthat::expect_true(is.null(bt$rows[[5L]]$ES))

  # Model Probabilities parity
  mp <- res$table("model_probability_table")
  testthat::expect_equal(
    vapply(mp$rows, function(r) r$postProb, numeric(1L)),
    as.numeric(ref_bma$posterior_models[c("fixed_H0", "fixed_H1", "random_H0", "random_H1")]),
    tolerance = 1e-6
  )

  # Effect Sizes per Study parity
  esp <- res$table("effect_size_per_study_table")
  testthat::expect_equal(length(esp$rows), nrow(sub))
  testthat::expect_equal(
    vapply(esp$rows, function(r) r$observedES, numeric(1L)),
    as.numeric(es_ref$yi),
    tolerance = 1e-6
  )

  # Constrained random effects (all negative) parity against metaBMA::meta_ordered(cores = 1L)
  d_neg <- metaBMA::prior("t", c(0, 0.707, 1), -Inf, 0)
  ref_ord <- jaspNg::jasp_with_seed(42L, suppressWarnings(metaBMA::meta_ordered(
    y = as.numeric(es_ref$yi), SE = sqrt(as.numeric(es_ref$vi)),
    d = d_neg, tau = t_pr,
    iter = 600L, chains = 2L, cores = 1L, seed = 42L, refresh = 0L, silent_stan = TRUE
  )))

  res_ord <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousBayesianMetaAnalysis,
    data = .dummy_df,
    options = list(
      reviews = .action_obs_reviews,
      analyzeData = "pooled",
      model = "constrainedRandom",
      constrainedRandomDirection = "negative",
      truncationUpperBound = TRUE,
      truncationUpperBoundValue = 0,
      modelProbability = TRUE,
      effectSizePerStudy = TRUE,
      priorPosterior = TRUE,
      priorPosteriorFixedAndRandom = TRUE,
      forestPlot = TRUE,
      forestPlotEffect = "estimated",
      samples = 600L,
      chains = 2L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  .record_plots(res_ord)

  bto <- res_ord$table("bma_table")
  testthat::expect_equal(bto$rows[[2L]]$ES, as.numeric(ref_ord$meta$ordered$estimates["average_effect", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bto$rows[[2L]]$BF, as.numeric(ref_ord$BF["ordered", "null"]), tolerance = 1e-6)
  testthat::expect_equal(bto$rows[[3L]]$ES, as.numeric(ref_ord$meta$ordered$estimates["tau", "mean"]), tolerance = 1e-6)
})

# =============================================================================
# LAYER 1D: Dichotomous Bayesian Parity + Prior Warning + Transformed Table
# =============================================================================

testthat::test_that("Layer 1D: Dichotomous Bayesian matches metaBMA::meta_bma (cores = 1L) + prior warning + exp table", {
  d_db <- jaspCochraneNg:::.cochrane_load_database("dichotomous")
  sub <- d_db$studies[d_db$studies$titleReview == .tryptophan_reviews[[1L]]$value &
                        d_db$studies$titleMetaAnalysis == "Numbers of responders" &
                        d_db$studies$titleGroup == "", , drop = FALSE]
  es_ref <- suppressWarnings(metafor::escalc(
    measure = "PETO",
    ai = sub$group1Events, ci = sub$group2Events,
    n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
  ))
  ref_bma <- jaspNg::jasp_with_seed(7L, suppressWarnings(metaBMA::meta_bma(
    y = as.numeric(es_ref$yi), SE = sqrt(as.numeric(es_ref$vi)),
    prior = c(0.25, 0.25, 0.25, 0.25),
    d = metaBMA::prior("norm", c(0, 0.707), -Inf, Inf),
    tau = metaBMA::prior("t", c(0, 0.707, 1), 0),
    logml = "integrate", logml_iter = 5000L,
    iter = 600L, chains = 2L, cores = 1L, seed = 7L, refresh = 0L, silent_stan = TRUE
  )))

  res <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneDichotomousBayesianMetaAnalysis,
    data = .dummy_df,
    options = list(
      selectionType = "selectionKeywords",
      keywordsSelected = list("5-Hydroxytryptophan"),
      reviews = .tryptophan_reviews,
      analyzeData = "individually",
      analyzeAs = "logPor",
      model = "averaging",
      priorEffectSize = "normal",
      normalMean = 0,
      normalSd = 0.707,
      priorStandardError = "halfT",
      halfTScale = 0.707,
      halfTDf = 1L,
      priorPlot = TRUE,
      forestPlot = TRUE,
      forestPlotEffect = "observed",
      samples = 600L,
      chains = 2L,
      setSeed = TRUE,
      seed = 7L
    )
  )
  .record_plots(res)

  # Dichotomous Bayesian prior warning callout MUST be present
  pw <- res$node("prior_warning")
  testthat::expect_false(is.null(pw))
  testthat::expect_identical(pw$type, "callout")
  testthat::expect_identical(pw$level, "warning")

  # Posterior estimates table inside individually section (ma1_bma_table)
  bt <- res$table("ma1_bma_table")
  testthat::expect_equal(bt$rows[[1L]]$ES, as.numeric(ref_bma$estimates["fixed", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bt$rows[[4L]]$ES, as.numeric(ref_bma$estimates["averaged", "mean"]), tolerance = 1e-6)
  testthat::expect_equal(bt$rows[[4L]]$BF, as.numeric(ref_bma$inclusion$incl.BF), tolerance = 1e-6)

  # Transformed Posterior Estimates (exp of mu rows: Fixed, Random, Averaged)
  bte <- res$table("ma1_bma_table_exp")
  testthat::expect_equal(length(bte$rows), 3L)
  testthat::expect_equal(bte$rows[[1L]]$ES, exp(bt$rows[[1L]]$ES), tolerance = 1e-6)
  testthat::expect_equal(bte$rows[[2L]]$ES, exp(bt$rows[[2L]]$ES), tolerance = 1e-6)
  testthat::expect_equal(bte$rows[[3L]]$ES, exp(bt$rows[[4L]]$ES), tolerance = 1e-6)

  # Empty selection still returns valid document + prior plots when requested
  res_empty <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneDichotomousBayesianMetaAnalysis,
    data = .dummy_df,
    options = list(reviews = list(), priorPlot = TRUE)
  )
  .record_plots(res_empty)
  testthat::expect_equal(length(res_empty$table("selected_overview_table")$rows), 0L)
})

# =============================================================================
# LAYER 2: Step DAG & Local Disk CAS Warm Hits
# =============================================================================

testthat::test_that("Layer 2: Local disk CAS hits on display/plot/BF toggles and individually reordering", {
  cas_dir <- tempfile("cochrane_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 2A. Classical: toggling CI / fitMeasure / forestPlotOrder / plots hits CAS!
  r_c1 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(
      reviews = .ethanol_reviews,
      analyzeData = "pooled",
      method = "Restricted ML",
      coefficientCi = FALSE,
      fitMeasure = FALSE,
      forestPlot = FALSE,
      forestPlotOrder = "yearDescending"
    )
  )
  r_c2 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(
      reviews = .ethanol_reviews,
      analyzeData = "pooled",
      method = "Restricted ML",
      coefficientCi = TRUE,
      fitMeasure = TRUE,
      covarianceMatrix = TRUE,
      forestPlot = TRUE,
      funnelPlot = TRUE,
      forestPlotOrder = "effectSizeAscending"
    )
  )
  .record_plots(r_c2)
  testthat::expect_gte(r_c2$stats$hits, 1L)

  # 2B. Classical individually mode (loop outside step): reordering [A, B] -> [B, A] hits CAS on both
  #     AND verify multi-MA exportDataset emits cochrane_dataset_1 and cochrane_dataset_2!
  two_revs <- c(.abdom_lift_reviews, .action_obs_reviews)
  r_i1 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(reviews = two_revs, analyzeData = "individually", exportDataset = TRUE, exportDatasetTitle = "Split Export")
  )
  testthat::expect_equal(nrow(r_i1$output_dataset("cochrane_dataset_1")), 4L)
  testthat::expect_equal(nrow(r_i1$output_dataset("cochrane_dataset_2")), 4L)
  r_i2 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(reviews = rev(two_revs), analyzeData = "individually")
  )
  testthat::expect_gte(r_i2$stats$hits, 2L)

  # 2B-extra. Subgroup outcome selection (`outcome` with `checkOutcome = TRUE`)
  subgrp_rev <- list(list(
    value = "[Acupuncture for chronic asthma] NEEDLE ACUPUNCTURE VERSUS SHAM NEEDLE ACUPUNCTURE",
    metaAnalyses = list(list(
      checkMeta = TRUE,
      value = "FEV1 after treatment (% predicted)",
      outcome = list(list(checkOutcome = TRUE, value = "Adults"))
    ))
  ))
  r_sg <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = .dummy_df,
    options = list(reviews = subgrp_rev, analyzeData = "pooled")
  )
  testthat::expect_equal(length(r_sg$table("selected_overview_table")$rows), 1L)
  testthat::expect_gte(r_sg$table("selected_overview_table")$rows[[1L]]$nStudies, 1L)

  # 2C. Bayesian: toggling BF01 / LogBF10 / modelProbability / plots hits CAS without re-running Stan!
  r_b1 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousBayesianMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(
      reviews = .action_obs_reviews,
      analyzeData = "pooled",
      model = "averaging",
      bayesFactorType = "BF10",
      modelProbability = FALSE,
      effectSizePerStudy = FALSE,
      priorPosterior = FALSE,
      forestPlot = TRUE,
      forestPlotEffect = "observed",
      samples = 500L,
      chains = 2L,
      setSeed = TRUE,
      seed = 11L
    )
  )
  r_b2 <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousBayesianMetaAnalysis,
    data = .dummy_df,
    cache = cas,
    cas_threshold_ms = 0,
    options = list(
      reviews = .action_obs_reviews,
      analyzeData = "pooled",
      model = "averaging",
      bayesFactorType = "BF01",
      modelProbability = TRUE,
      effectSizePerStudy = TRUE,
      priorPosterior = TRUE,
      priorPosteriorCi = TRUE,
      forestPlot = TRUE,
      forestPlotEffect = "both",
      samples = 500L,
      chains = 2L,
      setSeed = TRUE,
      seed = 11L
    )
  )
  .record_plots(r_b2)
  testthat::expect_gte(r_b2$stats$hits, 1L)
  # Verify BF01 == 1 / BF10 on warm CAS hit
  testthat::expect_equal(
    r_b2$table("bma_table")$rows[[4L]]$BF,
    1.0 / r_b1$table("bma_table")$rows[[4L]]$BF,
    tolerance = 1e-6
  )
})

# =============================================================================
# LAYER 3: D11 `_end` Encoded Dataset + QML Envelopes + Strict Node VL6 Gate
# =============================================================================

testthat::test_that("Layer 3: D11 _end encoded dataset, QML envelopes, 0 leaked tokens, and strict VL6 compile", {
  # Encoded dataset with spaces, punctuation, #, Unicode, and 0/1 factor
  enc_df <- data.frame(
    `Score [ms] #1` = c(1.2, 2.4, 3.6, 4.8),
    `Échelle μ / A` = c(10.0, 20.0, 30.0, 40.0),
    `binFlag`       = factor(c("0", "1", "0", "1"), levels = c("0", "1")),
    check.names     = FALSE,
    stringsAsFactors = FALSE
  )

  # QML {types, value} envelopes on topicsSelected / keywordsSelected + encoded column reference in studyLabel/title
  r_cc <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousClassicalMetaAnalysis,
    data = enc_df,
    encoded = TRUE,
    options = list(
      selectionType = "selectionTopics",
      topicsSelected = list(types = list("unknown"), value = list("Pregnancy and Childbirth")),
      keywordsSelected = list(types = list(), value = list()),
      reviews = .ethanol_reviews,
      analyzeData = "pooled",
      addStudy = TRUE,
      additionalStudies = list(list(
        studyLabel = "Score [ms] #1", effectSize = "0.20", effectSizeSe = "0.15", lCI = "", uCI = ""
      )),
      forestPlot = TRUE,
      funnelPlot = TRUE,
      exportDataset = TRUE,
      exportDatasetTitle = "Échelle μ / A Export"
    )
  )
  jaspNg::expect_valid_document(r_cc$document)
  jaspNg::expect_no_leaked_tokens(r_cc$document, check_ids = TRUE)
  .record_plots(r_cc)

  r_dc <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneDichotomousClassicalMetaAnalysis,
    data = enc_df,
    encoded = TRUE,
    options = list(
      selectionType = "selectionTopics",
      topicsSelected = list(types = list("unknown"), value = list("Drugs and Alcohol")),
      reviews = .acamprosate_reviews,
      analyzeData = "pooled",
      analyzeAs = "logOr",
      forestPlot = TRUE,
      funnelPlot = TRUE,
      exportDataset = TRUE
    )
  )
  jaspNg::expect_valid_document(r_dc$document)
  jaspNg::expect_no_leaked_tokens(r_dc$document, check_ids = TRUE)
  .record_plots(r_dc)

  r_cb <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneContinuousBayesianMetaAnalysis,
    data = enc_df,
    encoded = TRUE,
    options = list(
      selectionType = "selectionTopics",
      topicsSelected = list(types = list("unknown"), value = list("Stroke")),
      reviews = .action_obs_reviews,
      analyzeData = "pooled",
      model = "fixed",
      bayesFactorType = "LogBF10",
      modelProbability = TRUE,
      forestPlot = TRUE,
      priorPlot = TRUE,
      priorPosterior = TRUE,
      samples = 500L,
      chains = 2L,
      setSeed = TRUE,
      seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_cb$document)
  jaspNg::expect_no_leaked_tokens(r_cb$document, check_ids = TRUE)
  .record_plots(r_cb)

  r_db <- jaspNg::jasp_test_run(
    jaspCochraneNg::CochraneDichotomousBayesianMetaAnalysis,
    data = enc_df,
    encoded = TRUE,
    options = list(
      selectionType = "selectionKeywords",
      keywordsSelected = list(types = list("unknown"), value = list("5-Hydroxytryptophan")),
      reviews = .tryptophan_reviews,
      analyzeData = "pooled",
      analyzeAs = "logOr",
      model = "random",
      forestPlot = TRUE,
      priorPosterior = TRUE,
      samples = 500L,
      chains = 2L,
      setSeed = TRUE,
      seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_db$document)
  jaspNg::expect_no_leaked_tokens(r_db$document, check_ids = TRUE)
  .record_plots(r_db)

  # Compile ALL accumulated Vega-Lite v6 plot specs through Node vega-lite@6.5.0 + vega.parse()
  plots_all <- .all_emitted_plots$items
  testthat::expect_gte(length(plots_all), 15L)

  vl_res <- .coch_compile_vl6_specs(plots_all)
  testthat::expect_gte(vl_res$checked, 15L)
  testthat::expect_equal(vl_res$errs, 0L, info = paste(vl_res$msgs, collapse = "\n"))
  testthat::expect_equal(vl_res$warns, 0L, info = paste(vl_res$msgs, collapse = "\n"))
})

testthat::test_that("Layer 4: P1 visual parity fixes — high-contrast Random H1, wrapped cumulative labels, integer ticks & off-curve BF bands", {
  # 1. Prior/Posterior with extra_curves replaces low-contrast yellow (#F0E442) with high-contrast palette
  xg <- seq(-2.5, 1.5, length.out = 100L)
  sp_pp <- jaspGraphsNg::vl_spec(jaspCochraneNg:::.cochrane_plot_bma_prior_posterior(
    x = xg, prior_density = stats::dnorm(xg, 0, 0.8), posterior_density = stats::dnorm(xg, -0.5, 0.25),
    parameter_label = "Effect size \u03bc",
    extra_curves = list(
      "Fixed H\u2081"  = data.frame(x = xg, density = stats::dnorm(xg, -0.5, 0.14)),
      "Random H\u2081" = data.frame(x = xg, density = stats::dnorm(xg, -0.55, 0.35))
    ),
    show_additional_info = TRUE, show_cri = TRUE, bf10 = 2.023, mean_est = -0.646, ci_lower = -1.695, ci_upper = 0.255
  ))
  col_rng <- toupper(as.character(unlist(sp_pp$vconcat[[2L]]$layer[[1L]]$encoding$color$scale$range)))
  testthat::expect_false("#F0E442" %in% col_rng)
  testthat::expect_equal(length(col_rng), 4L)

  # 2. Cumulative forest plot wraps multi-study row 2 cleanly with labelLimit = 0 and newline labelExpr
  sp_cf <- jaspGraphsNg::vl_spec(jaspCochraneNg:::.cochrane_plot_bma_cum_forest(
    step_labels = c("Prior", "+ Franceschini 2012 (Control vs. AO Therapy)\n& Fu 2017 (Control vs. AO Therapy)", "+ Kim 2016a"),
    mean_vals = c(0, -0.45, -0.68), ci_lo = c(-4.8, -1.3, -1.6), ci_hi = c(4.8, 0.1, 0.7)
  ))
  y_ax_cf <- sp_cf$hconcat[[1L]]$layer[[2L]]$encoding$y$axis
  testthat::expect_equal(as.integer(y_ax_cf$labelLimit), 0L)
  testthat::expect_true(grepl("split", y_ax_cf$labelExpr, fixed = TRUE))

  # 3. Sequential BF plot enforces integer x-ticks and moves Jeffreys text labels outside right border
  sp_seq <- jaspGraphsNg::vl_spec(jaspCochraneNg:::.cochrane_plot_bma_seq_bf(
    n_vec = 1:4, bf_v = c(1.0, 4.5, 113.5, 35.137), lbf_v = log(c(1.0, 4.5, 113.5, 35.137)),
    width = 480L, height = 320L
  ))
  main_layers <- sp_seq$vconcat[[2L]]$layer
  line_ly <- Filter(function(ly) identical(ly$encoding$x$field, "n"), main_layers)[[1L]]
  testthat::expect_equal(as.integer(unlist(line_ly$encoding$x$axis$values)), 1:4)
  testthat::expect_equal(as.integer(line_ly$encoding$x$axis$tickMinStep), 1L)
  txt_ly <- Filter(function(ly) identical(ly$mark$type, "text") && identical(ly$encoding$text$field, "evidence"), main_layers)[[1L]]
  testthat::expect_gt(as.numeric(txt_ly$encoding$x$value), 480)
  testthat::expect_identical(txt_ly$mark$align, "left")
  testthat::expect_false(isTRUE(txt_ly$mark$clip))

  # 4. Standardized residuals plot enforces integer study x-ticks
  sp_sr <- jaspGraphsNg::vl_spec(jaspCochraneNg:::.cochrane_plot_stand_resid(
    z_resid = c(-2.12, 0.14, 0.43, 1.85), study_labels = paste("Study", 1:4)
  ))
  sr_x <- sp_sr$layer[[2L]]$encoding$x
  testthat::expect_equal(as.integer(unlist(sr_x$axis$values)), 1:4)
  testthat::expect_equal(as.integer(sr_x$axis$tickMinStep), 1L)

  # Compile all 4 P1 fix specs strictly through Node VL6 with 0 errors and 0 warnings
  vl_p1 <- .coch_compile_vl6_specs(list(
    list(id = "p1_pp_es", spec = sp_pp),
    list(id = "p1_cum_forest", spec = sp_cf),
    list(id = "p1_seq_bf", spec = sp_seq),
    list(id = "p1_stand_resid", spec = sp_sr)
  ))
  testthat::expect_equal(vl_p1$errs, 0L, info = paste(vl_p1$msgs, collapse = "\n"))
  testthat::expect_equal(vl_p1$warns, 0L, info = paste(vl_p1$msgs, collapse = "\n"))
})
