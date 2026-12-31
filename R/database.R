# Read-only Cochrane RDS database access, search/filtering, target-group swapping,
# effect-size computation, user-added study ingestion, NEO live dataset export,
# and shared classical/Bayesian runner orchestration.

.cochrane_db_env <- new.env(parent = emptyenv())

.cochrane_db_path <- function(outcome_kind = c("continuous", "dichotomous")) {
  outcome_kind <- match.arg(outcome_kind)
  fname <- paste0(outcome_kind, ".RDS")
  p <- system.file("database", fname, package = "jaspCochraneNg")
  if (nzchar(p) && file.exists(p)) return(p)

  pkg_path <- tryCatch(getNamespaceInfo(asNamespace("jaspCochraneNg"), "path"), error = function(e) "")
  if (is.character(pkg_path) && length(pkg_path) == 1L && nzchar(pkg_path)) {
    for (cand in c(file.path(pkg_path, "inst", "database", fname),
                   file.path(pkg_path, "database", fname))) {
      if (file.exists(cand)) return(cand)
    }
  }
  jaspNg::jasp_validation_error(sprintf("Built-in Cochrane database '%s' could not be found.", fname))
}

.cochrane_load_database <- function(outcome_kind = c("continuous", "dichotomous")) {
  outcome_kind <- match.arg(outcome_kind)
  if (!exists(outcome_kind, envir = .cochrane_db_env, inherits = FALSE)) {
    assign(outcome_kind, readRDS(.cochrane_db_path(outcome_kind)), envir = .cochrane_db_env)
  }
  get(outcome_kind, envir = .cochrane_db_env, inherits = FALSE)
}

.cochrane_search_catalog <- function(db, selection_type, topics_selected,
                                     keywords_selected, keywords_search, text_search) {
  reviews <- db[["reviews"]]
  all_topics <- sort(unique(vapply(reviews, function(r) as.character(r[["topic"]] %||% "")[1L], character(1L))))
  all_topics <- all_topics[nzchar(all_topics)]

  matched_reviews <- list()
  no_text_match <- FALSE

  if (identical(selection_type, "selectionTopics") && length(topics_selected) > 0L) {
    sel <- as.character(topics_selected)
    keep <- vapply(reviews, function(r) as.character(r[["topic"]] %||% "")[1L] %in% sel, logical(1L))
    if (any(keep)) matched_reviews <- lapply(reviews[keep], `[[`, "metaAnalyses")
  } else if (identical(selection_type, "selectionKeywords") && length(keywords_selected) > 0L) {
    sel <- as.character(keywords_selected)
    keep <- vapply(reviews, function(r) any(as.character(r[["keywords"]]) %in% sel), logical(1L))
    if (any(keep)) matched_reviews <- lapply(reviews[keep], `[[`, "metaAnalyses")
  } else if (identical(selection_type, "selectionTextSearch") && nzchar(trimws(text_search))) {
    ts_str <- gsub("[\n; ]", ",", as.character(text_search)[1L])
    tokens <- tolower(unlist(strsplit(ts_str, split = ",", fixed = TRUE), use.names = FALSE))
    tokens <- tokens[nzchar(tokens)]
    if (length(tokens) > 0L) {
      neg_mask  <- startsWith(tokens, "-")
      pos_terms <- tokens[!neg_mask]
      neg_terms <- substring(tokens[neg_mask], 2L)
      neg_terms <- neg_terms[nzchar(neg_terms)]

      rev_titles <- vapply(reviews, function(r) as.character(r[["titleReview"]] %||% "")[1L], character(1L))
      ma_lists   <- lapply(reviews, function(r) names(r[["metaAnalyses"]]))
      lens       <- lengths(ma_lists)
      if (sum(lens) > 0L) {
        idx_rev <- rep(rev_titles, times = lens)
        idx_ma  <- unlist(ma_lists, use.names = FALSE)
        low_rev <- tolower(idx_rev)
        low_ma  <- tolower(idx_ma)

        match_any <- function(terms, empty_val) {
          if (length(terms) == 0L) return(rep(empty_val, length(idx_rev)))
          h <- rep(FALSE, length(idx_rev))
          for (tm in terms) h <- h | grepl(tm, low_rev, fixed = TRUE) | grepl(tm, low_ma, fixed = TRUE)
          h
        }

        sel_mask <- match_any(pos_terms, TRUE) & !match_any(neg_terms, FALSE)
        if (any(sel_mask)) {
          sel_rev <- idx_rev[sel_mask]
          sel_ma  <- idx_ma[sel_mask]
          u_rev <- unique(sel_rev)
          matched_reviews <- stats::setNames(
            lapply(u_rev, function(rv) reviews[[rv]][["metaAnalyses"]][sel_ma[sel_rev == rv]]),
            u_rev
          )
        } else {
          no_text_match <- TRUE
        }
      }
    }
  }

  list(
    n_topics          = length(all_topics),
    n_matched_reviews = length(matched_reviews),
    matched_titles    = names(matched_reviews),
    no_text_match     = no_text_match
  )
}

.cochrane_as_scalar_bool <- function(x) {
  v <- jaspNg::jasp_unwrap_scalar(x)
  if (is.null(v) || length(v) == 0L) return(FALSE)
  if (is.list(v)) v <- unlist(v, use.names = FALSE)
  if (length(v) == 0L) return(FALSE)
  isTRUE(as.logical(v[1L]))
}

.cochrane_as_scalar_chr <- function(x) {
  jaspNg::jasp_cell_str(jaspNg::jasp_unwrap_scalar(x), default = "")
}

.cochrane_extract_selected_outcomes <- function(reviews_opt, include_groups = TRUE) {
  if (is.null(reviews_opt) || length(reviews_opt) == 0L) return(NULL)
  rows <- list()

  for (rev in reviews_opt) {
    if (!is.list(rev)) next
    rev_title <- .cochrane_as_scalar_chr(rev[["value"]])
    mas <- rev[["metaAnalyses"]]
    if (!nzchar(rev_title) || !is.list(mas) || length(mas) == 0L) next

    for (ma in mas) {
      if (!is.list(ma)) next
      checked <- .cochrane_as_scalar_bool(if (!is.null(ma[["checkMeta"]])) ma[["checkMeta"]] else ma[["check"]])
      ma_title <- .cochrane_as_scalar_chr(ma[["value"]])
      if (!checked || !nzchar(ma_title)) next

      if (!isTRUE(include_groups)) {
        rows[[length(rows) + 1L]] <- data.frame(
          titleReview = rev_title, titleMetaAnalysis = ma_title, stringsAsFactors = FALSE
        )
      } else {
        outcomes <- ma[["outcome"]]
        if (!is.list(outcomes) || length(outcomes) == 0L) {
          rows[[length(rows) + 1L]] <- data.frame(
            titleReview = rev_title, titleMetaAnalysis = ma_title, titleGroup = "", stringsAsFactors = FALSE
          )
        } else {
          for (oc in outcomes) {
            if (is.list(oc) && .cochrane_as_scalar_bool(oc[["checkOutcome"]])) {
              rows[[length(rows) + 1L]] <- data.frame(
                titleReview = rev_title, titleMetaAnalysis = ma_title,
                titleGroup = .cochrane_as_scalar_chr(oc[["value"]]), stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}

.cochrane_swap_target_groups <- function(studies, db, outcome_kind, change_target_group, target_group_opt) {
  if (!isTRUE(change_target_group) || is.null(target_group_opt) || length(target_group_opt) == 0L) {
    return(studies)
  }

  swap_keys <- character(0)
  reviews <- db[["reviews"]]

  for (rev in target_group_opt) {
    if (!is.list(rev)) next
    rev_title <- .cochrane_as_scalar_chr(rev[["value"]])
    groups_list <- rev[["metaAnalysesGroups"]]
    if (!nzchar(rev_title) || !is.list(groups_list) || length(groups_list) == 0L) next

    for (mg in groups_list) {
      if (!is.list(mg)) next
      ma_title <- .cochrane_as_scalar_chr(mg[["value"]])
      selected_grp <- .cochrane_as_scalar_chr(mg[["checkMetaGroup"]])
      choices <- mg[["metaAnalysesGroupChoice"]]
      default_grp <- if (is.list(choices) && length(choices) > 0L) {
        .cochrane_as_scalar_chr(choices[[1L]])
      } else if (is.character(choices) && length(choices) > 0L) {
        choices[1L]
      } else {
        db_grps <- reviews[[rev_title]][["metaAnalysesGroups"]][[ma_title]]
        if (length(db_grps) > 0L) as.character(db_grps[1L]) else ""
      }

      if (nzchar(ma_title) && nzchar(selected_grp) && nzchar(default_grp) &&
          !identical(selected_grp, default_grp)) {
        swap_keys <- c(swap_keys, paste0(rev_title, "---", ma_title))
      }
    }
  }

  if (length(swap_keys) == 0L) return(studies)
  swap_idx <- which(paste0(studies$titleReview, "---", studies$titleMetaAnalysis) %in% unique(swap_keys))
  if (length(swap_idx) == 0L) return(studies)

  if (identical(outcome_kind, "continuous")) {
    from_cols <- c("group1Mean", "group2Mean", "group1Sd", "group2Sd",
                   "group1SampleSize", "group2SampleSize", "group1Label", "group2Label")
    to_cols   <- c("group2Mean", "group1Mean", "group2Sd", "group1Sd",
                   "group2SampleSize", "group1SampleSize", "group2Label", "group1Label")
  } else {
    from_cols <- c("group1Events", "group2Events",
                   "group1SampleSize", "group2SampleSize", "group1Label", "group2Label")
    to_cols   <- c("group2Events", "group1Events",
                   "group2SampleSize", "group1SampleSize", "group2Label", "group1Label")
  }
  studies[swap_idx, from_cols] <- studies[swap_idx, to_cols]
  studies
}

.cochrane_parse_additional_studies <- function(additional_studies, outcome_kind, analyze_as,
                                               next_order, data = NULL) {
  if (is.null(additional_studies) || length(additional_studies) == 0L) return(NULL)

  parse_num <- function(x) {
    s <- trimws(.cochrane_as_scalar_chr(x))
    if (!nzchar(s)) return(NA_real_)
    jaspNg::jasp_to_numeric(s)[1L]
  }

  rows <- list()
  for (item in additional_studies) {
    if (!is.list(item)) next
    lbl <- .cochrane_decode_user_text(.cochrane_as_scalar_chr(item[["studyLabel"]] %||% item[["titleStudy"]]), data = data)
    if (length(lbl) == 0L) lbl <- ""
    es <- parse_num(item[["effectSize"]])
    se <- parse_num(item[["effectSizeSe"]] %||% item[["effectSE"]])

    if (identical(outcome_kind, "continuous")) {
      lci <- parse_num(item[["lCI"]])
      uci <- parse_num(item[["uCI"]])
      if (is.na(es)) next
      if (is.na(se)) {
        if (is.na(lci) || is.na(uci)) next
        if (lci > es || uci < es) {
          jaspNg::jasp_validation_error("The effect size does not lie within the confidence interval in one of the specified studies.")
        }
        se <- (uci - lci) / (stats::qnorm(0.975) * 2.0)
      }
    } else {
      x1 <- parse_num(item[["x1"]]); x2 <- parse_num(item[["x2"]])
      n1 <- parse_num(item[["n1"]]); n2 <- parse_num(item[["n2"]])
      has_es_se <- is.finite(es) && is.finite(se)
      has_freq  <- is.finite(x1) && is.finite(x2) && is.finite(n1) && is.finite(n2)
      if (!has_es_se && !has_freq) next
      if (!has_es_se && has_freq) {
        if (any(c(x1, x2, n1, n2) < 0)) {
          jaspNg::jasp_validation_error("All specified frequencies need to be non-negative.")
        }
        if (n1 < x1 || n2 < x2) {
          jaspNg::jasp_validation_error("The number of events must be lower than or equal to the number of observations.")
        }
        tm <- jaspNg::jasp_with_sandbox_guards(
          metafor::escalc(measure = .cochrane_escalc_measure(analyze_as), ai = x1, ci = x2, n1i = n1, n2i = n2),
          single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
        )
        es <- as.numeric(tm[1L, 1L])
        se <- sqrt(as.numeric(tm[1L, 2L]))
      }
    }

    if (!is.finite(se) || se < 0) {
      jaspNg::jasp_validation_error("One of the specified studies has a negative standard error.")
    }

    rows[[length(rows) + 1L]] <- data.frame(
      match = "_add", metaAnalysisId = "_add", studyYear = NA_character_,
      titleReview = "_add", titleMetaAnalysis = "_add", titleGroup = "_add",
      effectSize = as.numeric(es), effectSizeSe = as.numeric(se), sampleSize = NA_real_,
      studyLabel = lbl, order = as.integer(next_order + length(rows)), isAdded = TRUE,
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}

.cochrane_select_dataset <- function(db, outcome_kind, reviews_opt, analyze_as,
                                     change_target_group, target_group_opt,
                                     add_study = FALSE, additional_studies = list(),
                                     data = NULL) {
  selected_outcomes <- .cochrane_extract_selected_outcomes(reviews_opt, include_groups = TRUE)
  if (is.null(selected_outcomes) || nrow(selected_outcomes) == 0L) return(NULL)

  studies <- db[["studies"]]
  sel_matches <- paste0(
    selected_outcomes$titleReview, "---",
    selected_outcomes$titleMetaAnalysis, "---",
    selected_outcomes$titleGroup
  )
  selected_outcomes$match <- sel_matches
  selected_outcomes$order <- seq_len(nrow(selected_outcomes))

  # Filter first on titleReview (fast vector subset before paste0 across 482k rows)
  rev_keep <- studies$titleReview %in% unique(selected_outcomes$titleReview)
  if (!any(rev_keep)) return(NULL)
  sub <- studies[rev_keep, , drop = FALSE]
  sub$match <- paste0(sub$titleReview, "---", sub$titleMetaAnalysis, "---", sub$titleGroup)
  sub <- sub[sub$match %in% sel_matches, , drop = FALSE]
  if (nrow(sub) == 0L) return(NULL)

  sub <- .cochrane_swap_target_groups(
    sub, db, outcome_kind,
    change_target_group = change_target_group,
    target_group_opt    = target_group_opt
  )

  es_df <- as.data.frame(jaspNg::jasp_with_sandbox_guards(
    if (identical(outcome_kind, "continuous")) {
      metafor::escalc(
        measure = "SMD",
        m1i = sub$group1Mean, m2i = sub$group2Mean,
        sd1i = sub$group1Sd, sd2i = sub$group2Sd,
        n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
      )
    } else {
      metafor::escalc(
        measure = .cochrane_escalc_measure(analyze_as),
        ai = sub$group1Events, ci = sub$group2Events,
        n1i = sub$group1SampleSize, n2i = sub$group2SampleSize
      )
    },
    single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
  ))

  ord_idx <- match(sub$match, selected_outcomes$match)
  out <- data.frame(
    match             = sub$match,
    metaAnalysisId    = as.character(sub$metaAnalysisId),
    studyYear         = as.character(sub$studyYear),
    titleReview       = as.character(sub$titleReview),
    titleMetaAnalysis = as.character(sub$titleMetaAnalysis),
    titleGroup        = as.character(sub$titleGroup),
    effectSize        = as.numeric(es_df$yi),
    effectSizeSe      = sqrt(as.numeric(es_df$vi)),
    sampleSize        = as.numeric(sub$group1SampleSize) + as.numeric(sub$group2SampleSize),
    studyLabel        = sprintf("%s (%s vs. %s)", sub$titleStudy, sub$group1Label, sub$group2Label),
    order             = as.integer(selected_outcomes$order[ord_idx]),
    isAdded           = rep(FALSE, nrow(sub)),
    stringsAsFactors  = FALSE
  )

  if (isTRUE(add_study) && length(additional_studies) > 0L) {
    added_df <- .cochrane_parse_additional_studies(
      additional_studies, outcome_kind = outcome_kind, analyze_as = analyze_as,
      next_order = max(out$order), data = data
    )
    if (!is.null(added_df) && nrow(added_df) > 0L) out <- rbind(out, added_df)
  }

  rownames(out) <- NULL
  out
}

.cochrane_study_order <- function(df, forest_plot_order) {
  if (is.null(df) || nrow(df) == 0L) return(integer(0))
  switch(as.character(forest_plot_order)[1L],
    "yearAscending"        = order(df$studyYear),
    "yearDescending"       = order(df$studyYear, decreasing = TRUE),
    "effectSizeAscending"  = order(df$effectSize),
    "effectSizeDescending" = order(df$effectSize, decreasing = TRUE),
    seq_len(nrow(df))
  )
}

.cochrane_unique_ma_titles <- function(dataset) {
  base_df <- dataset[!dataset$isAdded, , drop = FALSE]
  if (nrow(base_df) == 0L) return(character(0))
  uniq_df <- base_df[!duplicated(base_df$titleMetaAnalysis), , drop = FALSE]
  uniq_df$titleMetaAnalysis[order(uniq_df$order)]
}

.cochrane_overview_rows <- function(db, dataset) {
  if (is.null(dataset) || nrow(dataset) == 0L) return(list())
  base_df <- dataset[!dataset$isAdded, , drop = FALSE]
  if (nrow(base_df) == 0L) return(list())

  base_df$ma_key <- paste0(base_df$titleReview, "---", base_df$titleMetaAnalysis)
  uniq_df <- base_df[!duplicated(base_df$ma_key), , drop = FALSE]
  uniq_df <- uniq_df[order(uniq_df$order), , drop = FALSE]
  reviews <- db[["reviews"]]

  lapply(seq_len(nrow(uniq_df)), function(i) {
    mk <- uniq_df$ma_key[i]
    yr <- reviews[[uniq_df$titleReview[i]]][["year"]]
    list(
      titleMetaAnalysis = uniq_df$titleMetaAnalysis[i],
      year              = jaspNg::jasp_cell_int(yr),
      nStudies          = as.integer(sum(base_df$ma_key == mk))
    )
  })
}

.cochrane_emit_overview_table <- function(report, db, dataset, catalog_info = NULL) {
  rows <- .cochrane_overview_rows(db, dataset)
  fns <- if (!is.null(catalog_info) && isTRUE(catalog_info$no_text_match)) {
    c("There is no matching meta-analysis title for the specified text search.")
  } else {
    NULL
  }
  report$table(
    id        = "selected_overview_table",
    title     = "Meta-Analyses",
    columns   = list(
      jaspNg::jasp_col("titleMetaAnalysis", "Meta-Analysis",     "string"),
      jaspNg::jasp_col("year",              "Year",              "int"),
      jaspNg::jasp_col("nStudies",          "Number of studies", "int")
    ),
    rows      = rows,
    footnotes = fns
  )
}

.cochrane_export_datasets <- function(report, dataset, opts, data = NULL) {
  if (!isTRUE(opts$export_dataset) || is.null(dataset) || nrow(dataset) == 0L) {
    return(invisible(NULL))
  }

  export_cols <- c(
    "studyLabel", "effectSize", "effectSizeSe", "sampleSize",
    "studyYear", "titleReview", "titleMetaAnalysis", "titleGroup"
  )
  col_types <- list(
    studyLabel        = "nominal",
    effectSize        = "scale",
    effectSizeSe      = "scale",
    sampleSize        = "scale",
    studyYear         = "nominal",
    titleReview       = "nominal",
    titleMetaAnalysis = "nominal",
    titleGroup        = "nominal"
  )

  raw_title <- trimws(.cochrane_decode_user_text(opts$export_dataset_title, data = data)[1L] %||% "")
  base_title <- if (nzchar(raw_title)) raw_title else "Cochrane Meta-Analysis Data"

  if (identical(opts$analyze_data, "individually")) {
    base_df <- dataset[!dataset$isAdded, , drop = FALSE]
    uniq_df <- base_df[!duplicated(base_df$titleMetaAnalysis), , drop = FALSE]
    uniq_df <- uniq_df[order(uniq_df$order), , drop = FALSE]
    titles <- uniq_df$titleMetaAnalysis

    if (length(titles) <= 1L) {
      exp_df <- dataset[, export_cols, drop = FALSE]
      report$output_dataset(
        key          = "cochrane_dataset",
        title        = base_title,
        data         = exp_df,
        description  = sprintf("Exported Cochrane dataset (%d studies).", nrow(exp_df)),
        column_types = col_types
      )
    } else {
      for (i in seq_along(titles)) {
        tt <- titles[i]
        sub <- dataset[dataset$isAdded | dataset$titleMetaAnalysis == tt, export_cols, drop = FALSE]
        rownames(sub) <- NULL
        report$output_dataset(
          key          = paste0("cochrane_dataset_", i),
          title        = sprintf("%s — %s", base_title, tt),
          data         = sub,
          description  = sprintf("Exported Cochrane meta-analysis '%s' (%d studies).", tt, nrow(sub)),
          column_types = col_types
        )
      }
    }
  } else {
    exp_df <- dataset[, export_cols, drop = FALSE]
    rownames(exp_df) <- NULL
    report$output_dataset(
      key          = "cochrane_dataset",
      title        = base_title,
      data         = exp_df,
      description  = sprintf("Exported pooled Cochrane dataset (%d studies).", nrow(exp_df)),
      column_types = col_types
    )
  }
  invisible(NULL)
}

.cochrane_check_min_studies <- function(target_report, sub_df, pfx) {
  if (nrow(sub_df) >= 2L) return(TRUE)
  target_report$callout(
    id      = pfx("insufficient_studies"),
    title   = "Meta-Analyses",
    content = "At least two effect size estimates are required to compute a meta-analysis.",
    level   = "warning"
  )
  FALSE
}

# Shared Classical/Bayesian runner: preserves loop-outside-step CAS boundaries & output_dataset().
.cochrane_run_analysis <- function(data, opts, outcome_kind = c("continuous", "dichotomous"),
                                   unit_fn, progress_label, before_load = NULL, on_empty = NULL) {
  outcome_kind <- match.arg(outcome_kind)
  report <- jaspNg::jasp_report()

  if (is.function(before_load)) before_load(report, opts, outcome_kind)

  db <- .cochrane_load_database(outcome_kind)
  catalog_info <- .cochrane_search_catalog(
    db = db, selection_type = opts$selection_type,
    topics_selected = opts$topics_selected, keywords_selected = opts$keywords_selected,
    keywords_search = opts$keywords_search, text_search = opts$text_search
  )

  dataset <- .cochrane_select_dataset(
    db = db, outcome_kind = outcome_kind, reviews_opt = opts$reviews,
    analyze_as = opts$analyze_as, change_target_group = opts$change_target_group,
    target_group_opt = opts$target_group, add_study = opts$add_study,
    additional_studies = opts$additional_studies, data = data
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
    if (is.function(on_empty)) on_empty(report, opts)
    return(report)
  }

  if (identical(opts$analyze_data, "individually")) {
    titles <- .cochrane_unique_ma_titles(dataset)
    n_tot <- length(titles)
    # Loop OUTSIDE jasp_step() calls so adding/reordering/removing one meta-analysis
    # never invalidates cached results for untouched meta-analyses.
    pb <- jaspNg::jasp_progress(progress_label, total = n_tot)
    for (idx in seq_len(n_tot)) {
      jaspNg::jasp_check_cancelled()
      ma_title <- titles[idx]
      sub_df <- dataset[dataset$isAdded | dataset$titleMetaAnalysis == ma_title, , drop = FALSE]
      rownames(sub_df) <- NULL
      sec_id <- paste0("ma_", idx, "_", jaspNg::jasp_slug_id(ma_title))
      .cochrane_add_section(report, sec_id, ma_title, function(sec) {
        unit_fn(sec, sub_df, opts, outcome_kind, id_prefix = paste0("ma", idx))
      })
      pb$advance(1, message = sprintf("Analyzed %s (%d/%d)", ma_title, idx, n_tot))
    }
    pb$finish()
  } else {
    unit_fn(report, dataset, opts, outcome_kind, id_prefix = "")
  }

  report
}
