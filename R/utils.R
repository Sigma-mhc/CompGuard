# Internal helpers and shared strategy router for CompGuard (v1.0.0)

#' @keywords internal
.is_missing_or_unknown_label <- function(x) {
  if (length(x) == 0L) return(logical(0))
  raw <- as.character(x)
  norm <- trimws(tolower(raw))
  is.na(raw) | norm %in% c(
    "", "na", "n/a", "nan", "null", "none", "unknown", "unk",
    "unclassified", "unassigned", "missing", "nd", "not_available",
    "not available", "other"
  )
}

#' @keywords internal
.is_missing_reference_type <- function(x) {
  # Other may be a real residual compartment. It remains unknown for donor IDs
  # and modality fields, which continue to use .is_missing_or_unknown_label().
  raw <- as.character(x)
  .is_missing_or_unknown_label(raw) & (is.na(raw) | trimws(tolower(raw)) != "other")
}

#' @keywords internal
.audit_reference_manifest <- function(manifest, ref_meta, sample_ids,
                                      target_lineage, lineage_map = NULL) {
  result <- function(status, overlap = character(0)) list(
    status = status, n_overlap_donors = length(unique(overlap)),
    overlap_donors = unique(overlap))
  if (is.null(manifest)) return(result("NOT_ASSESSED"))
  req <- c("sample_id", "test_donor_id", "reference_fold")
  if (!is.data.frame(manifest) || !all(req %in% names(manifest)))
    return(result("INCOMPLETE_MANIFEST"))
  if (is.null(sample_ids) || anyDuplicated(manifest$sample_id) ||
      any(.is_missing_or_unknown_label(manifest$sample_id)) ||
      any(!sample_ids %in% manifest$sample_id)) return(result("SAMPLE_ID_MISMATCH"))
  m <- manifest[match(sample_ids, manifest$sample_id), req, drop = FALSE]
  if (any(.is_missing_or_unknown_label(m$test_donor_id)) ||
      any(.is_missing_or_unknown_label(m$reference_fold))) return(result("INCOMPLETE_MANIFEST"))
  if (!is.data.frame(ref_meta) || !nrow(ref_meta)) return(result("MISSING_REFERENCE"))
  dc <- intersect(c("donor_id", "patient_id", "patient", "donor", "subject", "sample_id"), names(ref_meta))
  tc <- intersect(c("cell_type", "type", "lineage"), names(ref_meta))
  mc <- intersect(c("suspension_type", "modality", "assay", "platform"), names(ref_meta))
  if (!length(dc) || !length(tc) || !length(mc)) return(result("INCOMPLETE_REFERENCE_METADATA"))
  donors <- as.character(ref_meta[[dc[1]]])
  types <- as.character(ref_meta[[tc[1]]])
  if (any(.is_missing_or_unknown_label(donors)) || any(.is_missing_reference_type(types)))
    return(result("INCOMPLETE_REFERENCE_METADATA"))
  modality <- .classify_ref_modality(ref_meta[[mc[1]]])
  if (any(!modality %in% c("cell", "nucleus")) || length(unique(modality)) != 1L)
    return(result("MODALITY_NOT_VERIFIED_HOMOGENEOUS"))
  cell_id <- intersect(c("cell_id", "barcode"), names(ref_meta))
  if (length(cell_id) && (anyDuplicated(ref_meta[[cell_id[1]]]) ||
      any(.is_missing_or_unknown_label(ref_meta[[cell_id[1]]]))))
    return(result("REFERENCE_CELL_ID_MISMATCH"))
  folds <- if ("reference_fold" %in% names(ref_meta)) as.character(ref_meta$reference_fold) else {
    if (length(unique(m$reference_fold)) != 1L) return(result("MISSING_REFERENCE_FOLDS"))
    rep(as.character(m$reference_fold[1]), nrow(ref_meta))
  }
  if (any(.is_missing_or_unknown_label(folds))) return(result("MISSING_REFERENCE_FOLDS"))
  mapped <- .map_celltypes_to_lineages(types, lineage_map)
  target <- (!is.na(types) & tolower(trimws(types)) == tolower(trimws(target_lineage))) |
    (!is.na(mapped) & tolower(mapped) == tolower(trimws(target_lineage)))
  overlap <- character(0)
  for (f in unique(as.character(m$reference_fold))) {
    use <- folds == f
    if (!any(use) || !any(target[use])) return(result("MISSING_TARGET_REFERENCE_FOLD"))
    overlap <- union(overlap, intersect(donors[use], as.character(m$test_donor_id[m$reference_fold == f])))
  }
  if (length(overlap)) return(result("TEST_REFERENCE_DONOR_OVERLAP", overlap))
  result("CHECKED_NO_OVERLAP")
}

#' @keywords internal
.classify_ref_modality <- function(x) {
  if (length(x) == 0L) return(character(0))
  raw <- as.character(x)
  norm <- trimws(tolower(raw))
  miss <- .is_missing_or_unknown_label(raw)
  out <- rep("unrecognized", length(raw))
  out[miss] <- "missing_or_unknown"
  ok <- !miss
  if (any(ok)) {
    v <- norm[ok]
    is_nuc <- grepl("nucle|snrna|sn_rna|sn-rna", v)
    is_cell <- grepl("cell|scrna|sc_rna|sc-rna", v) & !is_nuc
    sub_cls <- rep("unrecognized", length(v))
    sub_cls[is_nuc] <- "nucleus"
    sub_cls[is_cell] <- "cell"
    out[ok] <- sub_cls
  }
  out
}

#' Select Primary Strategy from a CompGuard Audit and Executed Models
#'
#' Single canonical routing rule shared by \code{\link{run_guarded_gsea}},
#' \code{\link{run_multi_compartment_gsea}}, and external benchmark pipelines
#' so software behavior and reported evaluations never diverge.
#'
#' Recognizes both generalized purified-expression model names
#' (\code{"Deconv_Z_<target>"} / \code{"Deconv_Z_Direct"}) and the legacy alias
#' \code{"BP_Z_epi_Direct"}, while enforcing target-abundance dilution gating
#' (\code{target_abundance_status == "GUARD"}) so heavily shrunk minority
#' compartments are never silently promoted to primary comparator.
#'
#' @param audit A \code{"compguard_audit"} object returned by
#'   \code{\link{audit_composition}}.
#' @param available_models Character vector of model names available for
#'   selection (e.g., \code{c("Whole_Raw", "Adj_Linear_PRNA", "BP_Z_epi_Direct")}
#'   or \code{c("Whole_Raw", "Adj_Linear_PRNA", "Deconv_Z_T_NK")}).
#' @param allow_exploratory_under_guard Logical; allow exploratory promotion
#'   when covariate or target-abundance checks triggered \code{"GUARD"}
#'   (default \code{FALSE}).
#' @param allow_unverified_reference Logical; allow promoting purified
#'   expression when \code{reference_status} is \code{"NOT_ASSESSED"} or
#'   \code{"PARTIAL_NOT_ASSESSED"} (default \code{FALSE}).
#' The primary strategy is a rule-based reporting default, not a validated
#' performance-optimal method. The legacy status \code{VERIFIED_REFERENCE}
#' means that the supplied reference metadata passed the implemented checks;
#' it does not certify downstream pathway recovery.
#'
#' @return A list with \code{primary_model}, \code{primary_status},
#'   \code{cov_guarded}, \code{target_abundance_guarded}, and
#'   \code{selection_reason}.
#' @export
select_primary_strategy <- function(audit,
                                    available_models,
                                    allow_exploratory_under_guard = FALSE,
                                    allow_unverified_reference = FALSE) {
  if (!inherits(audit, "compguard_audit")) {
    stop("`audit` must be a `compguard_audit` object.", call. = FALSE)
  }
  avail <- as.character(available_models)
  ref_status <- audit$reference_status
  cov_flag_names <- c("base_estimability", "contrast_estimability", "collinearity",
                      "degrees_of_freedom", "state_columns",
                      "intra_epithelial_split", "target_compartment_split")
  cov_flags <- audit$flags[audit$flags$check %in% cov_flag_names, , drop = FALSE]
  cov_guarded <- any(cov_flags$severity == "GUARD")

  abund_status <- if (!is.null(audit$target_abundance_status)) {
    audit$target_abundance_status
  } else {
    "NOT_ASSESSED"
  }
  abund_guarded <- identical(abund_status, "GUARD")

  primary_model <- "Whole_Raw"
  primary_status <- "SINGLE_MODEL_RAW"
  reason <- "no_eligible_comparator"

  z_candidates <- avail[avail == "BP_Z_epi_Direct" | grepl("^Deconv_Z_", avail)]
  has_bpz <- length(z_candidates) > 0L && !isTRUE(audit$hard_block_reference) &&
    !identical(audit$reference_execution_status, "UNVERIFIED_REFERENCE_COMPARISON")
  z_name <- if (has_bpz) z_candidates[1L] else NA_character_
  has_prna <- "Adj_Linear_PRNA" %in% avail
  has_pcell <- "Adj_Linear_Pcell" %in% avail

  if (has_bpz && ref_status == "PASS" && !abund_guarded) {
    primary_model <- z_name
    primary_status <- "VERIFIED_REFERENCE"
    reason <- "verified_single_cell_reference"
  } else if (has_bpz &&
             ref_status %in% c("NOT_ASSESSED", "PARTIAL_NOT_ASSESSED") &&
             !abund_guarded &&
             isTRUE(allow_unverified_reference)) {
    primary_model <- z_name
    primary_status <- "UNVERIFIED_REFERENCE"
    reason <- "explicit_allow_unverified_reference"
  } else if (has_bpz && abund_guarded && !isTRUE(allow_exploratory_under_guard)) {
    # Severe minority target dilution blocks auto-promoting shrunk Z; fall back cleanly
    if (!cov_guarded && !isTRUE(audit$hard_block_covariate) && (has_prna || has_pcell)) {
      primary_model <- if (has_prna) "Adj_Linear_PRNA" else "Adj_Linear_Pcell"
      primary_status <- "CAUTION_BULK_AVG_PROXY"
      reason <- "low_abundance_target_blocked_z_using_bulk_avg_covariate"
    } else {
      primary_model <- "Whole_Raw"
      primary_status <- "FALLBACK_RAW_LOW_ABUNDANCE_TARGET"
      reason <- "low_abundance_target_blocked_z"
    }
  } else if (!cov_guarded && !isTRUE(audit$hard_block_covariate)) {
    if (has_prna) {
      primary_model <- "Adj_Linear_PRNA"
      primary_status <- if (audit$status == "CAUTION") "CAUTION" else "PASS"
      reason <- "covariate_linear_prna_eligible"
    } else if (has_pcell) {
      primary_model <- "Adj_Linear_Pcell"
      primary_status <- if (audit$status == "CAUTION") "CAUTION" else "PASS"
      reason <- "covariate_linear_pcell_eligible"
    } else if (has_bpz && ref_status %in% c("NOT_ASSESSED", "PARTIAL_NOT_ASSESSED")) {
      primary_model <- "Whole_Raw"
      primary_status <- "FALLBACK_RAW_UNVERIFIED_REF"
      reason <- "unverified_reference_blocked_no_covariate"
    }
  } else if (isTRUE(allow_exploratory_under_guard)) {
    if (has_bpz) {
      primary_model <- z_name
      primary_status <- "EXPLORATORY_UNDER_GUARD"
      reason <- "exploratory_deconv_z_under_guard"
    } else if (has_prna) {
      primary_model <- "Adj_Linear_PRNA"
      primary_status <- "EXPLORATORY_UNDER_GUARD"
      reason <- "exploratory_prna_under_guard"
    } else if (has_pcell) {
      primary_model <- "Adj_Linear_Pcell"
      primary_status <- "EXPLORATORY_UNDER_GUARD"
      reason <- "exploratory_pcell_under_guard"
    }
  } else {
    primary_model <- "Whole_Raw"
    if (has_bpz && ref_status %in% c("NOT_ASSESSED", "PARTIAL_NOT_ASSESSED")) {
      primary_status <- "FALLBACK_RAW_UNVERIFIED_REF"
      reason <- "cov_guarded_and_reference_unverified"
    } else {
      primary_status <- "FALLBACK_RAW_UNDER_GUARD"
      reason <- "cov_guarded_fallback_raw"
    }
  }

  list(
    primary_model = primary_model,
    primary_status = primary_status,
    cov_guarded = cov_guarded,
    target_abundance_guarded = abund_guarded,
    selection_reason = reason
  )
}

#' @keywords internal
.normalize_celltype_label <- function(x) {
  s <- as.character(x)
  s <- sub("^(pcell_|prna_|prop_)", "", s, ignore.case = TRUE)
  s <- gsub("[._-]+", " ", s, perl = TRUE)
  s <- gsub("\\s+", " ", trimws(tolower(s)), perl = TRUE)
  s
}

#' @keywords internal
.detect_state_columns <- function(col_names) {
  state_patterns <- c(
    "cycling", "proliferat", "mitotic", "ki67", "mki67",
    "g2m", "s phase", "cell cycle", "dividing", "unresolved state"
  )
  norm_names <- .normalize_celltype_label(col_names)
  is_state <- vapply(
    norm_names,
    function(nm) any(vapply(state_patterns, function(pt) grepl(pt, nm, fixed = TRUE), logical(1))),
    logical(1)
  )
  col_names[is_state]
}

#' @keywords internal
.clean_prop_matrix <- function(P, sample_ids = NULL, allow_negative = FALSE) {
  if (is.data.frame(P)) {
    P <- as.matrix(P)
  }
  if (!is.matrix(P) || !is.numeric(P)) {
    stop("`P` must be a numeric matrix or data.frame of cell-type proportions.", call. = FALSE)
  }
  .check_ids(rownames(P), "P")
  if (nrow(P) == 0L || ncol(P) == 0L) {
    stop("`P` must have at least one row and one column.", call. = FALSE)
  }
  if (is.null(colnames(P))) {
    colnames(P) <- paste0("Type_", seq_len(ncol(P)))
  }
  if (any(!is.finite(P))) {
    stop("`P` contains NA, NaN, or Inf values.", call. = FALSE)
  }
  if (!isTRUE(allow_negative) && any(P < -1e-8)) {
    stop("`P` contains negative proportions (min = ",
         signif(min(P), 4), ").", call. = FALSE)
  }
  if (!isTRUE(allow_negative)) {
    P <- pmax(P, 0)
  }

  if (!is.null(sample_ids)) {
    if (is.null(rownames(P))) {
      if (nrow(P) != length(sample_ids)) {
        stop("`P` has no rownames and nrow(P) != length(sample_ids).", call. = FALSE)
      }
      warning("`P` has no rownames; aligning rows to `counts` columns by position.",
              call. = FALSE)
      rownames(P) <- sample_ids
    } else {
      missing_ids <- setdiff(sample_ids, rownames(P))
      if (length(missing_ids) > 0L) {
        stop("`P` is missing samples: ", paste(utils::head(missing_ids, 5L), collapse = ", "),
             call. = FALSE)
      }
      P <- P[sample_ids, , drop = FALSE]
    }
  }
  P
}

#' @keywords internal
.validate_binary_group <- function(group, sample_ids = NULL) {
  .check_ids(names(group), "group")
  .check_ids(sample_ids, "input")
  if (is.null(group)) {
    stop("`group` must be supplied.", call. = FALSE)
  }
  if (!is.null(sample_ids) && !is.null(names(group))) {
    miss_g <- setdiff(sample_ids, names(group))
    if (length(miss_g) > 0L) {
      stop("Named `group` is missing samples: ", paste(utils::head(miss_g, 5L), collapse = ", "),
           call. = FALSE)
    }
    group <- group[sample_ids]
  }
  g <- droplevels(as.factor(group))
  if (any(is.na(g))) {
    stop("`group` contains NA values.", call. = FALSE)
  }
  if (nlevels(g) != 2L) {
    stop("`group` must have exactly 2 levels; found ", nlevels(g), ".", call. = FALSE)
  }
  g
}

#' @keywords internal
.align_patient_vector <- function(patient, n_samples, sample_ids = NULL) {
  if (is.null(patient)) return(NULL)
  .check_ids(names(patient), "patient/block")
  if (!is.null(sample_ids) && !is.null(names(patient))) {
    miss_p <- setdiff(sample_ids, names(patient))
    if (length(miss_p) > 0L) {
      stop("Named `patient` is missing samples: ", paste(utils::head(miss_p, 5L), collapse = ", "),
           call. = FALSE)
    }
    patient <- patient[sample_ids]
  }
  if (length(patient) != n_samples) {
    stop("length(patient) must equal number of samples (", n_samples, ").", call. = FALSE)
  }
  if (any(is.na(patient))) {
    stop("`patient` contains NA values.", call. = FALSE)
  }
  droplevels(as.factor(patient))
}

#' @keywords internal
.clr_transform <- function(P, eps = 1e-4) {
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) {
    stop("`eps` must be a single positive finite number.", call. = FALSE)
  }
  Q <- log(pmax(P, 0) + eps)
  Q - rowMeans(Q)
}

#' @keywords internal
.ilr_transform <- function(P, eps = 1e-4) {
  Q <- .clr_transform(P, eps = eps)
  nt <- ncol(Q)
  if (nt < 2L) {
    stop("ILR requires at least 2 composition columns.", call. = FALSE)
  }
  V <- stats::contr.helmert(nt)
  V <- apply(V, 2L, function(v) v / sqrt(sum(v^2)))
  out <- Q %*% V
  colnames(out) <- paste0("ILR_", seq_len(ncol(out)))
  out
}

#' @keywords internal
.residualize_on <- function(Y, X, tol = 1e-7) {
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  if (ncol(X) == 0L) return(Y)
  qr_x <- qr(X, tol = tol)
  if (qr_x$rank == 0L) return(Y)
  qr.resid(qr_x, Y)
}

#' @keywords internal
.independent_cols_given_nuis <- function(Q, nuis_base, tol = 1e-7) {
  Q <- as.matrix(Q)
  if (ncol(Q) == 0L) {
    return(list(Q_keep = Q, dropped = character(0), input_rank = 0L))
  }
  Q_perp <- .residualize_on(Q, nuis_base, tol = tol)
  col_norms <- sqrt(colSums(Q_perp^2))
  nz <- col_norms > tol
  if (!any(nz)) {
    return(list(Q_keep = Q[, FALSE, drop = FALSE], dropped = colnames(Q), input_rank = 0L))
  }
  Q_nz <- Q[, nz, drop = FALSE]
  Q_perp_nz <- sweep(Q_perp[, nz, drop = FALSE], 2L, col_norms[nz], "/")
  qr_q <- qr(Q_perp_nz, tol = tol)
  rk <- qr_q$rank
  if (rk == 0L) {
    return(list(Q_keep = Q[, FALSE, drop = FALSE], dropped = colnames(Q), input_rank = 0L))
  }
  keep_idx <- sort(qr_q$pivot[seq_len(rk)])
  Q_keep <- Q_nz[, keep_idx, drop = FALSE]
  dropped <- setdiff(colnames(Q), colnames(Q_keep))
  list(Q_keep = Q_keep, dropped = dropped, input_rank = rk)
}

#' @keywords internal
.build_design <- function(group, P = NULL, patient = NULL,
                          transform = c("linear", "clr", "ilr"),
                          clr_eps = 1e-4,
                          tol = 1e-7) {
  transform <- match.arg(transform)
  n_samples <- length(group)
  df <- data.frame(group = group)
  if (!is.null(patient)) {
    df$patient <- droplevels(as.factor(patient))
    base_design <- stats::model.matrix(~ patient + group, data = df)
  } else {
    base_design <- stats::model.matrix(~ group, data = df)
  }
  coef_idx <- grep("^group", colnames(base_design))[1L]
  coef_name <- colnames(base_design)[coef_idx]
  g_col <- base_design[, coef_idx, drop = FALSE]
  nuis_base <- base_design[, -coef_idx, drop = FALSE]

  rank_nuis_raw <- if (ncol(nuis_base) > 0L) qr(nuis_base, tol = tol)$rank else 0L
  rank_raw <- qr(base_design, tol = tol)$rank
  estimable_raw <- (rank_raw > rank_nuis_raw)
  df_raw <- as.integer(n_samples - rank_raw)

  if (is.null(P)) {
    return(list(
      design = base_design,
      coef_idx = coef_idx,
      coef_name = coef_name,
      k_cov_input = 0L,
      k_cov = 0L,
      dropped_covs = character(0),
      rank_raw = rank_raw,
      rank_adj = rank_raw,
      df_raw = df_raw,
      df_adj = df_raw,
      estimable_raw = estimable_raw,
      estimable_adj = estimable_raw,
      R2_marginal = 0,
      R2_cond = 0,
      VIF_cond = 1,
      info_retention = 1,
      rank_deficient_input = FALSE
    ))
  }

  Q_raw <- as.matrix(P)
  k_cov_input <- ncol(Q_raw)
  keep_var <- apply(Q_raw, 2L, function(x) stats::sd(x) > 1e-8)
  Q <- Q_raw[, keep_var, drop = FALSE]

  if (ncol(Q) > 0L) {
    if (transform == "ilr") {
      Q <- if (ncol(Q) >= 2L) .ilr_transform(Q, eps = clr_eps) else Q[, FALSE, drop = FALSE]
    } else if (transform == "clr") {
      Q <- if (ncol(Q) >= 2L) .clr_transform(Q, eps = clr_eps) else Q[, FALSE, drop = FALSE]
    }
  }

  indep <- .independent_cols_given_nuis(Q, nuis_base, tol = tol)
  Q_keep <- indep$Q_keep
  dropped_covs <- c(colnames(Q_raw)[!keep_var], indep$dropped)

  if (ncol(Q_keep) > 0L) {
    colnames(Q_keep) <- make.names(paste0("comp_", colnames(Q_keep)), unique = TRUE)
    design <- cbind(base_design, Q_keep)
    nuis_adj <- cbind(nuis_base, Q_keep)
    k_cov <- ncol(Q_keep)
  } else {
    design <- base_design
    nuis_adj <- nuis_base
    k_cov <- 0L
  }

  rank_nuis_adj <- if (ncol(nuis_adj) > 0L) qr(nuis_adj, tol = tol)$rank else 0L
  rank_adj <- qr(design, tol = tol)$rank
  estimable_adj <- (rank_adj > rank_nuis_adj)
  df_adj <- as.integer(n_samples - rank_adj)

  y_bin <- as.numeric(g_col[, 1L])
  R2_marginal <- 0
  if (ncol(Q_keep) > 0L && stats::var(y_bin) > 0) {
    y_c <- y_bin - mean(y_bin)
    Q_c <- scale(Q_keep, center = TRUE, scale = FALSE)
    r_m <- .residualize_on(y_c, Q_c, tol = tol)
    R2_marginal <- max(0, min(1, 1 - sum(r_m^2) / sum(y_c^2)))
  }

  R2_cond <- 0
  g_perp <- .residualize_on(y_bin, nuis_base, tol = tol)
  ss_g_perp <- sum(g_perp^2)
  if (!estimable_raw || ss_g_perp < 1e-12) {
    R2_cond <- 1
  } else if (ncol(Q_keep) > 0L) {
    Q_perp <- .residualize_on(Q_keep, nuis_base, tol = tol)
    g_perp2 <- .residualize_on(g_perp, Q_perp, tol = tol)
    R2_cond <- max(0, min(1, 1 - sum(g_perp2^2) / ss_g_perp))
  }
  if (!estimable_adj) {
    R2_cond <- 1
  }
  VIF_cond <- if (R2_cond < 1 - 1e-8) 1 / (1 - R2_cond) else Inf
  info_retention <- max(0, 1 - R2_cond)

  rs_raw <- rowSums(Q_raw)
  is_simplex_input <- (k_cov_input >= 2L && stats::sd(rs_raw) < 1e-4 && abs(mean(rs_raw) - 1) < 1e-2)
  expected_max_rank <- if (is_simplex_input) k_cov_input - 1L else k_cov_input
  rank_deficient_input <- (k_cov < expected_max_rank) || (rank_adj < ncol(design))

  list(
    design = design,
    coef_idx = coef_idx,
    coef_name = coef_name,
    k_cov_input = k_cov_input,
    k_cov = k_cov,
    dropped_covs = unique(dropped_covs),
    rank_raw = rank_raw,
    rank_adj = rank_adj,
    df_raw = df_raw,
    df_adj = df_adj,
    estimable_raw = estimable_raw,
    estimable_adj = estimable_adj,
    R2_marginal = R2_marginal,
    R2_cond = R2_cond,
    VIF_cond = VIF_cond,
    info_retention = info_retention,
    rank_deficient_input = rank_deficient_input
  )
}

#' @keywords internal
.map_celltypes_to_lineages <- function(types, lineage_map = NULL) {
  input_types <- as.character(types)
  types <- unique(input_types)
  dict <- compguard_lineage_dict
  out <- rep(NA_character_, length(types))
  names(out) <- types

  if (!is.null(lineage_map)) {
    if (is.null(names(lineage_map))) {
      stop("`lineage_map` must be a named character vector: c(raw_type = 'CanonicalLineage').",
           call. = FALSE)
    }
    hit <- intersect(types, names(lineage_map))
    out[hit] <- unname(lineage_map[hit])
  }

  state_hits <- .detect_state_columns(types)
  norm_types <- .normalize_celltype_label(types)

  for (i in seq_along(types)) {
    if (!is.na(out[i])) next
    if (types[i] %in% state_hits) {
      out[i] <- NA_character_
      next
    }
    nm <- norm_types[i]
    matched <- NA_character_
    for (j in seq_len(nrow(dict))) {
      if (grepl(dict$pattern[j], nm, perl = TRUE)) {
        matched <- dict$lineage[j]
        break
      }
    }
    out[i] <- matched
  }
  mapped <- out[match(input_types, types)]
  names(mapped) <- input_types
  mapped
}

#' @keywords internal
.signed_z_from_p <- function(pval, direction) {
  p_clamped <- pmin(1 - 1e-15, pmax(1e-300, as.numeric(pval)))
  z_mag <- stats::qnorm(p_clamped / 2, lower.tail = FALSE)
  sgn <- ifelse(tolower(as.character(direction)) == "up", 1, -1)
  sgn * z_mag
}

#' Generate a Reproducible Multi-Compartment Synthetic Bulk RNA-Seq Example
#'
#' Creates a self-contained synthetic bulk RNA-seq count matrix, cell-type
#' composition matrices (\code{P_cell} and \code{P_RNA}), purified expression
#' matrices for multiple compartments (\code{Z_list} including \code{Epithelial},
#' \code{T_NK}, \code{Fibroblast}, and \code{Myeloid}, plus legacy alias
#' \code{Z_epi}), single-cell reference metadata (\code{ref_meta}), and pathway
#' gene sets for testing, examples, and vignettes.
#'
#' @param n_genes Integer number of genes (default 400).
#' @param n_samples Integer number of samples (default 24, balanced 12 vs 12).
#' @param seed Random seed for reproducibility (default 42).
#' @return A list with elements \code{counts}, \code{Z_epi}, \code{Z_list},
#'   \code{group}, \code{P_cell}, \code{P_RNA}, \code{ref_meta}, and
#'   \code{pathways}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 250, n_samples = 20)
#' aud <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta)
#' print(aud)
simulate_compguard_example <- function(n_genes = 400L, n_samples = 24L, seed = 42L) {
  set.seed(seed)
  n_pos <- as.integer(floor(n_samples / 2L))
  n_neg <- as.integer(n_samples - n_pos)
  samples <- paste0("S", seq_len(n_samples))
  genes <- paste0("GENE", seq_len(n_genes))
  group <- factor(c(rep("Normal", n_neg), rep("Tumor", n_pos)),
                  levels = c("Normal", "Tumor"))

  types <- c("Epithelial", "T_NK", "Fibroblast", "Myeloid", "Endothelial")
  s_vec <- c(Epithelial = 1.0, T_NK = 0.372, Fibroblast = 0.682,
             Myeloid = 0.686, Endothelial = 0.638)

  alpha_neg <- c(3.5, 2.5, 2.0, 1.5, 1.0)
  alpha_pos <- c(5.5, 1.5, 2.5, 2.0, 0.8)
  rdir <- function(n, a) {
    m <- matrix(stats::rgamma(n * length(a), shape = rep(a, each = n)), nrow = n)
    m / rowSums(m)
  }
  P_cell <- rbind(rdir(n_neg, alpha_neg), rdir(n_pos, alpha_pos))
  rownames(P_cell) <- samples
  colnames(P_cell) <- types

  P_RNA <- sweep(P_cell, 2L, s_vec, "*")
  P_RNA <- P_RNA / rowSums(P_RNA)

  base_mu <- matrix(stats::rgamma(n_genes * length(types), shape = 2, rate = 0.04),
                    nrow = n_genes, ncol = length(types),
                    dimnames = list(genes, types))
  epi_fc <- rep(1.0, n_genes)
  epi_fc[1:min(40L, n_genes)] <- 2.2
  if (n_genes >= 80L) epi_fc[41:80] <- 0.45
  tnk_fc <- rep(1.0, n_genes)
  if (n_genes >= 160L) tnk_fc[121:160] <- 2.4
  if (n_genes >= 120L) {
    base_mu[81:120, "Fibroblast"] <- base_mu[81:120, "Fibroblast"] * 5.0
  }

  counts <- matrix(0L, nrow = n_genes, ncol = n_samples, dimnames = list(genes, samples))
  Z_epi <- matrix(0L, nrow = n_genes, ncol = n_samples, dimnames = list(genes, samples))
  Z_tnk <- matrix(0L, nrow = n_genes, ncol = n_samples, dimnames = list(genes, samples))
  Z_fib <- matrix(0L, nrow = n_genes, ncol = n_samples, dimnames = list(genes, samples))
  Z_mye <- matrix(0L, nrow = n_genes, ncol = n_samples, dimnames = list(genes, samples))

  for (i in seq_len(n_samples)) {
    is_t <- (group[i] == "Tumor")
    mu_epi <- base_mu[, "Epithelial"] * if (is_t) epi_fc else 1.0
    mu_tnk <- base_mu[, "T_NK"] * if (is_t) tnk_fc else 1.0
    mu_fib <- base_mu[, "Fibroblast"]
    mu_mye <- base_mu[, "Myeloid"]
    mu_end <- base_mu[, "Endothelial"]
    mu_tot <- mu_epi * P_RNA[i, "Epithelial"] +
      mu_tnk * P_RNA[i, "T_NK"] +
      mu_fib * P_RNA[i, "Fibroblast"] +
      mu_mye * P_RNA[i, "Myeloid"] +
      mu_end * P_RNA[i, "Endothelial"]
    Z_epi[, i] <- stats::rnbinom(n_genes, size = 15, mu = pmax(mu_epi * 4, 1))
    Z_tnk[, i] <- stats::rnbinom(n_genes, size = 15, mu = pmax(mu_tnk * 2.5, 1))
    Z_fib[, i] <- stats::rnbinom(n_genes, size = 15, mu = pmax(mu_fib * 3, 1))
    Z_mye[, i] <- stats::rnbinom(n_genes, size = 15, mu = pmax(mu_mye * 3, 1))
    counts[, i] <- stats::rnbinom(n_genes, size = 15, mu = pmax(mu_tot * 6, 1))
  }

  pathways <- list(
    PATH_EPI_UP = genes[1:min(35L, n_genes)],
    PATH_EPI_DOWN = genes[41:min(75L, n_genes)],
    PATH_STROMA_CONFOUND = genes[81:min(115L, n_genes)],
    PATH_TNK_UP = genes[121:min(155L, n_genes)]
  )
  for (k in seq_len(8L)) {
    pathways[[paste0("PATH_NULL_", k)]] <- sample(genes, min(30L, n_genes))
  }

  ref_meta <- data.frame(
    cell_type = c(rep("Epithelial", 2500L), rep("T_NK", 2100L),
                  rep("Fibroblast", 2100L), rep("Myeloid", 2100L)),
    suspension_type = rep("cell", 8800L),
    donor_id = rep(paste0("D", seq_len(5L)), length.out = 8800L),
    stringsAsFactors = FALSE
  )

  list(
    counts = counts,
    Z_epi = Z_epi,
    Z_list = list(Epithelial = Z_epi, T_NK = Z_tnk, Fibroblast = Z_fib, Myeloid = Z_mye),
    group = group,
    P_cell = P_cell,
    P_RNA = P_RNA,
    ref_meta = ref_meta,
    pathways = pathways
  )
}

.check_ids <- function(ids, label) {
  if (!is.null(ids) && (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)))
    stop(label, " sample IDs must be unique and non-empty.", call. = FALSE)
  invisible(ids)
}
