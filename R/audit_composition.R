#' Pre-Flight Pan-Compartment Composition-Adjustment Identifiability Audit
#'
#' Evaluates design-matrix identifiability, conditional group-composition
#' collinearity, exact QR matrix rank, contrast estimability, target-compartment
#' abundance and dilution risk, cell-state or target sub-lineage splitting
#' traps, CLR zero-inflation risk, and donor-level single-cell reference
#' integrity before running composition-adjusted bulk differential expression
#' or GSEA for \emph{any} target cell compartment (epithelial, immune, stromal,
#' neural, melanocytic, or hematopoietic).
#'
#' Unlike marginal correlation checks, \code{audit_composition()} evaluates the
#' actual linear design matrix (\code{~ group + P} or paired
#' \code{~ patient + group + P}) by residualizing both \code{group} and
#' \code{P} on nuisance covariates (such as patient fixed effects), using QR
#' decomposition to compute exact rank, residual degrees of freedom, and
#' contrast estimability.
#'
#' @param P Optional numeric sample-by-cell-type matrix, data.frame, or
#'   \code{"compguard_deconv"} object from \code{\link{import_deconvolution}}.
#'   May be \code{NULL} when auditing \code{ref_meta} alone.
#' @param group Binary factor or character vector of group labels (2 levels).
#' @param patient Optional vector of patient/donor IDs for paired fixed-effect
#'   designs (\code{~ patient + group}).
#' @param ref_meta Optional data.frame of single-cell reference metadata with
#'   columns such as \code{cell_type} (or \code{lineage}),
#'   \code{suspension_type} (or \code{modality}/\code{assay}/\code{platform}),
#'   and \code{donor_id} (or \code{patient}). When \code{NULL}, reference
#'   integrity is explicitly reported as \code{"NOT_ASSESSED"}.
#' @param source_ref_meta Optional metadata for the available source pool, kept
#'   separate from the sampled reference. A reference_fold column permits
#'   separate source-pool summaries for cross-fitted references.
#' @param reference_manifest Optional data.frame with sample_id, test_donor_id
#'   and reference_fold. Quantity-warning comparisons require a complete
#'   manifest, recognized homogeneous modality and zero test/reference donor
#'   overlap within every used reference fold.
#' @param reference_policy Character policy: comparison (default) permits
#'   quantity-warning-only references as unverified comparisons after manifest
#'   checks; strict retains the original execution block. Existing numeric
#'   thresholds and GUARD flags are retained. Unverified comparisons cannot be
#'   automatically promoted to the primary comparator.
#' @param target_lineage Character string naming the target compartment lineage
#'   for abundance, sub-splitting, and reference sparsity checks (default
#'   \code{"Epithelial"}; accepts any canonical or custom lineage name, or
#'   \code{NULL} for tissue-wide bulk auditing without a single target).
#' @param lineage_map Optional named character vector mapping custom raw cell
#'   type labels to canonical lineage names.
#' @param r2_caution Numeric empirical threshold for moderate conditional
#'   collinearity caution (default \code{0.50}, conditional \code{VIF = 2.0}).
#' @param r2_guard Numeric empirical threshold for severe conditional
#'   collinearity guard (default \code{0.70}, conditional \code{VIF = 3.33}).
#' @param df_guard Minimum residual degrees of freedom after adding composition
#'   covariates before triggering \code{"GUARD"} (default \code{8L}).
#' @param df_ratio_guard Minimum ratio \code{df_adj / df_raw} before triggering
#'   \code{"GUARD"} (default \code{0.50}).
#' @param target_median_caution Median target-compartment share below which
#'   minority-compartment dilution caution is raised (default \code{0.15}).
#' @param target_median_guard Median target-compartment share below which
#'   severe minority-compartment dilution guard is raised (default \code{0.05}).
#' @param min_ref_target_cells Minimum total target-lineage cells in the
#'   single-cell reference (default \code{2000L}).
#' @param min_ref_donors Minimum number of active target donors in the
#'   single-cell reference (default \code{3L}).
#' @param min_cells_per_active_donor Minimum target-lineage cells required for a
#'   donor to count as an active donor (default \code{50L}).
#' @param min_median_donor_cells Minimum median target-lineage cells per target
#'   donor (default \code{100L}).
#' @param max_single_donor_share Maximum fraction of target-lineage reference
#'   cells allowed from any single donor before triggering \code{"GUARD"}
#'   (default \code{0.70}).
#' @param simplex_tol Maximum tolerable deviation of row sums from 1 before
#'   flagging \code{simplex_deviation} (default \code{0.05}).
#'
#' @return An S3 object of class \code{"compguard_audit"} containing
#'   \code{status} (\code{"PASS"}, \code{"CAUTION"}, \code{"GUARD"}, or
#'   \code{"NOT_ASSESSED"}), \code{reference_status},
#'   \code{hard_block_covariate}, \code{target_abundance_status},
#'   \code{covariate_estimand_scope}, \code{recommended_strategy},
#'   \code{flags}, \code{metrics}, and \code{celltype_cors}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 24)
#' aud_epi <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta,
#'                              target_lineage = "Epithelial")
#' aud_tnk <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta,
#'                              target_lineage = "T_NK")
#' print(aud_tnk)
audit_composition <- function(P = NULL,
                              group,
                              patient = NULL,
                              ref_meta = NULL,
                              target_lineage = "Epithelial",
                              lineage_map = NULL,
                              r2_caution = 0.50,
                              r2_guard = 0.70,
                              df_guard = 8L,
                              df_ratio_guard = 0.50,
                              target_median_caution = 0.15,
                              target_median_guard = 0.05,
                              min_ref_target_cells = 2000L,
                              min_ref_donors = 3L,
                              min_cells_per_active_donor = 50L,
                              min_median_donor_cells = 100L,
                              max_single_donor_share = 0.70,
                              simplex_tol = 0.05,
                              source_ref_meta = NULL,
                              reference_manifest = NULL,
                              reference_policy = c("comparison", "strict")) {
  reference_policy <- match.arg(reference_policy)
  if (inherits(P, "compguard_deconv")) {
    P <- P$P
  }
  ids <- if (!is.null(P) && !is.null(rownames(P))) rownames(P) else names(group)
  if (!is.null(ids) && length(ids) != length(group))
    stop("nrow(P) must equal length(group).", call. = FALSE)
  g <- .validate_binary_group(group, sample_ids = ids)
  n_samples <- length(g)
  pt <- .align_patient_vector(patient, n_samples = n_samples, sample_ids = ids)

  if (!is.null(P)) {
    P <- .clean_prop_matrix(P, allow_negative = FALSE)
    if (nrow(P) != n_samples) {
      stop("nrow(P) must equal length(group).", call. = FALSE)
    }
  }

  tab_g <- table(g)
  n_neg <- as.integer(tab_g[1L])
  n_pos <- as.integer(tab_g[2L])
  n_eff <- 4 * n_pos * n_neg / (n_pos + n_neg)
  imbalance_ratio <- max(n_pos, n_neg) / max(1L, min(n_pos, n_neg))

  des <- .build_design(g, P = P, patient = pt, transform = "linear")
  df_raw <- des$df_raw
  df_adj <- des$df_adj
  df_ratio <- if (df_raw > 0L) df_adj / df_raw else 0

  flags <- list()
  add_flag <- function(check, severity, value, message) {
    flags[[length(flags) + 1L]] <<- data.frame(
      check = check,
      severity = severity,
      value = as.character(value),
      message = message,
      stringsAsFactors = FALSE
    )
  }

  hard_block_covariate <- FALSE
  celltype_cors <- numeric(0)
  zero_frac <- NA_real_
  simplex_dev <- NA_real_
  state_cols <- character(0)
  has_target_split <- FALSE
  target_sub_cols <- character(0)
  target_present_in_P <- NA
  target_median_share <- NA_real_
  target_frac_below_05 <- NA_real_
  target_frac_below_02 <- NA_real_
  target_abundance_status <- "NOT_ASSESSED"
  covariate_estimand_scope <- "NOT_ASSESSED"

  # 0. Base-design contrast estimability
  if (!des$estimable_raw) {
    hard_block_covariate <- TRUE
    add_flag("base_estimability", "GUARD", "non-estimable",
             "Target `group` contrast is not estimable even in the base design (check patient/group confounding).")
  }

  if (!is.null(P)) {
    # 1. Contrast estimability & QR rank check after adding P
    if (!des$estimable_adj) {
      hard_block_covariate <- TRUE
      add_flag("contrast_estimability", "GUARD",
               sprintf("estimable=FALSE (rank=%d/%d)", des$rank_adj, ncol(des$design)),
               "Target `group` contrast becomes non-estimable after adding composition covariates.")
    } else if (des$rank_deficient_input) {
      add_flag("matrix_rank", "CAUTION",
               sprintf("rank=%d (input_cols=%d, kept=%d)", des$rank_adj, des$k_cov_input, des$k_cov),
               "Input composition matrix contains collinear/redundant columns beyond a single simplex constraint; redundant nuisance columns were pruned via QR.")
    } else {
      add_flag("contrast_estimability", "PASS",
               sprintf("estimable=TRUE (rank=%d/%d)", des$rank_adj, ncol(des$design)),
               "Target `group` contrast is estimable with full adjusted design rank.")
    }

    # 2. Conditional collinearity R^2(group ~ P | nuisance)
    r2_val <- des$R2_cond
    vif_val <- des$VIF_cond
    if (r2_val >= r2_guard) {
      add_flag("collinearity", "GUARD",
               sprintf("R2_cond=%.3f (VIF_cond=%.2f, R2_marg=%.3f)", r2_val, vif_val, des$R2_marginal),
               "Severe conditional group-composition collinearity; covariate adjustment inflates variance and degrades identifiability.")
    } else if (r2_val >= r2_caution) {
      add_flag("collinearity", "CAUTION",
               sprintf("R2_cond=%.3f (VIF_cond=%.2f, R2_marg=%.3f)", r2_val, vif_val, des$R2_marginal),
               "Moderate conditional group-composition collinearity; report sensitivity across models and verify estimand.")
    } else {
      add_flag("collinearity", "PASS",
               sprintf("R2_cond=%.3f (VIF_cond=%.2f, R2_marg=%.3f)", r2_val, vif_val, des$R2_marginal),
               "Conditional group-composition collinearity is below empirical caution threshold.")
    }

    # 3. Exact residual degrees of freedom
    if (df_adj <= 0L) {
      hard_block_covariate <- TRUE
      add_flag("degrees_of_freedom", "GUARD",
               sprintf("df_adj=%d (rank=%d, df_raw=%d)", df_adj, des$rank_adj, df_raw),
               "Zero residual degrees of freedom after adding composition covariates; covariate adjustment is blocked.")
    } else if (df_adj < df_guard || df_ratio < df_ratio_guard) {
      add_flag("degrees_of_freedom", "GUARD",
               sprintf("df_adj=%d, ratio=%.2f (rank=%d)", df_adj, df_ratio, des$rank_adj),
               "Severe residual degree-of-freedom loss; avoid multi-covariate adjustment in small or paired designs.")
    } else if (df_adj < 15L || df_ratio < 0.70) {
      add_flag("degrees_of_freedom", "CAUTION",
               sprintf("df_adj=%d, ratio=%.2f (rank=%d)", df_adj, df_ratio, des$rank_adj),
               "Moderate residual degree-of-freedom reduction after adding composition covariates.")
    } else {
      add_flag("degrees_of_freedom", "PASS",
               sprintf("df_adj=%d, ratio=%.2f (rank=%d)", df_adj, df_ratio, des$rank_adj),
               "Adequate residual degrees of freedom.")
    }

    # 4. Simplex deviation check
    simplex_dev <- max(abs(rowSums(P) - 1))
    if (simplex_dev > simplex_tol) {
      add_flag("simplex_deviation", "CAUTION",
               sprintf("max|rowSum-1|=%.3f", simplex_dev),
               "Row sums of `P` deviate substantially from 1; verify whether `P` represents full-tissue fractions or scores.")
    }

    # 5. State / cycling columns
    state_cols <- .detect_state_columns(colnames(P))
    if (length(state_cols) > 0L) {
      add_flag("state_columns", "GUARD",
               paste(state_cols, collapse = ", "),
               "Detected cell-state/proliferation column(s) that conflate cell state with lineage abundance; collapse into parent lineages before adjustment.")
    } else {
      add_flag("state_columns", "PASS", "none", "No cell-state or cycling covariate columns detected.")
    }

    # 6. Target-compartment presence, splitting, and abundance/dilution audit
    if (!is.null(target_lineage) && nzchar(target_lineage)) {
      mapped_lins <- .map_celltypes_to_lineages(colnames(P), lineage_map = lineage_map)
      exact_match <- tolower(trimws(colnames(P))) == tolower(trimws(target_lineage))
      mapped_match <- !is.na(mapped_lins) & tolower(mapped_lins) == tolower(trimws(target_lineage))
      target_sub_cols <- colnames(P)[exact_match | mapped_match]
      target_present_in_P <- length(target_sub_cols) > 0L
      has_target_split <- length(target_sub_cols) > 1L

      if (!target_present_in_P) {
        target_abundance_status <- "NOT_ASSESSED"
        covariate_estimand_scope <- "Bulk_Average_Intrinsic_Target_Absent"
        add_flag("target_present_in_P", "CAUTION",
                 sprintf("'%s' not found in P", target_lineage),
                 sprintf("Target lineage '%s' was not matched to any column of `P`; supply `lineage_map` or verify column names.", target_lineage))
      } else {
        add_flag("target_present_in_P", "PASS",
                 paste(target_sub_cols, collapse = ", "),
                 sprintf("Target lineage '%s' matched in composition matrix `P`.", target_lineage))

        if (has_target_split) {
          add_flag("target_compartment_split", "GUARD",
                   paste(target_sub_cols, collapse = ", "),
                   sprintf("Multiple sub-columns map to target compartment '%s'; aggregate into a single canonical target lineage before modeling.", target_lineage))
        } else {
          add_flag("target_compartment_split", "PASS", "none",
                   sprintf("No sub-lineage splitting detected for target compartment '%s'.", target_lineage))
        }

        target_share <- rowSums(P[, target_sub_cols, drop = FALSE])
        target_median_share <- stats::median(target_share)
        target_frac_below_05 <- mean(target_share < 0.05)
        target_frac_below_02 <- mean(target_share < 0.02)

        covariate_estimand_scope <- if (target_median_share >= 0.50) {
          "Target_Dominant_Proxy"
        } else if (target_median_share >= target_median_caution) {
          "Mixed_Bulk_Average_Intrinsic"
        } else {
          "Minority_Compartment_Attenuated"
        }

        if (target_median_share < target_median_guard || target_frac_below_02 > 0.30) {
          target_abundance_status <- "GUARD"
          add_flag("target_abundance", "GUARD",
                   sprintf("median=%.1f%% (<2%% in %.0f%% samples)", 100 * target_median_share, 100 * target_frac_below_02),
                   sprintf("Severe minority-compartment dilution for '%s': linear bulk covariates target bulk-averaged shifts rather than '%s', and deconvolved Z risks strong prior shrinkage/leakage.", target_lineage, target_lineage))
        } else if (target_median_share < target_median_caution || target_frac_below_05 > 0.15) {
          target_abundance_status <- "CAUTION"
          add_flag("target_abundance", "CAUTION",
                   sprintf("median=%.1f%% (<5%% in %.0f%% samples)", 100 * target_median_share, 100 * target_frac_below_05),
                   sprintf("Moderate minority-compartment dilution for '%s': covariate adjustment estimates bulk-averaged intrinsic shifts; rely on verified compartment-specific Z with leakage checks.", target_lineage))
        } else {
          target_abundance_status <- "PASS"
          add_flag("target_abundance", "PASS",
                   sprintf("median=%.1f%% (%s)", 100 * target_median_share, covariate_estimand_scope),
                   sprintf("Target compartment '%s' has adequate bulk share.", target_lineage))
        }
      }
    } else {
      covariate_estimand_scope <- "Bulk_Average_Intrinsic"
    }

    # 7. Zero inflation / CLR pseudocount risk
    zero_frac <- mean(P < 1e-4)
    if (zero_frac >= 0.15) {
      add_flag("clr_zero_inflation", "CAUTION",
               sprintf("%.1f%% entries <1e-4", 100 * zero_frac),
               "Substantial near-zero proportions; CLR/ILR results may vary across zero-replacement pseudocounts (audit across 1e-4..1e-2).")
    } else {
      add_flag("clr_zero_inflation", "PASS",
               sprintf("%.1f%% entries <1e-4", 100 * zero_frac),
               "Low near-zero fraction.")
    }

    # Per-cell-type conditional correlation with group (given nuisance base)
    nuis_base <- if (!is.null(pt)) stats::model.matrix(~ pt) else matrix(1, nrow = n_samples, ncol = 1L)
    y_bin <- as.numeric(g == levels(g)[2L])
    g_res <- as.numeric(.residualize_on(y_bin, nuis_base))
    celltype_cors <- apply(P, 2L, function(x) {
      x_res <- as.numeric(.residualize_on(x, nuis_base))
      if (stats::sd(x_res) < 1e-10 || stats::sd(g_res) < 1e-10) return(0)
      stats::cor(g_res, x_res)
    })
  } else {
    add_flag("composition_matrix", "NOT_ASSESSED", "P=NULL",
             "No composition matrix `P` supplied; covariate identifiability checks were skipped.")
  }

  # 8. Single-cell reference integrity checks (modality + total target cells + active donors/concentration)
  ref_modality_mixed <- NA
  ref_missing_modality_frac <- NA_real_
  ref_unrecognized_modality_frac <- NA_real_
  n_ref_total <- NA_integer_
  n_ref_target <- NA_integer_
  n_ref_donors <- NA_integer_
  n_ref_target_donors <- NA_integer_
  n_ref_active_target_donors <- NA_integer_
  median_ref_donor_target_cells <- NA_real_
  obs_max_donor_share <- NA_real_
  ref_dim_status <- c(modality = "NOT_ASSESSED", target_cells = "NOT_ASSESSED", donors = "NOT_ASSESSED")
  reference_status <- "NOT_ASSESSED"
  reference_target_semantics <- if (!is.null(target_lineage) &&
    identical(tolower(trimws(target_lineage)), "other")) "RESIDUAL_HETEROGENEOUS" else "NAMED_TARGET"

  if (is.null(ref_meta)) {
    add_flag("reference_integrity", "NOT_ASSESSED", "ref_meta=NULL",
             "Single-cell reference metadata not provided; modality homogeneity, target-cell coverage, and donor balance were NOT assessed.")
  } else {
    if (!is.data.frame(ref_meta)) {
      stop("`ref_meta` must be a data.frame.", call. = FALSE)
    }
    n_ref_total <- as.integer(nrow(ref_meta))

    mod_col <- intersect(c("suspension_type", "modality", "assay", "platform"), colnames(ref_meta))
    if (length(mod_col) > 0L && n_ref_total > 0L) {
      raw_vals <- as.character(ref_meta[[mod_col[1L]]])
      mod_cls <- .classify_ref_modality(raw_vals)
      has_cell <- any(mod_cls == "cell")
      has_nuc <- any(mod_cls == "nucleus")
      n_miss <- sum(mod_cls == "missing_or_unknown")
      n_unrec <- sum(mod_cls == "unrecognized")
      n_valid <- sum(mod_cls %in% c("cell", "nucleus"))
      ref_missing_modality_frac <- n_miss / n_ref_total
      ref_unrecognized_modality_frac <- n_unrec / n_ref_total

      if (has_cell && has_nuc) {
        ref_modality_mixed <- TRUE
        ref_dim_status["modality"] <- "GUARD"
        add_flag("reference_modality", "GUARD",
                 paste(unique(raw_vals[!is.na(raw_vals)]), collapse = " + "),
                 "Single-cell reference mixes scRNA-seq (cell) and snRNA-seq (nucleus); restrict to a single platform before expression deconvolution.")
      } else if (n_valid == 0L) {
        ref_modality_mixed <- NA
        ref_dim_status["modality"] <- "NOT_ASSESSED"
        add_flag("reference_modality", "NOT_ASSESSED",
                 sprintf("0%% recognized (%d missing/unknown, %d unrecognized of %d)",
                         n_miss, n_unrec, n_ref_total),
                 "Reference modality column contains no recognized scRNA/snRNA platform labels; platform homogeneity was NOT assessed.")
      } else if (n_miss > 0L || n_unrec > 0L) {
        ref_modality_mixed <- NA
        ref_dim_status["modality"] <- "NOT_ASSESSED"
        add_flag("reference_modality", "NOT_ASSESSED",
                 sprintf("%d/%d recognized (%d missing/unknown, %d unrecognized)",
                         n_valid, n_ref_total, n_miss, n_unrec),
                 "Reference modality column has missing, unknown, or unrecognized entries; platform homogeneity cannot be verified as PASS.")
      } else {
        ref_modality_mixed <- FALSE
        ref_dim_status["modality"] <- "PASS"
        add_flag("reference_modality", "PASS",
                 paste(unique(raw_vals), collapse = ", "),
                 "Reference modality is verified homogeneous across all cells.")
      }
    } else {
      add_flag("reference_modality", "NOT_ASSESSED", "missing column",
               "Reference modality/assay column missing; platform homogeneity was NOT assessed.")
    }

    type_col <- intersect(c("cell_type", "type", "lineage"), colnames(ref_meta))
    tgt_mask <- NULL
    if (length(type_col) > 0L && n_ref_total > 0L && !is.null(target_lineage) && nzchar(target_lineage)) {
      raw_types <- as.character(ref_meta[[type_col[1L]]])
      valid_type_mask <- !.is_missing_reference_type(raw_types)
      if (!any(valid_type_mask)) {
        add_flag("reference_sparsity", "NOT_ASSESSED", "all missing/unknown",
                 "Reference cell_type/lineage column contains only missing or unknown labels; target-lineage coverage was NOT assessed.")
      } else {
        mapped_ref_types <- rep(NA_character_, length(raw_types))
        mapped_ref_types[valid_type_mask] <- .map_celltypes_to_lineages(
          raw_types[valid_type_mask], lineage_map = lineage_map
        )
        exact_ref <- valid_type_mask & (tolower(trimws(raw_types)) == tolower(trimws(target_lineage)))
        mapped_ref <- !is.na(mapped_ref_types) & (tolower(mapped_ref_types) == tolower(trimws(target_lineage)))
        tgt_mask <- exact_ref | mapped_ref
        n_ref_target <- as.integer(sum(tgt_mask))
        if (identical(reference_target_semantics, "RESIDUAL_HETEROGENEOUS")) {
          ref_dim_status["target_definition"] <- "GUARD"
          add_flag("reference_target_definition", "GUARD", "Other residual compartment",
                   "Other cells are counted as observed, but a heterogeneous residual group is not a specific lineage. Supply an explicit mapping to a defined target before primary promotion.")
        }
        if (n_ref_target < min_ref_target_cells) {
          ref_dim_status["target_cells"] <- "GUARD"
          add_flag("reference_sparsity", "GUARD",
                   sprintf("%d %s cells", n_ref_target, target_lineage),
                   sprintf("Target lineage (%s) has fewer than %d reference cells; direct expression purification risks posterior collapse.",
                           target_lineage, min_ref_target_cells))
        } else {
          ref_dim_status["target_cells"] <- "PASS"
          add_flag("reference_sparsity", "PASS",
                   sprintf("%d %s cells", n_ref_target, target_lineage),
                   "Target lineage reference cell count meets empirical source-atlas threshold.")
        }
      }
    } else {
      add_flag("reference_sparsity", "NOT_ASSESSED", "missing column or target_lineage",
               "Reference cell_type/lineage column or target_lineage missing; target-lineage cell count was NOT assessed.")
    }

    donor_col <- intersect(c("donor_id", "patient_id", "patient", "donor", "subject", "sample_id"), colnames(ref_meta))
    if (length(donor_col) > 0L && n_ref_total > 0L) {
      d_all <- as.character(ref_meta[[donor_col[1L]]])
      valid_d <- !.is_missing_or_unknown_label(d_all)
      if (!any(valid_d)) {
        add_flag("reference_donors", "NOT_ASSESSED", "all missing/unknown",
                 "Reference donor/patient column contains only missing or unknown labels; donor diversity was NOT assessed.")
      } else {
        n_ref_donors <- length(unique(d_all[valid_d]))
        if (!is.null(tgt_mask)) {
          tgt_d <- d_all[valid_d & tgt_mask]
          n_ref_target_donors <- length(unique(tgt_d))
          if (length(tgt_d) > 0L) {
            tab_td <- as.numeric(table(tgt_d))
            n_ref_active_target_donors <- as.integer(sum(tab_td >= min_cells_per_active_donor))
            median_ref_donor_target_cells <- stats::median(tab_td)
            obs_max_donor_share <- max(tab_td) / sum(tab_td)
          } else {
            n_ref_active_target_donors <- 0L
            median_ref_donor_target_cells <- 0
            obs_max_donor_share <- 1
          }
        }
        eff_donors <- if (!is.na(n_ref_active_target_donors)) n_ref_active_target_donors else n_ref_donors
        too_few_active <- eff_donors < min_ref_donors
        too_sparse_median <- is.finite(median_ref_donor_target_cells) &&
          median_ref_donor_target_cells < min_median_donor_cells
        too_concentrated <- is.finite(obs_max_donor_share) &&
          obs_max_donor_share > max_single_donor_share

        if (too_few_active || too_sparse_median || too_concentrated) {
          ref_dim_status["donors"] <- "GUARD"
          add_flag("reference_donors", "GUARD",
                   sprintf("%d active/%d target donors (median=%.0f cells/donor, max_share=%.0f%%)",
                           if (is.na(n_ref_active_target_donors)) n_ref_donors else n_ref_active_target_donors,
                           if (is.na(n_ref_target_donors)) n_ref_donors else n_ref_target_donors,
                           if (is.na(median_ref_donor_target_cells)) NA_real_ else median_ref_donor_target_cells,
                           if (is.na(obs_max_donor_share)) NA_real_ else 100 * obs_max_donor_share),
                   sprintf("Reference fails donor balance (>=%d active donors with >=%d target cells, median >=%d cells/donor, max single-donor share <=%.0f%%); direct purification risks donor overfitting or sparsity collapse.",
                           min_ref_donors, min_cells_per_active_donor, min_median_donor_cells, 100 * max_single_donor_share))
        } else {
          ref_dim_status["donors"] <- "PASS"
          add_flag("reference_donors", "PASS",
                   sprintf("%d active/%d target donors (median=%.0f cells/donor, max_share=%.0f%%)",
                           if (is.na(n_ref_active_target_donors)) n_ref_donors else n_ref_active_target_donors,
                           if (is.na(n_ref_target_donors)) n_ref_donors else n_ref_target_donors,
                           if (is.na(median_ref_donor_target_cells)) NA_real_ else median_ref_donor_target_cells,
                           if (is.na(obs_max_donor_share)) NA_real_ else 100 * obs_max_donor_share),
                   "Reference donor diversity and per-donor target coverage meet empirical thresholds.")
        }
      }
    } else {
      add_flag("reference_donors", "NOT_ASSESSED", "missing column",
               "Reference donor/patient column missing; donor diversity was NOT assessed.")
    }

    if (any(ref_dim_status == "GUARD")) {
      reference_status <- "GUARD"
    } else if (all(ref_dim_status == "PASS")) {
      reference_status <- "PASS"
    } else if (any(ref_dim_status == "PASS")) {
      reference_status <- "PARTIAL_NOT_ASSESSED"
    } else {
      reference_status <- "NOT_ASSESSED"
    }
  }

  flags_df <- do.call(rbind, flags)
  severities <- flags_df$severity
  status <- if ("GUARD" %in% severities) {
    "GUARD"
  } else if ("CAUTION" %in% severities) {
    "CAUTION"
  } else if (all(severities == "NOT_ASSESSED")) {
    "NOT_ASSESSED"
  } else {
    "PASS"
  }

  z_label <- if (!is.null(target_lineage) && nzchar(target_lineage)) {
    paste0("Deconv_Z_", target_lineage)
  } else {
    "Deconv_Z_Target"
  }

  recommended_strategy <- if (status == "NOT_ASSESSED") {
    "Provide_P_or_Reference_Metadata"
  } else if (hard_block_covariate) {
    if (reference_status == "PASS" && target_abundance_status != "GUARD") {
      paste0("Hard_Block_Covariate_Use_", z_label, "_or_Raw")
    } else {
      "Hard_Block_Covariate_Use_Raw"
    }
  } else if (reference_status == "GUARD") {
    "Fix_Reference_First"
  } else if (length(state_cols) > 0L || has_target_split) {
    "Collapse_To_Canonical_Lineages_First"
  } else if (target_abundance_status == "GUARD") {
    "Minority_Target_Dilution_Guard_Avoid_Auto_Z_Use_SingleCell_or_Bulk_Proxy"
  } else if (!is.null(P) && (df_adj < df_guard || df_ratio < df_ratio_guard)) {
    if (reference_status == "PASS") paste0(z_label, "_Direct_or_Unadjusted") else "Unadjusted_or_Verify_Reference"
  } else if (!is.null(P) && des$R2_cond >= r2_guard) {
    if (reference_status == "PASS") paste0(z_label, "_Direct_with_Raw_Sensitivity") else "Unadjusted_or_Verify_Reference"
  } else {
    "Linear_PRNA_with_MultiModel_Sensitivity"
  }

  out <- structure(
    list(
      status = status,
      reference_status = reference_status,
      target_lineage = target_lineage,
      target_abundance_status = target_abundance_status,
      covariate_estimand_scope = covariate_estimand_scope,
      hard_block_covariate = hard_block_covariate,
      recommended_strategy = recommended_strategy,
      flags = flags_df,
      metrics = list(
        target_lineage = target_lineage,
        n_samples = n_samples,
        n_neg = n_neg,
        n_pos = n_pos,
        n_eff = n_eff,
        imbalance_ratio = imbalance_ratio,
        paired = !is.null(pt),
        rank_raw = des$rank_raw,
        rank_adj = des$rank_adj,
        df_raw = df_raw,
        df_adj = df_adj,
        df_ratio = df_ratio,
        k_cov_input = des$k_cov_input,
        k_cov = des$k_cov,
        dropped_covs = des$dropped_covs,
        estimable_raw = des$estimable_raw,
        estimable_adj = des$estimable_adj,
        R2_group = des$R2_cond,
        R2_cond = des$R2_cond,
        R2_marginal = des$R2_marginal,
        VIF_group = des$VIF_cond,
        VIF_cond = des$VIF_cond,
        info_retention = des$info_retention,
        rank_deficient_input = des$rank_deficient_input,
        zero_frac = zero_frac,
        simplex_dev = simplex_dev,
        n_state_cols = length(state_cols),
        has_target_split = has_target_split,
        has_epi_split = has_target_split,
        target_present_in_P = target_present_in_P,
        target_median_share = target_median_share,
        target_frac_below_05 = target_frac_below_05,
        target_frac_below_02 = target_frac_below_02,
        covariate_estimand_scope = covariate_estimand_scope,
        ref_modality_mixed = ref_modality_mixed,
        ref_missing_modality_frac = ref_missing_modality_frac,
        ref_unrecognized_modality_frac = ref_unrecognized_modality_frac,
        n_ref_total = n_ref_total,
        n_ref_target = n_ref_target,
        reference_target_semantics = reference_target_semantics,
        n_ref_donors = n_ref_donors,
        n_ref_target_donors = n_ref_target_donors,
        n_ref_active_target_donors = n_ref_active_target_donors,
        median_ref_donor_target_cells = median_ref_donor_target_cells,
        max_single_donor_share = obs_max_donor_share,
        ref_dim_status = ref_dim_status
      ),
      celltype_cors = celltype_cors
    ),
    class = "compguard_audit"
  )
  integrity <- .audit_reference_manifest(reference_manifest, ref_meta, ids, target_lineage, lineage_map)
  out$reference_integrity <- integrity
  out$reference_manifest <- reference_manifest
  out$hard_block_reference <- !is.null(reference_manifest) && integrity$status != "CHECKED_NO_OVERLAP"
  guard_ref <- flags_df[grepl("^reference_", flags_df$check) & flags_df$severity == "GUARD", , drop = FALSE]
  quantity_only <- nrow(guard_ref) > 0L && all(guard_ref$check %in% c("reference_sparsity", "reference_donors"))
  comparison <- reference_policy == "comparison" && reference_status == "GUARD" &&
    quantity_only && integrity$status == "CHECKED_NO_OVERLAP" && !out$hard_block_reference
  out$reference_execution_status <- if (out$hard_block_reference) "BLOCKED_REFERENCE_INTEGRITY" else if (
    comparison) "UNVERIFIED_REFERENCE_COMPARISON" else if (reference_status == "PASS")
    "REFERENCE_METADATA_CHECKS_PASSED" else if (reference_status == "GUARD")
    "BLOCKED_REFERENCE_GUARD" else "REFERENCE_NOT_FULLY_ASSESSED"
  out$reference_policy <- reference_policy
  scope_audit <- function(s) {
    s$reference_fold <- NULL
    a <- audit_composition(P=P, group=group, patient=patient, ref_meta=s,
      target_lineage=target_lineage, lineage_map=lineage_map,
      min_ref_target_cells=min_ref_target_cells, min_ref_donors=min_ref_donors,
      min_cells_per_active_donor=min_cells_per_active_donor,
      min_median_donor_cells=min_median_donor_cells,
      max_single_donor_share=max_single_donor_share, reference_policy="strict")
    list(reference_status=a$reference_status, metrics=a$metrics,
         flags=a$flags[grepl("^reference_", a$flags$check), , drop=FALSE])
  }
  out$sampled_reference_audits <- list()
  if (!is.null(ref_meta) && "reference_fold" %in% names(ref_meta))
    out$sampled_reference_audits <- lapply(split(ref_meta,ref_meta$reference_fold),scope_audit)
  out$source_reference_audits <- list()
  out$source_reference_integrity <- if (is.null(source_ref_meta)) list(status="NOT_PROVIDED") else
    .audit_reference_manifest(reference_manifest,source_ref_meta,ids,target_lineage,lineage_map)
  if (!is.null(source_ref_meta)) {
    src <- if ("reference_fold" %in% names(source_ref_meta))
      split(source_ref_meta, source_ref_meta$reference_fold) else list(source_pool = source_ref_meta)
    out$source_reference_audits <- lapply(src,scope_audit)
  }
  if (comparison) out$recommended_strategy <- "Unverified_Reference_Comparison_With_Raw_No_Automatic_Primary_Promotion"
  if (out$hard_block_reference) {
    out$recommended_strategy <- "Fix_Reference_Integrity_Before_Target_Analysis"
    out$status <- "GUARD"
  }
  if (!is.null(reference_manifest)) out$flags <- rbind(out$flags, data.frame(
    check="reference_execution_policy", severity=if (out$hard_block_reference) "GUARD" else "CAUTION",
    value=out$reference_execution_status,
    message=paste("Reference manifest:",integrity$status,
      "; quantity warnings remain unchanged; an unverified comparison is not eligible for automatic primary promotion."),
    stringsAsFactors=FALSE))
  out
}

#' @export
print.compguard_audit <- function(x, ...) {
  cat("CompGuard Pre-Flight Identifiability Audit (", as.character(utils::packageVersion("CompGuard")), ")\n", sep = "")
  cat("  Target compartment   : ", if (is.null(x$target_lineage)) "Bulk-wide (NULL)" else x$target_lineage, "\n", sep = "")
  cat("  Overall status       : ", x$status, "\n", sep = "")
  cat("  Reference status     : ", x$reference_status, "\n", sep = "")
  cat("  Target abundance     : ", x$target_abundance_status, " [", x$covariate_estimand_scope, "]\n", sep = "")
  cat("  Recommended strategy : ", x$recommended_strategy, "\n", sep = "")
  cat(sprintf("  Cohort               : n=%d (%d vs %d, n_eff=%.1f, paired=%s)\n",
              x$metrics$n_samples, x$metrics$n_neg, x$metrics$n_pos,
              x$metrics$n_eff, x$metrics$paired))
  cat(sprintf("  Estimability / Rank  : estimable_adj=%s | rank_raw=%d -> rank_adj=%d\n",
              x$metrics$estimable_adj, x$metrics$rank_raw, x$metrics$rank_adj))
  cat(sprintf("  Collinearity (cond)  : R2_cond=%.3f (VIF_cond=%.2f, R2_marg=%.3f, info=%.1f%%)\n",
              x$metrics$R2_cond, x$metrics$VIF_cond, x$metrics$R2_marginal,
              100 * x$metrics$info_retention))
  cat(sprintf("  Degrees of freedom   : df_raw=%d -> df_adj=%d (ratio=%.2f, k_cov=%d)\n",
              x$metrics$df_raw, x$metrics$df_adj, x$metrics$df_ratio, x$metrics$k_cov))
  cat("  Flags:\n")
  for (i in seq_len(nrow(x$flags))) {
    cat(sprintf("    [%-12s] %-24s: %s\n",
                x$flags$severity[i], x$flags$check[i], x$flags$value[i]))
  }
  invisible(x)
}
