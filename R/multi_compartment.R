#' Multi-Compartment Guarded GSEA Across All Major Cell Classes
#'
#' Audits and evaluates bulk RNA-seq pathway enrichment across \emph{all}
#' supplied cell compartments (e.g., \code{Epithelial}, \code{T_NK},
#' \code{B_Plasma}, \code{Myeloid}, \code{Fibroblast}, \code{Endothelial},
#' \code{Mural_Muscle}, \code{Mast}, or non-epithelial organ lineages) in a
#' single coherent call.
#'
#' To avoid the statistical pitfalls of looping single-compartment tests:
#' \enumerate{
#'   \item Bulk models (\code{Whole_Raw} and bulk-averaged covariate adjustment
#'     \code{Adj_Linear_PRNA} / \code{Adj_Linear_Pcell}) share one bulk
#'     result table rather than being reinterpreted as compartment effects.
#'   \item Each compartment's purified expression matrix (\code{Z_list[[ct]]})
#'     receives its own compartment-specific \code{\link{audit_composition}}
#'     covering target abundance, minority dilution risk, and donor-balanced
#'     reference integrity.
#'   \item Cross-compartment multiplicity is summarized by global BH adjustment
#'     (\code{padj_global}) across all tested compartment x pathway pairs.
#'   \item Potential majority-compartment leakage is heuristically flagged
#'     (\code{leakage_risk_flag}) whenever a low-abundance compartment
#'     (\code{median_share < 0.15}) exhibits significant calls sharing the sign
#'     of \code{Whole_Raw} under elevated variance shrinkage.
#' }
#'
#' @param counts Numeric matrix of raw bulk gene counts (genes x samples).
#' @param group Binary factor or character vector of group labels.
#' @param P Optional sample-by-cell-type proportion matrix, or a
#'   \code{"compguard_deconv"} object from \code{\link{import_deconvolution}}.
#' @param P_type Character scale of \code{P} (\code{"P_RNA"}, \code{"P_cell"},
#'   \code{"relative_score"}, or \code{"absolute_score"}).
#' @param deconv Optional \code{"compguard_deconv"} object.
#' @param Z_list Optional named list of compartment-specific purified expression
#'   matrices (each \code{genes x samples}).
#' @param target_lineages Optional character vector of compartments to audit.
#'   Defaults to \code{names(Z_list)} when \code{Z_list} is supplied, otherwise
#'   \code{colnames(P)}.
#' @param lineage_map Optional named character vector mapping custom names to
#'   canonical lineages.
#' @param patient Optional fixed-effect patient IDs (mutually exclusive with
#'   \code{block}).
#' @param block Optional random-effect blocking IDs for two-pass
#'   \code{duplicateCorrelation} + \code{\link{camera_gls}} / \code{fry}.
#' @param pathways Named list of gene sets.
#' @param ref_meta Optional single-cell reference metadata.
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
#' @param gsea_engine Pathway engine: \code{"fgsea"}, \code{"fry"},
#'   \code{"camera"}, or \code{"camera_gls"}.
#' @param allow_exploratory_under_guard Logical; if \code{TRUE}, evaluates even
#'   low-abundance/guarded compartments in \code{Z_list} while preserving
#'   \code{GUARD} flags for transparent benchmarking (default \code{FALSE}).
#' @param allow_unverified_reference Logical; default \code{FALSE}.
#' @param padj_cutoff Significance cutoff (default \code{0.05}).
#' @param clr_eps_grid Numeric vector of positive pseudocounts for bulk CLR
#'   sensitivity auditing (default \code{c(1e-4, 1e-3, 1e-2)}). Set \code{NULL}
#'   to skip CLR runs.
#' @param ... Additional arguments passed to \code{\link{run_guarded_gsea}}.
#'
#' @return An S3 object of class \code{"compguard_multi_result"} containing
#'   \code{bulk_result}, \code{compartment_audits}, \code{compartment_summary},
#'   \code{compartment_gsea}, and \code{params}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 250, n_samples = 20)
#' mres <- run_multi_compartment_gsea(
#'   counts = ex$counts,
#'   group = ex$group,
#'   P = ex$P_RNA,
#'   Z_list = ex$Z_list,
#'   ref_meta = ex$ref_meta,
#'   pathways = ex$pathways,
#'   gsea_engine = "fry",
#'   allow_exploratory_under_guard = TRUE
#' )
#' print(mres)
run_multi_compartment_gsea <- function(counts,
                                       group,
                                       P = NULL,
                                       P_type = c("P_RNA", "P_cell", "relative_score", "absolute_score"),
                                       deconv = NULL,
                                       Z_list = NULL,
                                       target_lineages = NULL,
                                       lineage_map = NULL,
                                       patient = NULL,
                                       block = NULL,
                                       pathways = NULL,
                                       ref_meta = NULL,
                                       gsea_engine = c("fgsea", "fry", "camera", "camera_gls"),
                                       allow_exploratory_under_guard = FALSE,
                                       allow_unverified_reference = FALSE,
                                       padj_cutoff = 0.05,
                                       clr_eps_grid = c(1e-4, 1e-3, 1e-2),
                                       source_ref_meta = NULL,
                                       reference_manifest = NULL,
                                       reference_policy = c("comparison", "strict"),
                                       ...) {
  reference_policy <- match.arg(reference_policy)
  if (inherits(P, "compguard_deconv") && is.null(deconv)) {
    deconv <- P
    P <- NULL
  }
  if (!is.null(deconv)) {
    if (!inherits(deconv, "compguard_deconv")) {
      stop("`deconv` must be a `compguard_deconv` object.", call. = FALSE)
    }
    if (is.null(P)) P <- deconv$P
    P_type <- deconv$P_type
    if (is.null(Z_list)) Z_list <- deconv$Z_list
  } else {
    P_type <- match.arg(P_type)
  }
  gsea_engine <- match.arg(gsea_engine)

  if (is.null(target_lineages)) {
    if (!is.null(Z_list) && length(Z_list) > 0L) {
      target_lineages <- names(Z_list)
    } else if (!is.null(P)) {
      target_lineages <- colnames(P)
    } else {
      stop("Supply `target_lineages`, `Z_list`, or `P`.", call. = FALSE)
    }
  }
  target_lineages <- unique(as.character(target_lineages))

  ids <- colnames(counts)
  if (!is.null(ids)) {
    group <- .validate_binary_group(group, ids)
    patient <- .align_patient_vector(patient, length(ids), ids)
    block <- .align_patient_vector(block, length(ids), ids)
    if (!is.null(P)) P <- .clean_prop_matrix(P, sample_ids = ids)
  }
  # 1. Execute bulk models (Whole_Raw + Bulk-Average Covariates) ONCE
  bulk_res <- run_guarded_gsea(
    counts = counts,
    group = group,
    P = P,
    P_type = P_type,
    target_lineage = NULL,
    lineage_map = lineage_map,
    Z_target = NULL,
    patient = patient,
    block = block,
    pathways = pathways,
    ref_meta = NULL,
    gsea_engine = gsea_engine,
    allow_exploratory_under_guard = allow_exploratory_under_guard,
    allow_unverified_reference = allow_unverified_reference,
    padj_cutoff = padj_cutoff,
    clr_eps_grid = clr_eps_grid,
    ...
  )
  raw_df <- bulk_res$gsea_all[bulk_res$gsea_all$model == "Whole_Raw", , drop = FALSE]

  # 2. Audit and evaluate each target compartment independently
  comp_audits <- list()
  comp_summary_rows <- list()
  comp_gsea_rows <- list()

  for (ct in target_lineages) {
    aud_ct <- audit_composition(
      P = P,
      group = group,
      patient = patient,
      ref_meta = ref_meta,
      target_lineage = ct,
      lineage_map = lineage_map,
      source_ref_meta = source_ref_meta,
      reference_manifest = reference_manifest,
      reference_policy = reference_policy
    )
    comp_audits[[ct]] <- aud_ct

    has_z <- !is.null(Z_list) && (ct %in% names(Z_list)) && !is.null(Z_list[[ct]])
    z_executed <- FALSE
    z_var_ratio <- NA_real_
    n_sig_ct <- 0L
    n_leak_ct <- 0L
    skip_reason <- if (!has_z) "no_Z_matrix" else "not_run"

    abundance_blocked <- identical(aud_ct$target_abundance_status, "GUARD") &&
      !isTRUE(allow_exploratory_under_guard)
    if (has_z && abundance_blocked) skip_reason <- "blocked_low_abundance_guard"
    if (has_z && !abundance_blocked) {
      # Run ONLY the target-compartment Z test via run_guarded_gsea with P = NULL
      # (bulk models already ran once above!)
      res_ct <- suppressWarnings(
        run_guarded_gsea(
          counts = counts,
          group = group,
          P = NULL,
          target_lineage = ct,
          lineage_map = lineage_map,
          Z_target = Z_list[[ct]],
          patient = patient,
          block = block,
          pathways = pathways,
          ref_meta = ref_meta,
          source_ref_meta = source_ref_meta,
          reference_manifest = reference_manifest,
          reference_policy = reference_policy,
          clr_eps_grid = NULL,
          gsea_engine = gsea_engine,
          allow_exploratory_under_guard = allow_exploratory_under_guard,
          allow_unverified_reference = allow_unverified_reference,
          padj_cutoff = padj_cutoff,
          ...
        )
      )
      z_mods <- setdiff(res_ct$models_run, "Whole_Raw")
      z_var_ratio <- res_ct$z_shrinkage_diag$median_var_ratio_z_vs_bulk
      # Enforce target_abundance GUARD from aud_ct unless exploratory allowed
      abund_blocked <- identical(aud_ct$target_abundance_status, "GUARD") &&
        !isTRUE(allow_exploratory_under_guard)
      if (length(z_mods) > 0L && !abund_blocked) {
        z_executed <- TRUE
        skip_reason <- if (identical(aud_ct$reference_execution_status,"UNVERIFIED_REFERENCE_COMPARISON"))
          "UNVERIFIED_REFERENCE_COMPARISON" else "OK"
        z_df <- res_ct$gsea_all[res_ct$gsea_all$model == z_mods[1L], , drop = FALSE]
        m_df <- merge(
          z_df,
          raw_df[, c("pathway", "stat", "padj")],
          by = "pathway",
          suffixes = c("", "_Whole_Raw"),
          all.x = TRUE
        )
        m_df$compartment <- ct
        m_df$target_median_share <- aud_ct$metrics$target_median_share
        m_df$target_abundance_status <- aud_ct$target_abundance_status
        m_df$reference_status <- aud_ct$reference_status
        m_df$z_var_ratio <- z_var_ratio

        sig_ct <- !is.na(m_df$padj) & m_df$padj < padj_cutoff
        sig_raw <- !is.na(m_df$padj_Whole_Raw) & m_df$padj_Whole_Raw < padj_cutoff
        same_sgn <- !is.na(m_df$stat) & !is.na(m_df$stat_Whole_Raw) &
          sign(m_df$stat) == sign(m_df$stat_Whole_Raw)
        low_abund <- is.finite(aud_ct$metrics$target_median_share) &&
          aud_ct$metrics$target_median_share < 0.15
        m_df$leakage_risk_flag <- low_abund & sig_ct & sig_raw & same_sgn &
          (isTRUE(z_var_ratio < 0.50) || isTRUE(aud_ct$metrics$target_median_share < 0.05))

        n_sig_ct <- sum(sig_ct)
        n_leak_ct <- sum(m_df$leakage_risk_flag, na.rm = TRUE)
        comp_gsea_rows[[ct]] <- m_df
      } else if (abund_blocked) {
        skip_reason <- "blocked_low_abundance_guard"
      } else {
        skip_reason <- res_ct$model_diagnostics$status_reason[nrow(res_ct$model_diagnostics)]
      }
    }

    comp_summary_rows[[ct]] <- data.frame(
      compartment = ct,
      audit_status = aud_ct$status,
      reference_status = aud_ct$reference_status,
      reference_execution_status = aud_ct$reference_execution_status,
      reference_integrity_status = aud_ct$reference_integrity$status,
      target_abundance_status = aud_ct$target_abundance_status,
      covariate_estimand_scope = aud_ct$covariate_estimand_scope,
      target_median_share = aud_ct$metrics$target_median_share,
      n_ref_target = aud_ct$metrics$n_ref_target,
      n_ref_active_donors = aud_ct$metrics$n_ref_active_target_donors,
      z_executed = z_executed,
      z_status = skip_reason,
      z_var_ratio = z_var_ratio,
      n_sig_local = as.integer(n_sig_ct),
      n_leakage_flagged = as.integer(n_leak_ct),
      stringsAsFactors = FALSE
    )
  }

  comp_summary <- do.call(rbind, comp_summary_rows)
  rownames(comp_summary) <- NULL

  comp_gsea <- if (length(comp_gsea_rows) > 0L) {
    out_g <- do.call(rbind, comp_gsea_rows)
    rownames(out_g) <- NULL
    # Cross-compartment global BH multiplicity control
    out_g$padj_global <- stats::p.adjust(out_g$pval, method = "BH")
    out_g
  } else {
    data.frame()
  }

  if (nrow(comp_gsea) > 0L) {
    glob_counts <- tapply(
      !is.na(comp_gsea$padj_global) & comp_gsea$padj_global < padj_cutoff,
      comp_gsea$compartment,
      sum
    )
    comp_summary$n_sig_global <- as.integer(ifelse(
      comp_summary$compartment %in% names(glob_counts),
      glob_counts[comp_summary$compartment],
      0L
    ))
  } else {
    comp_summary$n_sig_global <- 0L
  }

  structure(
    list(
      bulk_result = bulk_res,
      compartment_audits = comp_audits,
      compartment_summary = comp_summary,
      compartment_gsea = comp_gsea,
      gsea_engine = bulk_res$gsea_engine,
      calibration_status = bulk_res$calibration_status,
      params = list(
        target_lineages = target_lineages,
        P_type = P_type,
        gsea_engine = bulk_res$gsea_engine,
        padj_cutoff = padj_cutoff,
        allow_exploratory_under_guard = allow_exploratory_under_guard
      )
    ),
    class = "compguard_multi_result"
  )
}

#' @export
print.compguard_multi_result <- function(x, ...) {
  cat("CompGuard Multi-Compartment Guarded GSEA Result (", as.character(utils::packageVersion("CompGuard")), ")\n", sep = "")
  cat("  Bulk default model : ", x$bulk_result$primary_model,
      " [", x$bulk_result$primary_status, "]\n", sep = "")
  cat("  GSEA engine        : ", x$gsea_engine, " [", .compguard_engine_label(x$gsea_engine), "]\n", sep = "")
  cat("  Compartments       : ", nrow(x$compartment_summary), "\n\n", sep = "")
  disp <- x$compartment_summary[, c(
    "compartment", "target_abundance_status", "reference_status",
    "target_median_share", "z_executed", "n_sig_local", "n_sig_global", "n_leakage_flagged"
  ), drop = FALSE]
  disp$target_median_share <- round(disp$target_median_share, 3)
  print(disp, row.names = FALSE)
  invisible(x)
}
