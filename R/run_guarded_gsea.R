#' Run Pan-Compartment Composition-Guarded Multi-Model GSEA
#'
#' Executes a standardized \code{limma-voom} pathway enrichment pipeline
#' combining pre-flight identifiability auditing (\code{\link{audit_composition}}),
#' unadjusted bulk (\code{Whole_Raw}), linear composition-adjusted models,
#' optional pan-epithelial prior rescaling sensitivity
#' (\code{apply_rna_prior = TRUE}), CLR pseudocount-sensitivity auditing, and
#' optional direct deconvolved target-compartment expression testing
#' (\code{Z_target} or legacy alias \code{Z_epi}) for \emph{any} target cell
#' compartment.
#'
#' Version 1.0.0 adds: (i) full \code{target_lineage} and \code{lineage_map}
#' propagation into \code{audit_composition()}, (ii) repeated-measures random
#' blocking (\code{block}) using two-pass \code{voom} +
#' \code{\link[limma]{duplicateCorrelation}} paired with native
#' \code{\link{camera_gls}} and \code{limma::fry}, (iii) deconvolution-agnostic
#' \code{\link{import_deconvolution}} input (\code{deconv}), (iv) typed
#' enrichment statistics (\code{stat}, \code{stat_type} = \code{"NES"} vs
#' \code{"signed_z"}) rather than fabricated NES values for \code{fry}/\code{camera},
#' (v) library-normalized CPM filtering and cross-sample variance-shrinkage
#' diagnostics on \code{Z_target}, and (vi) optional one-call cross-engine
#' corroboration (\code{corroborate_engines}).
#'
#' @param counts Numeric matrix of raw bulk gene counts (rows = genes,
#'   columns = samples).
#' @param group Binary factor or character vector of group labels.
#' @param P Optional sample-by-cell-type proportion matrix, or a
#'   \code{"compguard_deconv"} object.
#' @param P_type Character string specifying whether \code{P} represents
#'   \code{"P_RNA"} (default), \code{"P_cell"}, \code{"relative_score"}, or
#'   \code{"absolute_score"}. Automatically inferred when \code{deconv} is
#'   supplied.
#' @param deconv Optional \code{"compguard_deconv"} object from
#'   \code{\link{import_deconvolution}}. If provided, populates \code{P},
#'   \code{P_type}, and (if \code{Z_target} is \code{NULL}) extracts the
#'   matching target compartment from \code{deconv$Z_list}.
#' @param target_lineage Character string naming the target cell compartment
#'   (default \code{"Epithelial"}; accepts any lineage such as \code{"T_NK"},
#'   \code{"Myeloid"}, \code{"Fibroblast"}, \code{"Malignant_CNS"},
#'   \code{"Melanocytic"}, \code{"Hematopoietic_Blast"}).
#' @param lineage_map Optional named character vector mapping custom column/type
#'   labels to canonical lineages.
#' @param apply_rna_prior Logical; when \code{P_type = "P_cell"}, whether to
#'   run an optional sensitivity model rescaling \code{P_cell} via
#'   \code{\link{rescale_to_rna_frac}} (default \code{FALSE}).
#' @param Z_target Optional numeric matrix of deconvolved target-compartment
#'   expression (rows = genes, columns = samples).
#' @param Z_epi Backward-compatible alias for \code{Z_target} when
#'   \code{target_lineage == "Epithelial"}.
#' @param patient Optional vector of patient/donor IDs for fixed-effect paired
#'   modeling (\code{~ patient + group}). Mutually exclusive with \code{block}.
#' @param block Optional vector of patient/donor IDs for random-effect
#'   repeated-measures correlation modeling via two-pass
#'   \code{limma::duplicateCorrelation()} + \code{\link{camera_gls}} /
#'   \code{limma::fry}. Mutually exclusive with \code{patient}.
#' @param pathways Named list of gene sets. If \code{NULL}, Hallmark gene sets
#'   are loaded from \pkg{msigdbr}.
#' @param ref_meta Optional single-cell reference metadata passed to
#'   \code{\link{audit_composition}}.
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
#' @param clr_eps_grid Numeric vector of positive pseudocounts for CLR
#'   sensitivity auditing (default \code{c(1e-4, 1e-3, 1e-2)}). Set \code{NULL}
#'   to skip CLR runs.
#' @param allow_exploratory_under_guard Logical; default \code{FALSE}.
#' @param allow_unverified_reference Logical; default \code{FALSE}.
#' @param gsea_engine Character string specifying the primary pathway engine:
#'   \code{"fgsea"} (default), \code{"fry"}, \code{"camera"}, or
#'   \code{"camera_gls"}. When \code{gsea_engine = "camera"} and \code{block}
#'   is supplied, automatically upgrades to \code{"camera_gls"}.
#' @param corroborate_engines Optional character vector of additional engines
#'   (subset of \code{c("fgsea", "fry", "camera", "camera_gls")}) to run in
#'   sequence on the default comparator for cross-engine sensitivity
#'   comparison (default \code{NULL}).
#' @param padj_cutoff Adjusted p-value threshold (default \code{0.05}).
#' @param min_count Minimum count threshold for bulk gene filtering (default
#'   \code{10}).
#' @param min_cpm Minimum library-normalized CPM threshold used when filtering
#'   deconvolved \code{Z_target} matrices so low-abundance compartments are not
#'   stripped by raw-count cutoffs (default \code{1.0}).
#' @param min_prop Minimum proportion of samples meeting expression filter
#'   (default \code{0.10}, capped at half the cohort size).
#' @param min_size Minimum gene-set size (default \code{15L}).
#' @param max_size Maximum gene-set size (default \code{500L}).
#' @param n_perm_simple Number of simple permutations for \code{fgseaMultilevel}
#'   (default \code{10000L}).
#' @param nproc Number of worker threads for \code{fgseaMultilevel} (default
#'   \code{1L}).
#' @param seed Integer random seed (default \code{42L}).
#' @param ... Additional threshold arguments forwarded to
#'   \code{\link{audit_composition}}.
#'
#' @return An S3 object of class \code{"compguard_result"}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 250, n_samples = 20)
#' res <- run_guarded_gsea(
#'   counts = ex$counts,
#'   group = ex$group,
#'   P = ex$P_RNA,
#'   P_type = "P_RNA",
#'   target_lineage = "Epithelial",
#'   Z_target = ex$Z_list$Epithelial,
#'   ref_meta = ex$ref_meta,
#'   pathways = ex$pathways,
#'   n_perm_simple = 1000L
#' )
#' print(res)
run_guarded_gsea <- function(counts,
                             group,
                             P = NULL,
                             P_type = c("P_RNA", "P_cell", "relative_score", "absolute_score"),
                             deconv = NULL,
                             target_lineage = "Epithelial",
                             lineage_map = NULL,
                             apply_rna_prior = FALSE,
                             Z_target = NULL,
                             Z_epi = NULL,
                             patient = NULL,
                             block = NULL,
                             pathways = NULL,
                             ref_meta = NULL,
                             clr_eps_grid = c(1e-4, 1e-3, 1e-2),
                             allow_exploratory_under_guard = FALSE,
                             allow_unverified_reference = FALSE,
                             gsea_engine = c("fgsea", "fry", "camera", "camera_gls"),
                             corroborate_engines = NULL,
                             padj_cutoff = 0.05,
                             min_count = 10,
                             min_cpm = 1.0,
                             min_prop = 0.10,
                             min_size = 15L,
                             max_size = 500L,
                             n_perm_simple = 10000L,
                             nproc = 1L,
                             seed = 42L,
                             source_ref_meta = NULL,
                             reference_manifest = NULL,
                             reference_policy = c("comparison", "strict"),
                             ...) {
  reference_policy <- match.arg(reference_policy)
  if (!is.null(patient) && !is.null(block)) {
    stop("`patient` (fixed effect) and `block` (random duplicateCorrelation effect) are mutually exclusive; supply at most one.",
         call. = FALSE)
  }

  # Harmonize deconv input if provided
  if (inherits(P, "compguard_deconv") && is.null(deconv)) {
    deconv <- P
    P <- NULL
  }
  if (!is.null(deconv)) {
    if (!inherits(deconv, "compguard_deconv")) {
      stop("`deconv` must be a `compguard_deconv` object from import_deconvolution().", call. = FALSE)
    }
    if (is.null(P)) P <- deconv$P
    P_type <- deconv$P_type
    if (is.null(Z_target) && is.null(Z_epi) && !is.null(deconv$Z_list) &&
        !is.null(target_lineage) && target_lineage %in% names(deconv$Z_list)) {
      Z_target <- deconv$Z_list[[target_lineage]]
    }
  } else {
    P_type <- match.arg(P_type)
  }

  # Resolve Z_target vs legacy alias Z_epi
  using_legacy_epi_name <- FALSE
  if (is.null(Z_target) && !is.null(Z_epi)) {
    Z_target <- Z_epi
    using_legacy_epi_name <- identical(target_lineage, "Epithelial")
  }
  z_model_name <- if (using_legacy_epi_name || identical(target_lineage, "Epithelial")) {
    "BP_Z_epi_Direct"
  } else if (!is.null(target_lineage) && nzchar(target_lineage)) {
    paste0("Deconv_Z_", make.names(target_lineage))
  } else {
    "Deconv_Z_Target"
  }

  gsea_engine <- match.arg(gsea_engine)
  if (gsea_engine == "camera" && !is.null(block)) {
    gsea_engine <- "camera_gls"
  }
  engine_cal_status <- function(eng) {
    switch(
      eng,
      fgsea = "UNWEIGHTED_PERMUTATION_UNCALIBRATED",
      fry = "SELF_CONTAINED_ROTATION_CALIBRATED",
      camera = "COMPETITIVE_VIF_CALIBRATED",
      camera_gls = "COMPETITIVE_GLS_WHITENED_VIF_CALIBRATED"
    )
  }
  calibration_status <- engine_cal_status(gsea_engine)
  stat_type <- if (gsea_engine == "fgsea") "NES" else "signed_z"

  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) || !is.numeric(counts)) {
    stop("`counts` must be a numeric matrix of raw gene counts.", call. = FALSE)
  }
  if (is.null(rownames(counts))) {
    stop("`counts` must have gene names as rownames.", call. = FALSE)
  }
  if (is.null(colnames(counts))) {
    colnames(counts) <- paste0("S", seq_len(ncol(counts)))
  }
  sample_ids <- colnames(counts)

  g <- .validate_binary_group(group, sample_ids = sample_ids)
  names(g) <- sample_ids
  if (ncol(counts) != length(g)) {
    stop("ncol(counts) must equal length(group).", call. = FALSE)
  }
  pt <- .align_patient_vector(patient, n_samples = ncol(counts), sample_ids = sample_ids)
  blk <- .align_patient_vector(block, n_samples = ncol(counts), sample_ids = sample_ids)

  if (is.null(pathways)) {
    if (!requireNamespace("msigdbr", quietly = TRUE)) {
      stop("`pathways` is NULL and package `msigdbr` is not installed.", call. = FALSE)
    }
    h_df <- tryCatch(
      msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
      error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H")
    )
    pathways <- split(h_df$gene_symbol, h_df$gs_name)
  }
  if (!is.list(pathways) || is.null(names(pathways))) {
    stop("`pathways` must be a named list of character vectors.", call. = FALSE)
  }

  # Align P and propagate target_lineage + lineage_map into audit_composition()
  P_aligned <- NULL
  if (!is.null(P)) {
    P_aligned <- .clean_prop_matrix(P, sample_ids = sample_ids, allow_negative = FALSE)
  }
  audit_obj <- audit_composition(
    P = P_aligned,
    group = g,
    patient = pt,
    ref_meta = ref_meta,
    target_lineage = target_lineage,
    lineage_map = lineage_map,
    source_ref_meta = source_ref_meta,
    reference_manifest = reference_manifest,
    reference_policy = reference_policy,
    ...
  )
  ref_status <- audit_obj$reference_status

  # Align Z_target
  Z_aligned <- NULL
  z_shrinkage_diag <- list(
    evaluated = FALSE,
    median_var_ratio_z_vs_bulk = NA_real_,
    high_shrinkage_flag = FALSE
  )
  if (!is.null(Z_target)) {
    if (is.data.frame(Z_target)) Z_target <- as.matrix(Z_target)
    if (!is.matrix(Z_target) || !is.numeric(Z_target)) {
      stop("`Z_target` / `Z_epi` must be a numeric matrix.", call. = FALSE)
    }
    if (!is.null(colnames(Z_target))) {
      .check_ids(colnames(Z_target), "Z_target")
      miss_z <- setdiff(sample_ids, colnames(Z_target))
      if (length(miss_z) > 0L) {
        stop("`Z_target` is missing samples: ", paste(utils::head(miss_z, 5L), collapse = ", "),
             call. = FALSE)
      }
      Z_aligned <- Z_target[, sample_ids, drop = FALSE]
    } else {
      if (ncol(Z_target) != ncol(counts)) {
        stop("ncol(Z_target) must equal ncol(counts).", call. = FALSE)
      }
      warning("`Z_target` has no colnames; aligning columns to `counts` by position.", call. = FALSE)
      Z_aligned <- Z_target
      colnames(Z_aligned) <- sample_ids
    }
    # Cross-sample variance-shrinkage diagnostic (CPM log2 variance of Z vs bulk)
    common_g <- intersect(rownames(counts), rownames(Z_aligned))
    if (length(common_g) >= 20L) {
      bulk_lcpm <- edgeR::cpm(pmax(counts[common_g, , drop = FALSE], 0), log = TRUE, prior.count = 1)
      z_lcpm <- edgeR::cpm(pmax(Z_aligned[common_g, , drop = FALSE], 0), log = TRUE, prior.count = 1)
      vb <- apply(bulk_lcpm, 1L, stats::var)
      vz <- apply(z_lcpm, 1L, stats::var)
      ok_v <- is.finite(vb) & vb > 1e-4 & is.finite(vz)
      if (any(ok_v)) {
        med_vr <- stats::median(vz[ok_v] / vb[ok_v])
        z_shrinkage_diag <- list(
          evaluated = TRUE,
          median_var_ratio_z_vs_bulk = med_vr,
          high_shrinkage_flag = isTRUE(med_vr < 0.20)
        )
      }
    }
  }

  model_diag_rows <- list()
  record_diag <- function(model_name, executed, reason, des_info = NULL, block_cor = NA_real_) {
    model_diag_rows[[length(model_diag_rows) + 1L]] <<- data.frame(
      model = model_name,
      executed = executed,
      status_reason = reason,
      contrast_name = if (!is.null(des_info)) des_info$coef_name else NA_character_,
      rank = if (!is.null(des_info)) des_info$rank_adj else NA_integer_,
      df_adj = if (!is.null(des_info)) des_info$df_adj else NA_integer_,
      estimable = if (!is.null(des_info)) des_info$estimable_adj else NA,
      R2_cond = if (!is.null(des_info)) des_info$R2_cond else NA_real_,
      block_cor = block_cor,
      stringsAsFactors = FALSE
    )
  }

  # Helper: limma-voom moderated t-stat with optional two-pass duplicateCorrelation for block
  run_voom_t <- function(mat, P_cov = NULL, transform = "linear", clr_eps = 1e-4, is_z = FALSE) {
    mat <- pmax(mat, 0)
    min_samp <- min(max(5L, ceiling(min_prop * ncol(mat))), max(2L, floor(ncol(mat) / 2L)))
    if (isTRUE(is_z)) {
      # Library-normalized CPM filter protects low-abundance compartments from raw-count wiping
      lib_sz <- colSums(mat)
      if (all(lib_sz > 0)) {
        cpm_mat <- edgeR::cpm(mat)
        keep <- rowSums(cpm_mat >= min_cpm) >= min_samp
      } else {
        keep <- rowSums(mat > 0) >= min_samp
      }
    } else {
      keep <- rowSums(mat >= min_count) >= min_samp
    }
    mat <- mat[keep, , drop = FALSE]
    if (nrow(mat) < 20L) {
      return(list(t_vec = NULL, des_info = NULL, block_cor = NA_real_,
                  reason = "fewer_than_20_expressed_genes"))
    }
    des_info <- .build_design(g, P = P_cov, patient = pt,
                              transform = transform, clr_eps = clr_eps)
    if (!isTRUE(des_info$estimable_adj) || des_info$df_adj <= 0L) {
      return(list(t_vec = NULL, des_info = des_info, block_cor = NA_real_,
                  reason = if (!isTRUE(des_info$estimable_adj)) "contrast_non_estimable" else "zero_residual_df"))
    }
    design <- des_info$design
    dge <- edgeR::DGEList(counts = mat)
    dge <- edgeR::calcNormFactors(dge)
    v <- limma::voom(dge, design, plot = FALSE)

    blk_cor <- NA_real_
    if (!is.null(blk) && length(unique(blk)) < length(blk)) {
      # Standard limma two-pass voom -> duplicateCorrelation -> voom(block, cor) -> duplicateCorrelation
      dc1 <- suppressWarnings(limma::duplicateCorrelation(v, design, block = blk))
      cor1 <- dc1$consensus.correlation
      if (is.finite(cor1) && cor1 > 0) {
        cor1 <- min(cor1, 0.99)
        v <- limma::voom(dge, design, plot = FALSE, block = blk, correlation = cor1)
        dc2 <- suppressWarnings(limma::duplicateCorrelation(v, design, block = blk))
        blk_cor <- if (is.finite(dc2$consensus.correlation) && dc2$consensus.correlation > 0) {
          min(dc2$consensus.correlation, 0.99)
        } else {
          cor1
        }
        fit <- limma::eBayes(limma::lmFit(v, design, block = blk, correlation = blk_cor))
      } else {
        blk_cor <- 0
        fit <- limma::eBayes(limma::lmFit(v, design))
      }
    } else {
      fit <- limma::eBayes(limma::lmFit(v, design))
    }
    tt <- limma::topTable(fit, coef = des_info$coef_idx, number = Inf, sort.by = "none")
    list(t_vec = stats::setNames(tt$t, rownames(tt)), v = v,
         des_info = des_info, block_cor = blk_cor, reason = "OK")
  }

  # Helper: execute specified pathway engine cleanly with typed stat + stat_type
  run_engine_det <- function(res_t, eng = gsea_engine) {
    if (eng == "fgsea") {
      r <- sort(res_t$t_vec[is.finite(res_t$t_vec)], decreasing = TRUE)
      set.seed(seed)
      fg <- suppressWarnings(
        fgsea::fgseaMultilevel(
          pathways = pathways,
          stats = r,
          minSize = as.integer(min_size),
          maxSize = as.integer(max_size),
          eps = 0,
          nPermSimple = as.integer(n_perm_simple),
          nproc = as.integer(nproc)
        )
      )
      out <- as.data.frame(fg[, c("pathway", "pval", "padj", "NES", "size")])
      out$stat <- out$NES
      out$stat_type <- "NES"
      return(out)
    }

    idx <- limma::ids2indices(pathways, rownames(res_t$v))
    lens <- vapply(idx, length, integer(1))
    idx <- idx[lens >= as.integer(min_size) & lens <= as.integer(max_size)]
    if (length(idx) == 0L) {
      stop("No pathways pass min_size/max_size gene overlap filtering.", call. = FALSE)
    }
    use_blk <- !is.null(blk) && is.finite(res_t$block_cor) && res_t$block_cor > 0
    if (eng == "fry") {
      fr <- if (use_blk) {
        limma::fry(res_t$v, index = idx, design = res_t$des_info$design,
                   contrast = res_t$des_info$coef_idx,
                   block = blk, correlation = res_t$block_cor)
      } else {
        limma::fry(res_t$v, index = idx, design = res_t$des_info$design,
                   contrast = res_t$des_info$coef_idx)
      }
      sz <- .signed_z_from_p(fr$PValue, fr$Direction)
      return(data.frame(
        pathway = rownames(fr),
        pval = fr$PValue,
        padj = fr$FDR,
        NES = sz,
        stat = sz,
        stat_type = "signed_z",
        size = as.integer(fr$NGenes),
        stringsAsFactors = FALSE
      ))
    }

    cam <- if (eng == "camera_gls" || use_blk) {
      camera_gls(res_t$v, index = idx, design = res_t$des_info$design,
                 contrast = res_t$des_info$coef_idx,
                 block = if (use_blk) blk else NULL,
                 correlation = if (use_blk) res_t$block_cor else NULL)
    } else {
      limma::camera(res_t$v, index = idx, design = res_t$des_info$design,
                    contrast = res_t$des_info$coef_idx, inter.gene.cor = NA)
    }
    sz <- .signed_z_from_p(cam$PValue, cam$Direction)
    data.frame(
      pathway = rownames(cam),
      pval = cam$PValue,
      padj = cam$FDR,
      NES = sz,
      stat = sz,
      stat_type = "signed_z",
      size = as.integer(cam$NGenes),
      stringsAsFactors = FALSE
    )
  }

  de_stats <- list()
  voom_cache <- list()
  gsea_list <- list()

  run_one <- function(model_name, mat, P_cov = NULL, transform = "linear",
                      clr_eps = 1e-4, is_z = FALSE) {
    res_t <- run_voom_t(mat, P_cov = P_cov, transform = transform,
                        clr_eps = clr_eps, is_z = is_z)
    if (is.null(res_t$t_vec)) {
      warning("Blocked model `", model_name, "` (", res_t$reason, ").", call. = FALSE)
      record_diag(model_name, FALSE, res_t$reason, res_t$des_info, res_t$block_cor)
      return(invisible(NULL))
    }
    de_stats[[model_name]] <<- res_t$t_vec
    voom_cache[[model_name]] <<- res_t
    df <- run_engine_det(res_t, eng = gsea_engine)
    df$model <- model_name
    gsea_list[[model_name]] <<- df
    record_diag(model_name, TRUE, "OK", res_t$des_info, res_t$block_cor)
    invisible(NULL)
  }

  cov_flag_names <- c("base_estimability", "contrast_estimability", "collinearity",
                      "degrees_of_freedom", "state_columns",
                      "intra_epithelial_split", "target_compartment_split")
  cov_flags <- audit_obj$flags[audit_obj$flags$check %in% cov_flag_names, , drop = FALSE]
  cov_guarded <- any(cov_flags$severity == "GUARD")

  # 1. Always run Whole_Raw
  run_one("Whole_Raw", counts, P_cov = NULL, is_z = FALSE)
  if (!("Whole_Raw" %in% names(gsea_list))) {
    stop("Base model `Whole_Raw` could not be estimated (non-estimable contrast, zero df, or <20 genes).",
         call. = FALSE)
  }

  # 2. Composition-adjusted models
  if (!is.null(P_aligned)) {
    lin_name <- if (P_type == "P_cell") "Adj_Linear_Pcell" else "Adj_Linear_PRNA"
    if (audit_obj$hard_block_covariate) {
      warning("Hard-blocked covariate adjustment (`", lin_name, "`) due to non-estimable contrast or zero residual df.",
              call. = FALSE)
      record_diag(lin_name, FALSE, "hard_blocked_by_audit")
    } else if (cov_guarded && !isTRUE(allow_exploratory_under_guard)) {
      warning("Skipped covariate adjustment (`", lin_name, "`) under audit GUARD status. Set `allow_exploratory_under_guard = TRUE` to run as exploratory sensitivity.",
              call. = FALSE)
      record_diag(lin_name, FALSE, "skipped_under_guard")
    } else {
      run_one(lin_name, counts, P_cov = P_aligned, transform = "linear", is_z = FALSE)
      if (P_type == "P_cell" && isTRUE(apply_rna_prior)) {
        P_rna_hat <- rescale_to_rna_frac(P_aligned, lineage_map = lineage_map)
        run_one("Adj_Linear_PRNA_hat", counts, P_cov = P_rna_hat, transform = "linear", is_z = FALSE)
      }
      if (!is.null(clr_eps_grid) && length(clr_eps_grid) > 0L) {
        for (ep in clr_eps_grid) {
          lbl <- paste0("Adj_CLR_eps", format(ep, scientific = TRUE))
          run_one(lbl, counts, P_cov = P_aligned, transform = "clr", clr_eps = ep, is_z = FALSE)
        }
      }
    }
  }

  # 3. Direct deconvolved target-compartment expression
  if (!is.null(Z_aligned)) {
    comparison_reference <- identical(audit_obj$reference_execution_status, "UNVERIFIED_REFERENCE_COMPARISON")
    if (isTRUE(audit_obj$hard_block_reference)) {
      record_diag(z_model_name, FALSE, "blocked_reference_integrity")
    } else if (ref_status == "GUARD" && !comparison_reference && !isTRUE(allow_exploratory_under_guard)) {
      warning("Skipped `", z_model_name, "` because single-cell reference audit returned GUARD (mixed platform, sparse target cells, or unbalanced donors).",
              call. = FALSE)
      record_diag(z_model_name, FALSE, "blocked_reference_guard")
    } else if (identical(audit_obj$target_abundance_status, "GUARD") && !isTRUE(allow_exploratory_under_guard)) {
      warning("Skipped `", z_model_name, "` due to the target-abundance GUARD (median share <5% or >30% of samples below 2%). Set `allow_exploratory_under_guard = TRUE` to inspect with shrinkage/leakage audit.",
              call. = FALSE)
      record_diag(z_model_name, FALSE, "blocked_low_abundance_guard")
    } else {
      run_one(z_model_name, Z_aligned, P_cov = NULL, is_z = TRUE)
      if (comparison_reference && z_model_name %in% names(gsea_list)) {
        model_diag_rows[[length(model_diag_rows)]]$status_reason <- "UNVERIFIED_REFERENCE_COMPARISON"
      }
    }
  }

  gsea_all <- do.call(rbind, gsea_list)
  rownames(gsea_all) <- NULL
  gsea_all$reference_reporting_role <- ifelse(gsea_all$model == z_model_name,
    if (identical(audit_obj$reference_execution_status,"UNVERIFIED_REFERENCE_COMPARISON"))
      "UNVERIFIED_REFERENCE_COMPARISON" else if (ref_status == "PASS")
      "REFERENCE_METADATA_CHECKS_PASSED" else "REFERENCE_NOT_FULLY_ASSESSED", "BULK_MODEL")
  model_diagnostics <- do.call(rbind, model_diag_rows)
  rownames(model_diagnostics) <- NULL

  # CLR pseudocount stability audit
  clr_models <- grep("^Adj_CLR_eps", names(gsea_list), value = TRUE)
  raw_df <- gsea_list[["Whole_Raw"]]
  clr_stability <- data.frame(
    pathway = raw_df$pathway,
    clr_nes_min = NA_real_,
    clr_nes_max = NA_real_,
    clr_nes_range = NA_real_,
    clr_sig_n = NA_integer_,
    clr_eps_unstable = FALSE,
    stringsAsFactors = FALSE
  )
  if (length(clr_models) >= 2L) {
    clr_sub <- gsea_all[gsea_all$model %in% clr_models, , drop = FALSE]
    for (i in seq_len(nrow(clr_stability))) {
      pw <- clr_stability$pathway[i]
      rows_pw <- clr_sub[clr_sub$pathway == pw, , drop = FALSE]
      st_vals <- rows_pw$stat[is.finite(rows_pw$stat)]
      sig_vals <- !is.na(rows_pw$padj) & rows_pw$padj < padj_cutoff
      if (length(st_vals) > 0L) {
        clr_stability$clr_nes_min[i] <- min(st_vals)
        clr_stability$clr_nes_max[i] <- max(st_vals)
        clr_stability$clr_nes_range[i] <- max(st_vals) - min(st_vals)
        clr_stability$clr_sig_n[i] <- sum(sig_vals)
        sig_flip <- any(sig_vals) && !all(sig_vals)
        sign_flip <- length(unique(sign(st_vals[st_vals != 0]))) > 1L && any(sig_vals)
        clr_stability$clr_eps_unstable[i] <- isTRUE(sig_flip || sign_flip)
      }
    }
  }

  # Primary comparator selection via shared canonical router
  sel <- select_primary_strategy(
    audit = audit_obj,
    available_models = names(gsea_list),
    allow_exploratory_under_guard = allow_exploratory_under_guard,
    allow_unverified_reference = allow_unverified_reference
  )
  primary_model <- sel$primary_model
  primary_status <- sel$primary_status
  selection_reason <- sel$selection_reason

  prim_df <- gsea_list[[primary_model]]
  pw_sum <- merge(
    raw_df[, c("pathway", "size", "NES", "stat", "padj")],
    prim_df[, c("pathway", "NES", "stat", "padj")],
    by = "pathway",
    suffixes = c("_Raw", "_Primary"),
    all = TRUE
  )
  pw_sum <- merge(pw_sum, clr_stability, by = "pathway", all.x = TRUE)

  raw_sig <- !is.na(pw_sum$padj_Raw) & pw_sum$padj_Raw < padj_cutoff
  adj_sig <- !is.na(pw_sum$padj_Primary) & pw_sum$padj_Primary < padj_cutoff
  same_sign <- !is.na(pw_sum$stat_Raw) & !is.na(pw_sum$stat_Primary) &
    sign(pw_sum$stat_Raw) == sign(pw_sum$stat_Primary)

  tier <- rep("Not_significant", nrow(pw_sum))
  if (primary_model == "Whole_Raw") {
    tier[raw_sig] <- "Single_model"
  } else {
    tier[raw_sig & adj_sig & same_sign] <- "Concordant"
    tier[!raw_sig & adj_sig] <- "Adjusted_only"
    tier[raw_sig & !adj_sig] <- "Raw_only"
    tier[raw_sig & adj_sig & !same_sign] <- "Direction_conflict"
  }

  pw_sum$tier <- factor(
    tier,
    levels = c("Concordant", "Adjusted_only", "Raw_only",
               "Direction_conflict", "Single_model", "Not_significant")
  )
  pw_sum$stat_type <- stat_type
  pw_sum$transform_sensitive <- !is.na(pw_sum$clr_eps_unstable) & pw_sum$clr_eps_unstable
  pw_sum$concordant_and_stable <- (pw_sum$tier == "Concordant") & !pw_sum$transform_sensitive
  pw_sum$reference_status <- ref_status
  pw_sum$delta_stat <- pw_sum$stat_Primary - pw_sum$stat_Raw
  pw_sum$delta_NES <- if (stat_type == "NES") pw_sum$delta_stat else NA_real_
  pw_sum <- pw_sum[order(pw_sum$tier, -abs(pw_sum$stat_Primary)), , drop = FALSE]
  rownames(pw_sum) <- NULL

  # Optional multi-engine corroboration (e.g., fgsea + fry + camera_gls)
  corroboration <- NULL
  if (!is.null(corroborate_engines) && length(corroborate_engines) > 0L) {
    c_engs <- setdiff(unique(as.character(corroborate_engines)), gsea_engine)
    c_engs <- intersect(c_engs, c("fgsea", "fry", "camera", "camera_gls"))
    if (length(c_engs) > 0L && primary_model %in% names(voom_cache)) {
      cor_rows <- list()
      for (ce in c_engs) {
        ce_eff <- if (ce == "camera" && !is.null(blk)) "camera_gls" else ce
        df_ce <- run_engine_det(voom_cache[[primary_model]], eng = ce_eff)
        df_ce$engine <- ce_eff
        df_ce$calibration_status <- engine_cal_status(ce_eff)
        df_ce$model <- primary_model
        cor_rows[[ce_eff]] <- df_ce
      }
      corroboration <- do.call(rbind, cor_rows)
      rownames(corroboration) <- NULL
    }
  }

  structure(
    list(
      audit = audit_obj,
      target_lineage = target_lineage,
      primary_model = primary_model,
      primary_status = primary_status,
      selection_reason = selection_reason,
      reference_status = ref_status,
      gsea_engine = gsea_engine,
      calibration_status = calibration_status,
      stat_type = stat_type,
      z_shrinkage_diag = z_shrinkage_diag,
      models_run = names(gsea_list),
      model_diagnostics = model_diagnostics,
      pathway_summary = pw_sum,
      gsea_all = gsea_all,
      corroboration = corroboration,
      clr_stability = clr_stability,
      de_stats = de_stats,
      params = list(
        target_lineage = target_lineage,
        P_type = P_type,
        apply_rna_prior = apply_rna_prior,
        allow_exploratory_under_guard = allow_exploratory_under_guard,
        allow_unverified_reference = allow_unverified_reference,
        reference_policy = reference_policy,
        reference_manifest_present = !is.null(reference_manifest),
        gsea_engine = gsea_engine,
        block_used = !is.null(blk),
        padj_cutoff = padj_cutoff,
        min_count = min_count,
        min_cpm = min_cpm,
        min_size = min_size,
        max_size = max_size,
        clr_eps_grid = clr_eps_grid,
        seed = seed
      )
    ),
    class = "compguard_result"
  )
}

#' @export
print.compguard_result <- function(x, ...) {
  cat("CompGuard Guarded GSEA Result (", as.character(utils::packageVersion("CompGuard")), ")\n", sep = "")
  cat("  Target lineage   : ", if (is.null(x$target_lineage)) "Bulk-wide" else x$target_lineage, "\n", sep = "")
  cat("  Models executed  : ", paste(x$models_run, collapse = ", "), "\n", sep = "")
  cat("  Default model    : ", x$primary_model, " [", x$primary_status, "]\n", sep = "")
  cat("  Reference status : ", x$reference_status, "\n", sep = "")
  cat("  GSEA engine      : ", x$gsea_engine, " [", .compguard_engine_label(x$gsea_engine), ", stat=", x$stat_type, "]\n", sep = "")
  if (!is.null(x$audit)) {
    cat("  Audit status     : ", x$audit$status, " (", x$audit$recommended_strategy, ")\n", sep = "")
  }
  if (isTRUE(x$z_shrinkage_diag$evaluated)) {
    cat(sprintf("  Z variance ratio : %.3f (high_shrinkage=%s)\n",
                x$z_shrinkage_diag$median_var_ratio_z_vs_bulk,
                x$z_shrinkage_diag$high_shrinkage_flag))
  }
  cat("  Pathway concordance (padj < ", x$params$padj_cutoff, "):\n", sep = "")
  tb <- table(x$pathway_summary$tier)
  for (nm in names(tb)) {
    cat(sprintf("    %-20s : %d\n", nm, as.integer(tb[[nm]])))
  }
  n_sens <- sum(x$pathway_summary$transform_sensitive, na.rm = TRUE)
  cat(sprintf("  CLR transform-sensitive pathways : %d\n", n_sens))
  invisible(x)
}
