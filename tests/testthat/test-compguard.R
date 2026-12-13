test_that("built-in EPI10 cell-size priors match locked benchmark", {
  expect_true(is.data.frame(epi10_cellsize_priors))
  expect_equal(nrow(epi10_cellsize_priors), 9L)
  expect_equal(
    epi10_cellsize_priors$s_global[epi10_cellsize_priors$lineage == "Epithelial"],
    1.0
  )
  expect_equal(
    epi10_cellsize_priors$s_global[epi10_cellsize_priors$lineage == "T_NK"],
    0.371997726603038,
    tolerance = 1e-12
  )
  expect_equal(
    epi10_cellsize_priors$s_global[epi10_cellsize_priors$lineage == "Mast"],
    0.357555939221753,
    tolerance = 1e-12
  )
})

test_that("audit_composition catches paired conditional collinearity, rank deficiency, and input flaws", {
  # 1. Paired conditional collinearity (ChatGPT Repro #1):
  #    Marginal R2 ~ 0, but conditional on patient, group is perfectly collinear with P!
  set.seed(101)
  n_pt <- 15L
  pt <- factor(rep(paste0("PT", seq_len(n_pt)), each = 2L))
  grp <- factor(rep(c("N", "T"), times = n_pt), levels = c("N", "T"))
  base_epi <- stats::runif(n_pt, 0.25, 0.70)
  # Exact constant within-patient shift (+0.01) across all patients -> marginal R2 tiny, cond R2 = 1!
  epi <- rep(base_epi, each = 2L) + ifelse(grp == "T", 0.01, 0)
  rem <- 1 - epi
  P_pair <- cbind(
    Epithelial = epi,
    T_NK = rem * 0.4,
    Fibroblast = rem * 0.35,
    Myeloid = rem * 0.25
  )
  aud_pair <- audit_composition(P_pair, grp, patient = pt)
  expect_equal(aud_pair$status, "GUARD")
  expect_true(aud_pair$hard_block_covariate)
  expect_false(aud_pair$metrics$estimable_adj)
  expect_true(aud_pair$metrics$R2_cond > 0.999)
  expect_true(aud_pair$metrics$R2_marginal < 0.05)

  # 2. Rank-deficient input (ChatGPT Repro #2):
  #    Row sums = 0.9 (after constant col removed) + duplicated column -> true QR rank < ncol
  set.seed(2)
  n <- 40L
  grp40 <- factor(rep(c("N", "T"), each = 20L))
  x1 <- stats::runif(n, 0.1, 0.4)
  x2 <- stats::runif(n, 0.1, 0.3)
  P_rank <- cbind(
    Epithelial = x1,
    T_NK = x2,
    Fibroblast = 0.9 - x1 - x2,
    Myeloid = x1 # exact duplicate of Epithelial
  )
  aud_rank <- audit_composition(P_rank, grp40)
  expect_true(aud_rank$metrics$rank_deficient_input)
  expect_equal(aud_rank$metrics$rank_adj, 4L) # intercept + group + 2 independent comp cols
  expect_equal(aud_rank$metrics$df_adj, n - 4L)

  # 3. Reject negative proportions cleanly
  P_neg <- P_rank
  P_neg[1, 1] <- -0.05
  expect_error(audit_composition(P_neg, grp40), "negative proportions")

  # 4. State column + intra-epithelial split detection + NOT_ASSESSED when ref_meta is NULL
  P_bad <- cbind(Acinar = x1, Ductal = x2, Cycling = pmax(0.01, 1 - x1 - x2))
  aud_bad <- audit_composition(P_bad, grp40)
  expect_equal(aud_bad$status, "GUARD")
  expect_equal(aud_bad$reference_status, "NOT_ASSESSED")
  expect_equal(aud_bad$metrics$n_state_cols, 1L)
  expect_true(aud_bad$metrics$has_epi_split)

  # 5. Reference modality mixing, sparsity, and donor diversity checks (even when P = NULL!)
  ref_mix <- data.frame(
    cell_type = c(rep("Epithelial", 500), rep("T_NK", 500)),
    suspension_type = c(rep("cell", 500), rep("nucleus", 500)),
    donor_id = rep("D1", 1000),
    stringsAsFactors = FALSE
  )
  aud_ref <- audit_composition(P = NULL, group = grp40, ref_meta = ref_mix)
  expect_equal(aud_ref$reference_status, "GUARD")
  expect_true(aud_ref$metrics$ref_modality_mixed)
  expect_equal(aud_ref$metrics$n_ref_target, 500L)
  expect_equal(aud_ref$metrics$n_ref_donors, 1L)
})

test_that("rescale_to_rna_frac maps Smooth_muscle/Pericyte_vSMC cleanly, flags Cycling, and validates priors", {
  P <- matrix(
    c(0.35, 0.20, 0.15, 0.15, 0.10, 0.05,
      0.20, 0.30, 0.15, 0.15, 0.10, 0.10),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("S1", "S2"),
                    c("Normal Epithelial", "T-cells", "Smooth_muscle",
                      "Pericyte_vSMC", "CAFs", "Cycling"))
  )
  expect_warning(
    res <- rescale_to_rna_frac(P, return_details = TRUE),
    "unresolved cell-state"
  )
  expect_equal(unname(rowSums(res$P_RNA_hat)), c(1, 1), tolerance = 1e-12)
  expect_equal(
    res$mapping$canonical_lineage,
    c("Epithelial", "T_NK", "Mural_Muscle", "Mural_Muscle", "Fibroblast", "Unresolved_State")
  )
  # Invalid priors must error
  bad_priors <- data.frame(lineage = c("Epithelial", "T_NK"), s_global = c(1.0, -0.2))
  expect_error(rescale_to_rna_frac(P[, 1:2], priors = bad_priors), "strictly positive")
  dup_priors <- data.frame(lineage = c("Epithelial", "Epithelial"), s_global = c(1.0, 1.0))
  expect_error(rescale_to_rna_frac(P[, 1:2], priors = dup_priors), "unique")
})

test_that("full-rank ILR and CLR produce mathematically identical limma t-statistics", {
  ex <- simulate_compguard_example(n_genes = 200L, n_samples = 24L, seed = 7L)
  d_clr <- CompGuard:::.build_design(ex$group, P = ex$P_cell, transform = "clr", clr_eps = 1e-4)
  d_ilr <- CompGuard:::.build_design(ex$group, P = ex$P_cell, transform = "ilr", clr_eps = 1e-4)
  expect_equal(d_clr$rank_adj, d_ilr$rank_adj)

  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = ex$counts))
  t_clr <- limma::topTable(
    limma::eBayes(limma::lmFit(limma::voom(dge, d_clr$design, plot = FALSE), d_clr$design)),
    coef = d_clr$coef_idx, number = Inf, sort.by = "none"
  )$t
  t_ilr <- limma::topTable(
    limma::eBayes(limma::lmFit(limma::voom(dge, d_ilr$design, plot = FALSE), d_ilr$design)),
    coef = d_ilr$coef_idx, number = Inf, sort.by = "none"
  )$t
  expect_lt(max(abs(t_clr - t_ilr)), 1e-10)
})

test_that("run_guarded_gsea enforces GUARD gating, avoids self-consensus Single_model, and defaults apply_rna_prior=FALSE", {
  ex <- simulate_compguard_example(n_genes = 260L, n_samples = 24L, seed = 42L)

  # 1. Standard verified run (default apply_rna_prior = FALSE -> no Adj_Linear_PRNA_hat)
  res <- run_guarded_gsea(
    counts = ex$counts,
    group = ex$group,
    P = ex$P_cell,
    P_type = "P_cell",
    Z_epi = ex$Z_epi,
    ref_meta = ex$ref_meta,
    pathways = ex$pathways,
    n_perm_simple = 1000L,
    seed = 42L
  )
  expect_s3_class(res, "compguard_result")
  expect_equal(res$primary_model, "BP_Z_epi_Direct")
  expect_equal(res$primary_status, "VERIFIED_REFERENCE")
  expect_equal(res$reference_status, "PASS")
  expect_false("Adj_Linear_PRNA_hat" %in% res$models_run)
  expect_true(all(c("pathway", "tier", "transform_sensitive", "concordant_and_stable") %in%
                    colnames(res$pathway_summary)))

  # 2. GUARD status actually blocks covariate model & falls back to Single_model (never Concordant!)
  P_guard <- ex$P_cell
  colnames(P_guard)[2] <- "Cycling"
  expect_warning(
    res_g <- run_guarded_gsea(
      counts = ex$counts,
      group = ex$group,
      P = P_guard,
      P_type = "P_cell",
      apply_rna_prior = TRUE,
      Z_epi = NULL,
      pathways = ex$pathways,
      n_perm_simple = 500L,
      seed = 42L
    ),
    "Skipped covariate adjustment"
  )
  expect_equal(res_g$primary_model, "Whole_Raw")
  expect_equal(res_g$primary_status, "FALLBACK_RAW_UNDER_GUARD")
  expect_equal(sum(res_g$pathway_summary$tier == "Concordant"), 0L)
  expect_true(all(res_g$pathway_summary$tier %in% c("Single_model", "Not_significant")))

  # 3. Single-cell reference GUARD blocks BP_Z_epi_Direct automatically
  ref_bad <- data.frame(
    cell_type = rep("Epithelial", 200),
    suspension_type = c(rep("cell", 100), rep("nucleus", 100)),
    donor_id = rep("D1", 200),
    stringsAsFactors = FALSE
  )
  expect_warning(
    res_ref_bad <- run_guarded_gsea(
      counts = ex$counts,
      group = ex$group,
      P = NULL,
      Z_epi = ex$Z_epi,
      ref_meta = ref_bad,
      pathways = ex$pathways,
      n_perm_simple = 500L
    ),
    "Skipped `BP_Z_epi_Direct`"
  )
  expect_equal(res_ref_bad$primary_model, "Whole_Raw")
  expect_false("BP_Z_epi_Direct" %in% res_ref_bad$models_run)

  # 4. Partial ref_meta & missing ref_meta must NEVER return VERIFIED_REFERENCE
  ref_partial <- data.frame(modality = rep("cell", 50), stringsAsFactors = FALSE)
  aud_part <- audit_composition(ex$P_cell, ex$group, ref_meta = ref_partial)
  expect_equal(aud_part$reference_status, "PARTIAL_NOT_ASSESSED")
  expect_true(is.na(aud_part$metrics$n_ref_target))
  expect_true(is.na(aud_part$metrics$n_ref_donors))
  res_part <- run_guarded_gsea(
    counts = ex$counts,
    group = ex$group,
    P = NULL,
    Z_epi = ex$Z_epi,
    ref_meta = ref_partial,
    pathways = ex$pathways,
    n_perm_simple = 500L,
    seed = 42L
  )
  expect_equal(res_part$reference_status, "PARTIAL_NOT_ASSESSED")
  expect_equal(res_part$primary_model, "Whole_Raw")
  expect_equal(res_part$primary_status, "FALLBACK_RAW_UNVERIFIED_REF")
  expect_true("BP_Z_epi_Direct" %in% res_part$models_run)

  # 5. Explicit canonical UNRESOLVED_STATE column is detected & triggers GUARD
  P_unres <- ex$P_cell
  colnames(P_unres)[2] <- "UNRESOLVED_STATE"
  aud_unres <- audit_composition(P_unres, ex$group)
  expect_gte(aud_unres$metrics$n_state_cols, 1L)
  expect_equal(aud_unres$status, "GUARD")

  # 6. Plots return ggplot objects cleanly
  expect_s3_class(plot_comp_audit(res, type = "concordance"), "ggplot")
  expect_s3_class(plot_comp_audit(res, type = "clr_sensitivity"), "ggplot")
  expect_s3_class(plot_comp_audit(res, type = "collinearity"), "ggplot")
  expect_s3_class(plot_comp_audit(res$audit), "ggplot")
})

test_that("v0.2.2 closes NA/empty/unknown/partial modality & donor loopholes and supports calibrated engines", {
  ex <- simulate_compguard_example(n_genes = 260L, n_samples = 24L, seed = 99L)

  # 1. All-NA, all-empty, all-unknown, partial-unknown, and unrecognized modality MUST NOT PASS!
  bad_mods <- list(
    all_na = rep(NA_character_, 2100L),
    all_empty = rep("", 2100L),
    all_unknown = rep("unknown", 2100L),
    partial_unknown = c(rep("cell", 2000L), rep("unknown", 100L)),
    unrecognized = rep("arbitrary_platform_xyz", 2100L)
  )
  for (nm in names(bad_mods)) {
    rm_bad <- data.frame(
      cell_type = rep("Epithelial", 2100L),
      platform = bad_mods[[nm]],
      donor_id = rep(c("D1", "D2", "D3"), each = 700L),
      stringsAsFactors = FALSE
    )
    aud_b <- audit_composition(P = NULL, group = ex$group, ref_meta = rm_bad)
    expect_equal(aud_b$reference_status, "PARTIAL_NOT_ASSESSED", info = nm)
    expect_equal(unname(aud_b$metrics$ref_dim_status["modality"]), "NOT_ASSESSED", info = nm)

    res_b <- run_guarded_gsea(
      counts = ex$counts,
      group = ex$group,
      P = NULL,
      Z_epi = ex$Z_epi,
      ref_meta = rm_bad,
      pathways = ex$pathways,
      n_perm_simple = 300L,
      seed = 42L
    )
    expect_equal(res_b$reference_status, "PARTIAL_NOT_ASSESSED", info = nm)
    expect_equal(res_b$primary_model, "Whole_Raw", info = nm)
    expect_equal(res_b$primary_status, "FALLBACK_RAW_UNVERIFIED_REF", info = nm)
    expect_false(identical(res_b$primary_status, "VERIFIED_REFERENCE"), info = nm)
  }

  # 2. All-unknown / empty donor IDs must return NOT_ASSESSED, never PASS
  rm_unk_donor <- data.frame(
    cell_type = rep("Epithelial", 2100L),
    suspension_type = rep("cell", 2100L),
    donor_id = rep(c("unknown", "", NA_character_), each = 700L),
    stringsAsFactors = FALSE
  )
  aud_d <- audit_composition(P = NULL, group = ex$group, ref_meta = rm_unk_donor)
  expect_equal(aud_d$reference_status, "PARTIAL_NOT_ASSESSED")
  expect_equal(unname(aud_d$metrics$ref_dim_status["donors"]), "NOT_ASSESSED")
  expect_true(is.na(aud_d$metrics$n_ref_donors))

  # 3. Calibrated engines ("fry" and "camera") run cleanly and tag calibration_status
  res_fry <- run_guarded_gsea(
    counts = ex$counts, group = ex$group, P = ex$P_cell, P_type = "P_cell",
    Z_epi = ex$Z_epi, ref_meta = ex$ref_meta, pathways = ex$pathways,
    gsea_engine = "fry", clr_eps_grid = NULL
  )
  expect_equal(res_fry$gsea_engine, "fry")
  expect_equal(res_fry$calibration_status, "SELF_CONTAINED_ROTATION_CALIBRATED")
  expect_equal(res_fry$primary_model, "BP_Z_epi_Direct")

  res_cam <- run_guarded_gsea(
    counts = ex$counts, group = ex$group, P = ex$P_cell, P_type = "P_cell",
    Z_epi = ex$Z_epi, ref_meta = ex$ref_meta, pathways = ex$pathways,
    gsea_engine = "camera", clr_eps_grid = NULL
  )
  expect_equal(res_cam$gsea_engine, "camera")
  expect_equal(res_cam$calibration_status, "COMPETITIVE_VIF_CALIBRATED")

  # 4. Canonical select_primary_strategy() matches run_guarded_gsea() identically
  sel <- select_primary_strategy(res_fry$audit, res_fry$models_run)
  expect_equal(sel$primary_model, res_fry$primary_model)
  expect_equal(sel$primary_status, res_fry$primary_status)
})


test_that("v1.0.0 fixes audit bugs and enforces pan-compartment abundance and donor-concentration guards", {
  ex <- simulate_compguard_example(n_genes = 260L, n_samples = 24L, seed = 101L)

  # 1. P = NULL & ref_meta = NULL must return NOT_ASSESSED (never false PASS!)
  aud_empty <- audit_composition(P = NULL, group = ex$group, ref_meta = NULL)
  expect_equal(aud_empty$status, "NOT_ASSESSED")
  expect_equal(aud_empty$reference_status, "NOT_ASSESSED")

  # 2. Target absent from P must raise CAUTION (not silently pass splitting)
  aud_absent <- audit_composition(ex$P_RNA, ex$group, target_lineage = "Melanocytic")
  expect_false(aud_absent$metrics$target_present_in_P)
  expect_true("target_present_in_P" %in% aud_absent$flags$check)
  expect_equal(aud_absent$flags$severity[aud_absent$flags$check == "target_present_in_P"], "CAUTION")

  # 3. Minority compartment (<5% median share) triggers target_abundance GUARD
  P_rare <- ex$P_RNA
  P_rare[, "Endothelial"] <- 0.02
  P_rare[, "Epithelial"] <- P_rare[, "Epithelial"] + (1 - rowSums(P_rare))
  aud_rare <- audit_composition(P_rare, ex$group, ref_meta = ex$ref_meta, target_lineage = "Endothelial")
  expect_equal(aud_rare$target_abundance_status, "GUARD")
  expect_equal(aud_rare$covariate_estimand_scope, "Minority_Compartment_Attenuated")

  # 4. Concentrated donor reference (1990 / 5 / 5) triggers GUARD even though total >= 2000 & donors == 3
  ref_conc <- data.frame(
    cell_type = rep("Epithelial", 2000L),
    suspension_type = rep("cell", 2000L),
    donor_id = c(rep("D1", 1990L), rep("D2", 5L), rep("D3", 5L)),
    stringsAsFactors = FALSE
  )
  aud_conc <- audit_composition(P = NULL, group = ex$group, ref_meta = ref_conc, target_lineage = "Epithelial")
  expect_equal(aud_conc$reference_status, "GUARD")
  expect_equal(aud_conc$metrics$n_ref_active_target_donors, 1L)
  expect_gt(aud_conc$metrics$max_single_donor_share, 0.90)

  # 5. Pan-organ non-epithelial lineage dictionary works cleanly
  mapped <- CompGuard:::.map_celltypes_to_lineages(
    c("Glioblastoma", "Melanoma_cells", "AML_blasts", "Cardiomyocyte", "CD8_T_cells", "Cycling")
  )
  expect_equal(unname(mapped[1:5]), c("Malignant_CNS", "Melanocytic", "Hematopoietic_Blast", "Cardiomyocyte", "T_NK"))
  expect_true(is.na(mapped["Cycling"]))
})

test_that("v1.0.0 camera_gls matches limma::camera when block=NULL and supports block with zero warnings", {
  ex <- simulate_compguard_example(n_genes = 260L, n_samples = 24L, seed = 202L)
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = ex$counts))
  des <- stats::model.matrix(~ ex$group)
  v <- limma::voom(dge, des, plot = FALSE)
  idx <- limma::ids2indices(ex$pathways, rownames(v))
  idx <- idx[vapply(idx, length, integer(1)) >= 15L]

  # Exact equivalence when block = NULL
  c_ref <- limma::camera(v, index = idx, design = des, contrast = 2L, inter.gene.cor = NA, sort = FALSE)
  c_gls0 <- camera_gls(v, index = idx, design = des, contrast = 2L, block = NULL, sort = FALSE)
  expect_lt(max(abs(c_ref$PValue - c_gls0$PValue)), 1e-12)

  # Non-trivial repeated-measures block correlation with ZERO warnings
  blk <- rep(paste0("PT", seq_len(12L)), each = 2L)
  expect_no_warning(
    c_gls <- camera_gls(v, index = idx, design = des, contrast = 2L, block = blk, correlation = 0.55)
  )
  expect_true(all(c("NGenes", "Correlation", "Direction", "PValue", "FDR") %in% colnames(c_gls)))
  expect_true(all(c_gls$Correlation >= 0, na.rm = TRUE))

  # Mutual exclusivity of patient and block in run_guarded_gsea
  expect_error(
    run_guarded_gsea(ex$counts, ex$group, patient = blk, block = blk, pathways = ex$pathways),
    "mutually exclusive"
  )

  # Two-pass block + camera_gls + corroboration inside run_guarded_gsea
  res_blk <- run_guarded_gsea(
    counts = ex$counts, group = ex$group, P = ex$P_RNA,
    Z_target = ex$Z_list$Epithelial, ref_meta = ex$ref_meta,
    block = blk, pathways = ex$pathways, gsea_engine = "camera",
    corroborate_engines = c("fry"), clr_eps_grid = NULL
  )
  expect_equal(res_blk$gsea_engine, "camera_gls")
  expect_equal(res_blk$stat_type, "signed_z")
  expect_true(is.data.frame(res_blk$corroboration))
  expect_true("fry" %in% res_blk$corroboration$engine)
  expect_true(isTRUE(res_blk$z_shrinkage_diag$evaluated))
})

test_that("v1.0.0 import_deconvolution, run_multi_compartment_gsea, weighted benchmark, and HTML report work end-to-end", {
  ex <- simulate_compguard_example(n_genes = 260L, n_samples = 24L, seed = 303L)

  # 1. Backends: BayesPrism, MuSiC, Bisque, CIBERSORTx (absolute)
  d_bp <- import_deconvolution(list(theta = ex$P_RNA, Z_list = ex$Z_list), backend = "auto")
  expect_s3_class(d_bp, "compguard_deconv")
  expect_equal(d_bp$backend, "bayesprism")
  expect_equal(d_bp$P_type, "P_RNA")
  expect_equal(length(d_bp$Z_list), 4L)

  d_mu <- import_deconvolution(list(Est.prop.weighted = ex$P_cell), backend = "auto")
  expect_equal(d_mu$backend, "music")
  expect_equal(d_mu$P_type, "P_cell")

  d_bi <- import_deconvolution(list(bulk.props = t(ex$P_cell)), backend = "auto")
  expect_equal(d_bi$backend, "bisque")
  expect_equal(d_bi$P_type, "P_cell")

  cib_df <- cbind(
    data.frame(Mixture = rownames(ex$P_RNA), stringsAsFactors = FALSE),
    as.data.frame(ex$P_RNA * 3.5),
    data.frame("P-value" = 0.01, Correlation = 0.85, RMSE = 0.4, "Absolute score" = 3.5, check.names = FALSE)
  )
  d_cib <- import_deconvolution(cib_df, backend = "cibersortx")
  expect_equal(d_cib$P_type, "absolute_score")
  expect_false(d_cib$simplex_ok)

  # 2. Multi-compartment GSEA runs bulk ONCE and produces global BH FDR
  mres <- run_multi_compartment_gsea(
    counts = ex$counts, group = ex$group, deconv = d_bp,
    ref_meta = ex$ref_meta, pathways = ex$pathways,
    gsea_engine = "fry", clr_eps_grid = NULL,
    allow_exploratory_under_guard = TRUE
  )
  expect_s3_class(mres, "compguard_multi_result")
  expect_equal(nrow(mres$compartment_summary), 4L)
  expect_true("padj_global" %in% colnames(mres$compartment_gsea))
  expect_true("leakage_risk_flag" %in% colnames(mres$compartment_gsea))

  # 3. GLOBOCAN 2022 weighted benchmark summary (TierA vs TierB stratified)
  expect_true(is.data.frame(pan_cancer_incidence))
  expect_gte(length(unique(pan_cancer_incidence$organ_system)), 10L)
  bdf <- data.frame(
    cancer = c("LUAD", "BRCA", "COAD", "STAD", "THCA", "GBM", "AML", "SKCM"),
    strategy = rep("Deconv_Z", 8),
    f1 = c(0.65, 0.72, 0.73, 0.70, 0.68, 0.95, 0.80, 0.75)
  )
  wsum <- summarize_weighted_benchmark(bdf, metric_col = "f1", group_cols = "strategy")
  expect_equal(nrow(wsum), 2L)
  expect_true(all(c("TierA_Tumor_vs_Normal", "TierB_Within_Tumor_Subtype") %in% wsum$contrast_tier))
  expect_true(all(is.finite(wsum$mean_globocan_weighted)))

  # 4. Self-contained HTML reports for all 3 classes
  f1 <- generate_audit_report(mres$bulk_result$audit, output_file = tempfile(fileext = ".html"))
  f2 <- generate_audit_report(mres$bulk_result, output_file = tempfile(fileext = ".html"))
  f3 <- generate_audit_report(mres, output_file = tempfile(fileext = ".html"))
  expect_true(file.exists(f1) && file.info(f1)$size > 500)
  expect_true(file.exists(f2) && file.info(f2)$size > 500)
  expect_true(file.exists(f3) && file.info(f3)$size > 500)
})
