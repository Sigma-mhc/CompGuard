test_that("repeated reference annotations retain mapping order and custom overrides", {
  labels <- rep(c("T_NK", "Endothelial", "Myeloid", "Cycling", "unknown"), 20L)
  single <- vapply(labels, function(label) unname(CompGuard:::.map_celltypes_to_lineages(label)), character(1))
  expect_identical(CompGuard:::.map_celltypes_to_lineages(labels), single)
  custom <- CompGuard:::.map_celltypes_to_lineages(rep("custom_label", 100L),
                                                  c(custom_label = "Myeloid"))
  expect_true(all(custom == "Myeloid"))
  expect_identical(names(custom), rep("custom_label", 100L))
  expect_length(CompGuard:::.map_celltypes_to_lineages(character()), 0L)
})

test_that("analysis plans preserve estimands and label audit-only results", {
  ex <- simulate_compguard_example(n_genes = 220L, n_samples = 24L, seed = 2026L)
  aud <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta,
                           target_lineage = "T_NK")
  ap <- summarize_analysis_plan(aud)
  expect_identical(ap$execution_status, "NOT_RUN")
  expect_identical(ap$estimand, "not_estimated")
  expect_error(summarize_analysis_plan(list()), "must be")

  res <- suppressWarnings(run_guarded_gsea(counts = ex$counts, group = ex$group,
    P = ex$P_RNA, Z_target = ex$Z_list$Epithelial, ref_meta = ex$ref_meta,
    pathways = ex$pathways, gsea_engine = "fry", clr_eps_grid = NULL))
  plan <- summarize_analysis_plan(res)
  expect_identical(res$primary_status, "VERIFIED_REFERENCE")
  expect_identical(plan$selection_status[plan$comparison_role == "rule_based_default"],
                   "REFERENCE_CHECKS_PASSED")
  expect_identical(plan$estimand[plan$model == "Whole_Raw"], "whole_tissue")
  expect_true(all(plan$estimand[grepl("^Adj_", plan$model)] == "composition_conditional_bulk"))
  expect_true(all(plan$estimand[grepl("^Deconv_Z_|^BP_Z_", plan$model)] == "estimated_target_compartment"))

  bundle <- tempfile("compguard_delivery_")
  expect_identical(export_compguard_results(res, bundle), normalizePath(bundle))
  expect_error(export_compguard_results(res, bundle), "already exists")
  saved <- readRDS(file.path(bundle, "compguard_result.rds"))
  expect_equal(saved$gsea_all, res$gsea_all)
  exported <- utils::read.delim(file.path(bundle, "bulk_or_single_model_pathways.tsv"))
  expect_equal(nrow(exported), nrow(res$gsea_all))
  manifest <- utils::read.delim(file.path(bundle, "FILE_MANIFEST.tsv"))
  expect_equal(unname(tools::md5sum(file.path(bundle, manifest$file))), manifest$md5)
  html <- paste(readLines(file.path(bundle, "report.html")), collapse = "\n")
  expect_match(html, "REFERENCE_CHECKS_PASSED", fixed = TRUE)
  expect_match(html, "Analysis Plan and Next Steps", fixed = TRUE)
  expect_false(grepl("ROTATION_CALIBRATED", html, fixed = TRUE))
})

test_that("a guarded target keeps the tissue baseline and full export", {
  ex <- simulate_compguard_example(n_genes = 220L, n_samples = 24L, seed = 42L)
  P <- ex$P_RNA
  P[, "T_NK"] <- .001
  P <- P / rowSums(P)
  mres <- suppressWarnings(run_multi_compartment_gsea(
    counts = ex$counts, group = ex$group, P = P,
    Z_list = list(T_NK = ex$Z_list$T_NK), target_lineages = c("T_NK", "Endothelial"),
    ref_meta = ex$ref_meta, pathways = ex$pathways,
    gsea_engine = "fry", clr_eps_grid = NULL))
  plan <- summarize_analysis_plan(mres)
  guarded <- plan[plan$compartment == "T_NK", ]
  absent <- plan[plan$compartment == "Endothelial", ]
  expect_identical(guarded$execution_status, "SKIPPED")
  expect_identical(guarded$reason, "blocked_low_abundance_guard")
  expect_identical(absent$reason, "no_Z_matrix")
  expect_true(any(plan$model == "Whole_Raw" & plan$execution_status == "EXECUTED"))
  expect_true(nrow(mres$bulk_result$gsea_all) > 0)
  expect_equal(nrow(mres$compartment_gsea), 0L)
  path <- tempfile("guarded_bundle_")
  export_compguard_results(mres, path)
  expect_true(file.exists(file.path(path, "compartment_summary.tsv")))
  expect_true(file.exists(file.path(path, "compartment_audit_flags.tsv")))
  exported <- utils::read.delim(file.path(path, "analysis_plan.tsv"))
  expect_equal(nrow(exported), nrow(plan))
  expect_true(all(nzchar(exported$next_step)))
})
