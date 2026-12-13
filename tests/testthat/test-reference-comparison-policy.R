test_that("sparse actual references can run as unverified comparisons without primary promotion", {
  ex <- simulate_compguard_example(n_genes=250L,n_samples=24L,seed=42L)
  ref <- ex$ref_meta[ex$ref_meta$cell_type=="Epithelial",,drop=FALSE]
  ref <- ref[seq_len(250),,drop=FALSE]
  manifest <- data.frame(sample_id=colnames(ex$counts),
    test_donor_id=paste0("TEST_",seq_len(ncol(ex$counts))),reference_fold=0L)
  x <- suppressWarnings(run_guarded_gsea(counts=ex$counts,group=ex$group,P=ex$P_RNA,
    Z_target=ex$Z_list$Epithelial,ref_meta=ref,reference_manifest=manifest,
    pathways=ex$pathways,gsea_engine="fry",clr_eps_grid=NULL))
  expect_true("BP_Z_epi_Direct" %in% x$models_run)
  expect_identical(x$reference_status,"GUARD")
  expect_identical(x$audit$reference_execution_status,"UNVERIFIED_REFERENCE_COMPARISON")
  expect_false(identical(x$primary_model,"BP_Z_epi_Direct"))
  plan <- summarize_analysis_plan(x)
  expect_identical(plan$comparison_role[plan$model=="BP_Z_epi_Direct"],"unverified_reference_comparison")
})

test_that("multi-compartment results retain separate source and sampled-reference scopes", {
  ex <- simulate_compguard_example(n_genes=250L,n_samples=24L,seed=42L)
  ref <- head(ex$ref_meta[ex$ref_meta$cell_type=="Epithelial",,drop=FALSE],250)
  manifest <- data.frame(sample_id=colnames(ex$counts),test_donor_id=paste0("TEST_",1:24),reference_fold=0L)
  x <- suppressWarnings(run_multi_compartment_gsea(counts=ex$counts,group=ex$group,
    P=ex$P_RNA,Z_list=ex$Z_list["Epithelial"],ref_meta=ref,source_ref_meta=ex$ref_meta,
    reference_manifest=manifest,pathways=ex$pathways,gsea_engine="fry",clr_eps_grid=NULL))
  expect_true(x$compartment_summary$z_executed)
  expect_identical(x$compartment_summary$z_status,"UNVERIFIED_REFERENCE_COMPARISON")
  expect_equal(x$compartment_audits$Epithelial$metrics$n_ref_target,250L)
  expect_identical(x$compartment_audits$Epithelial$source_reference_audits$source_pool$reference_status,"PASS")
})

test_that("reference overlap hard-blocks target execution even with exploratory override", {
  ex <- simulate_compguard_example(n_genes=250L,n_samples=24L,seed=42L)
  ref <- head(ex$ref_meta[ex$ref_meta$cell_type=="Epithelial",,drop=FALSE],250)
  manifest <- data.frame(sample_id=colnames(ex$counts),test_donor_id=ref$donor_id[1],reference_fold=0L)
  x <- suppressWarnings(run_guarded_gsea(counts=ex$counts,group=ex$group,P=ex$P_RNA,
    Z_target=ex$Z_list$Epithelial,ref_meta=ref,reference_manifest=manifest,
    pathways=ex$pathways,gsea_engine="fry",allow_exploratory_under_guard=TRUE,clr_eps_grid=NULL))
  expect_true("Whole_Raw" %in% x$models_run)
  expect_false("BP_Z_epi_Direct" %in% x$models_run)
  expect_identical(x$audit$reference_integrity$status,"TEST_REFERENCE_DONOR_OVERLAP")
  expect_true(x$audit$hard_block_reference)
})

test_that("strict mode and missing manifests do not bypass old quantity guards", {
  ex <- simulate_compguard_example(n_genes=250L,n_samples=24L,seed=42L)
  ref <- head(ex$ref_meta[ex$ref_meta$cell_type=="Epithelial",,drop=FALSE],250)
  manifest <- data.frame(sample_id=colnames(ex$counts),test_donor_id=paste0("TEST_",1:24),reference_fold=0L)
  fit <- function(m,policy) suppressWarnings(run_guarded_gsea(counts=ex$counts,group=ex$group,
    P=ex$P_RNA,Z_target=ex$Z_list$Epithelial,ref_meta=ref,source_ref_meta=ex$ref_meta,
    reference_manifest=m,reference_policy=policy,pathways=ex$pathways,gsea_engine="fry",clr_eps_grid=NULL))
  expect_false("BP_Z_epi_Direct" %in% fit(manifest,"strict")$models_run)
  expect_false("BP_Z_epi_Direct" %in% fit(NULL,"comparison")$models_run)
})

test_that("cross-fitted references are checked by the reference used for each sample", {
  p <- matrix(rep(c(.6,.4),24),ncol=2,byrow=TRUE,dimnames=list(paste0("S",1:24),c("Epithelial","T_NK")))
  g <- rep(c("Control","Case"),12)
  ref <- data.frame(donor_id=rep(c("D1","D2","D3","D4"),each=125),
    cell_type="Epithelial",suspension_type="cell",reference_fold=rep(0:1,each=250))
  manifest <- data.frame(sample_id=rownames(p),test_donor_id=rep(c("D3","D4","D1","D2"),each=6),
                         reference_fold=rep(0:1,each=12))
  a <- audit_composition(P=p,group=g,ref_meta=ref,reference_manifest=manifest)
  expect_identical(a$reference_integrity$status,"CHECKED_NO_OVERLAP")
  expect_identical(a$reference_execution_status,"UNVERIFIED_REFERENCE_COMPARISON")
  bad <- manifest;bad$reference_fold[1] <- 1L
  b <- audit_composition(P=p,group=g,ref_meta=ref,reference_manifest=bad)
  expect_identical(b$reference_integrity$status,"TEST_REFERENCE_DONOR_OVERLAP")
  missing <- manifest[-1,]
  c <- audit_composition(P=p,group=g,ref_meta=ref,reference_manifest=missing)
  expect_true(c$hard_block_reference)
})

test_that("abundance-blocked compartments never enter a target fit", {
  ex <- simulate_compguard_example(n_genes=250L,n_samples=24L,seed=42L)
  other <- setdiff(colnames(ex$P_RNA),"Epithelial")
  ex$P_RNA[,other] <- ex$P_RNA[,other]/rowSums(ex$P_RNA[,other])*0.999
  ex$P_RNA[,"Epithelial"] <- 0.001
  ref <- head(ex$ref_meta[ex$ref_meta$cell_type=="Epithelial",,drop=FALSE],250)
  manifest <- data.frame(sample_id=colnames(ex$counts),test_donor_id=paste0("TEST_",1:24),reference_fold=0L)
  original <- CompGuard::run_guarded_gsea
  target_calls <- 0L
  spy <- function(...) {
    args <- list(...)
    if (!is.null(args$Z_target)) target_calls <<- target_calls + 1L
    do.call(original,args)
  }
  local_mocked_bindings(run_guarded_gsea=spy,.package="CompGuard")
  x <- suppressWarnings(run_multi_compartment_gsea(counts=ex$counts,group=ex$group,
    P=ex$P_RNA,Z_list=ex$Z_list["Epithelial"],ref_meta=ref,reference_manifest=manifest,
    pathways=ex$pathways,gsea_engine="fry",clr_eps_grid=NULL))
  expect_identical(target_calls,0L)
  expect_false(x$compartment_summary$z_executed)
  expect_identical(x$compartment_summary$z_status,"blocked_low_abundance_guard")
  expect_true("Whole_Raw" %in% x$bulk_result$models_run)
})
