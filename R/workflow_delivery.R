.compguard_engine_label <- function(engine) {
  label <- switch(as.character(engine),
    fgsea = "Pre-ranked gene-set test",
    fry = "Self-contained rotation approximation",
    camera = "Competitive gene-correlation-adjusted test",
    camera_gls = "Competitive GLS gene-correlation-adjusted test",
    "Unspecified test")
  paste0(label, "; run-specific null calibration not assessed")
}

#' Summarize the Executed Analysis Plan and Its Interpretation
#'
#' Connects each model to its execution status, biological estimand and next
#' action. The default comparator is selected by the existing audit rules;
#' it is not an estimate of which model has the highest recovery accuracy.
#' Legacy status codes are retained in result objects. In this table,
#' \code{VERIFIED_REFERENCE} is displayed as \code{REFERENCE_CHECKS_PASSED}.
#'
#' @param x A \code{compguard_audit}, \code{compguard_result}, or
#'   \code{compguard_multi_result} object.
#' @return A data.frame with one row per executed, skipped or audited analysis.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 20)
#' aud <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta)
#' summarize_analysis_plan(aud)
summarize_analysis_plan <- function(x) {
  scalar <- function(v, fallback = "NOT_ASSESSED") {
    if (is.null(v) || length(v) == 0L || is.na(v[1L])) fallback else as.character(v[1L])
  }
  label <- function(v) {
    if (identical(v, "VERIFIED_REFERENCE")) "REFERENCE_CHECKS_PASSED" else v
  }
  scope <- function(model) {
    if (model == "Whole_Raw") "whole_tissue" else if (
      model == "BP_Z_epi_Direct" || grepl("^Deconv_Z_", model)
    ) "estimated_target_compartment" else "composition_conditional_bulk"
  }
  action <- function(executed, estimand, reason) {
    if (identical(reason, "UNVERIFIED_REFERENCE_COMPARISON"))
      return("Treat this as an unverified-reference comparison with Raw. Do not automatically promote it to a primary result; reference stability has not been validated.")
    if (!executed) {
      if (reason == "no_Z_matrix") return("Supply a target expression matrix to evaluate this compartment; retain the bulk analysis.")
      if (grepl("abundance", reason)) return("Retain bulk results and review target abundance before interpreting compartment expression.")
      if (grepl("reference", reason)) return("Review reference provenance and donor balance before interpreting compartment expression.")
      return("Review the audit and model design; retain eligible analyses without treating a skipped model as a negative pathway result.")
    }
    switch(estimand,
      whole_tissue = "Interpret the group association in the whole tissue, including composition changes.",
      estimated_target_compartment = "Interpret estimated compartment expression alongside reference, abundance, shrinkage and direction diagnostics.",
      "Interpret the bulk group association conditional on the supplied composition covariates.")
  }
  one <- function(z) {
    q <- z$model_diagnostics
    if (is.null(q) || nrow(q) == 0L) {
      q <- data.frame(model = z$models_run, executed = TRUE, status_reason = "OK")
    }
    estimand <- vapply(as.character(q$model), scope, character(1))
    is_default <- as.character(q$model) == z$primary_model & q$executed
    data.frame(
      compartment = scalar(z$target_lineage, "Whole_tissue"),
      model = as.character(q$model),
      execution_status = ifelse(q$executed, "EXECUTED", "SKIPPED"),
      estimand = estimand,
      comparison_role = ifelse(!q$executed, "not_executed", ifelse(q$status_reason == "UNVERIFIED_REFERENCE_COMPARISON",
        "unverified_reference_comparison", ifelse(is_default,
        "rule_based_default", ifelse(q$model == "Whole_Raw", "tissue_baseline", "sensitivity_analysis")))),
      selection_status = ifelse(is_default, label(scalar(z$primary_status)), "NOT_SELECTED"),
      reference_status = scalar(z$audit$reference_status),
      target_abundance_status = scalar(z$audit$target_abundance_status),
      reason = as.character(q$status_reason),
      next_step = mapply(action, q$executed, estimand, as.character(q$status_reason), USE.NAMES = FALSE),
      stringsAsFactors = FALSE
    )
  }
  if (inherits(x, "compguard_multi_result")) {
    bulk <- one(x$bulk_result)
    cs <- x$compartment_summary
    if (nrow(cs) == 0L) return(bulk)
    target <- data.frame(
      compartment = as.character(cs$compartment),
      model = paste0("Deconv_Z_", cs$compartment),
      execution_status = ifelse(cs$z_executed, "EXECUTED", "SKIPPED"),
      estimand = "estimated_target_compartment",
      comparison_role = ifelse(cs$z_executed,
        ifelse(cs$z_status == "UNVERIFIED_REFERENCE_COMPARISON", "unverified_reference_comparison", "compartment_analysis"), "not_executed"),
      selection_status = ifelse(cs$z_executed,
        ifelse(cs$z_status == "UNVERIFIED_REFERENCE_COMPARISON", "UNVERIFIED_REFERENCE_COMPARISON",
        ifelse(cs$target_abundance_status == "GUARD" | cs$reference_status == "GUARD",
          "EXPLORATORY_UNDER_GUARD", ifelse(cs$reference_status == "PASS",
            "REFERENCE_CHECKS_PASSED", "REFERENCE_NOT_FULLY_ASSESSED"))), "NOT_SELECTED"),
      reference_status = cs$reference_status,
      target_abundance_status = cs$target_abundance_status,
      reason = cs$z_status,
      next_step = mapply(action, cs$z_executed, "estimated_target_compartment", cs$z_status, USE.NAMES = FALSE),
      stringsAsFactors = FALSE
    )
    return(rbind(bulk, target))
  }
  if (inherits(x, "compguard_result")) return(one(x))
  if (inherits(x, "compguard_audit")) {
    return(data.frame(compartment = scalar(x$target_lineage, "Whole_tissue"),
      model = "AUDIT_ONLY", execution_status = "NOT_RUN", estimand = "not_estimated",
      comparison_role = "preflight_audit", selection_status = scalar(x$status),
      reference_status = scalar(x$reference_status),
      target_abundance_status = scalar(x$target_abundance_status),
      reason = scalar(x$recommended_strategy),
      next_step = "Inspect audit flags, then run eligible pathway models; this audit contains no pathway test results.",
      stringsAsFactors = FALSE))
  }
  stop("`x` must be a CompGuard audit, single-result or multi-result object.", call. = FALSE)
}

#' @keywords internal
.reference_scope_table <- function(audit) {
  one <- function(m,scope,fold,status) data.frame(
    compartment=if (is.null(audit$target_lineage)) "Whole_tissue" else audit$target_lineage,
    scope=scope,reference_fold=fold,reference_status=status,
    n_target_cells=m$n_ref_target,n_target_donors=m$n_ref_target_donors,
    n_active_target_donors=m$n_ref_active_target_donors,
    median_cells_per_donor=m$median_ref_donor_target_cells,
    stringsAsFactors=FALSE)
  rows <- list()
  if (length(audit$sampled_reference_audits)) {
    for (f in names(audit$sampled_reference_audits)) {
      a <- audit$sampled_reference_audits[[f]]
      rows[[length(rows)+1L]] <- one(a$metrics,"sampled_reference",f,a$reference_status)
    }
  } else rows[[1L]] <- one(audit$metrics,"supplied_reference","unspecified",audit$reference_status)
  for (f in names(audit$source_reference_audits)) {
    a <- audit$source_reference_audits[[f]]
    rows[[length(rows)+1L]] <- one(a$metrics,"source_pool",f,a$reference_status)
  }
  do.call(rbind,rows)
}

#' Export a CompGuard Result as a Reviewable Analysis Bundle
#'
#' Writes the result RDS, analysis plan, full tables, audit flags, HTML report,
#' run settings and R session information into a new directory. Existing paths
#' are refused. No statistical models are refitted during export.
#'
#' @param x A \code{compguard_audit}, \code{compguard_result}, or
#'   \code{compguard_multi_result} object.
#' @param output_dir Path to a directory that does not yet exist.
#' @param title Title for the self-contained HTML report.
#' @return Invisibly returns the normalized bundle directory path.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 20)
#' aud <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta)
#' export_compguard_results(aud, tempfile("compguard_bundle_"))
export_compguard_results <- function(x, output_dir, title = "CompGuard pathway analysis") {
  plan <- summarize_analysis_plan(x)
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    stop("`output_dir` must be one non-empty path.", call. = FALSE)
  }
  if (file.exists(output_dir) || dir.exists(output_dir)) {
    stop("`output_dir` already exists; choose a new directory to preserve prior results.", call. = FALSE)
  }
  if (!dir.create(output_dir, recursive = TRUE)) {
    stop("Could not create `output_dir`.", call. = FALSE)
  }
  write_table <- function(value, name) {
    if (is.data.frame(value)) utils::write.table(value, file.path(output_dir, name),
      sep = "\t", quote = TRUE, row.names = FALSE, na = "NA")
  }
  saveRDS(x, file.path(output_dir, "compguard_result.rds"))
  write_table(plan, "analysis_plan.tsv")
  audits <- if (inherits(x,"compguard_audit")) list(x) else if (
    inherits(x,"compguard_multi_result")) x$compartment_audits else list(x$audit)
  if (length(audits)) {
    write_table(do.call(rbind,lapply(audits,.reference_scope_table)),"reference_scope_audit.tsv")
    manifests <- lapply(audits,function(a) a$reference_manifest)
    manifests <- manifests[!vapply(manifests,is.null,logical(1))]
    if (length(manifests)) write_table(unique(do.call(rbind,manifests)),"reference_fit_manifest.tsv")
  }
  if (inherits(x, "compguard_audit")) {
    write_table(x$flags, "audit_flags.tsv")
    settings <- list(result_class = class(x), target_lineage = x$target_lineage)
  } else {
    z <- if (inherits(x, "compguard_multi_result")) x$bulk_result else x
    write_table(z$gsea_all, "bulk_or_single_model_pathways.tsv")
    write_table(z$pathway_summary, "pathway_concordance.tsv")
    write_table(z$model_diagnostics, "model_execution.tsv")
    write_table(z$clr_stability, "clr_sensitivity.tsv")
    write_table(z$corroboration, "additional_engine_results.tsv")
    write_table(z$audit$flags, "bulk_or_single_audit_flags.tsv")
    if (inherits(x, "compguard_multi_result")) {
      write_table(x$compartment_summary, "compartment_summary.tsv")
      write_table(x$compartment_gsea, "compartment_pathways.tsv")
      flags <- lapply(names(x$compartment_audits), function(ct) {
        f <- x$compartment_audits[[ct]]$flags
        f$compartment <- rep(ct, nrow(f))
        f
      })
      if (length(flags)) write_table(do.call(rbind, flags), "compartment_audit_flags.tsv")
    }
    settings <- list(result_class = class(x), params = x$params,
      bulk_params = z$params, engine = z$gsea_engine,
      engine_configuration_code = z$calibration_status,
      calibration_assessment = "Not assessed for this run",
      selection_basis = "Existing audit rules; no performance-optimality guarantee")
  }
  dput(settings, file.path(output_dir, "run_settings.R"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  generate_audit_report(x, file.path(output_dir, "report.html"), title = title)
  writeLines(c("CompGuard analysis bundle", "",
    "Start with report.html and analysis_plan.tsv. Full pathway and diagnostic tables are exported without top-N truncation.",
    "The estimand column distinguishes whole-tissue, composition-conditional bulk and estimated target-compartment associations.",
    "The rule-based default is a reporting comparator, not a validated choice of the most accurate model.",
    "Reference checks concern the supplied metadata; they do not certify pathway recovery or null calibration.",
    "BH-adjusted P values retain the assumptions and calibration of the selected gene-set test.",
    "The RDS preserves the result and recorded settings. Re-running from raw inputs additionally requires the original input matrices and metadata."),
    file.path(output_dir, "README.txt"))
  files <- list.files(output_dir, full.names = TRUE)
  utils::write.table(data.frame(file = basename(files), bytes = file.info(files)$size,
    md5 = unname(tools::md5sum(files))), file.path(output_dir, "FILE_MANIFEST.tsv"),
    sep = "\t", quote = TRUE, row.names = FALSE)
  invisible(normalizePath(output_dir))
}
