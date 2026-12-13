#' Generate a Self-Contained HTML Audit Report for CompGuard Results
#'
#' Writes a clean, zero-dependency HTML5 diagnostic report summarizing
#' pre-flight identifiability flags, collinearity and rank metrics, reference
#' donor balance, pathway concordance tiers, CLR pseudocount stability, and
#' (for multi-compartment runs) cross-compartment FDR and leakage warnings.
#'
#' @param x An object of class \code{"compguard_audit"},
#'   \code{"compguard_result"}, or \code{"compguard_multi_result"}.
#' @param output_file Character path to write the HTML report (default
#'   \code{tempfile(fileext = ".html")}).
#' @param title Character report title.
#' @param top_n Integer number of top pathways to display (default \code{25L}).
#'
#' @return Invisibly returns the normalized path to \code{output_file}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 20)
#' aud <- audit_composition(ex$P_RNA, ex$group, ref_meta = ex$ref_meta)
#' f <- generate_audit_report(aud, output_file = tempfile(fileext = ".html"))
#' file.exists(f)
generate_audit_report <- function(x,
                                  output_file = tempfile(fileext = ".html"),
                                  title = "CompGuard Pathway Analysis and Interpretation Report",
                                  top_n = 25L) {
  if (!inherits(x, c("compguard_audit", "compguard_result", "compguard_multi_result"))) {
    stop("`x` must be a `compguard_audit`, `compguard_result`, or `compguard_multi_result` object.",
         call. = FALSE)
  }

  esc <- function(s) {
    s <- as.character(s)
    s[is.na(s)] <- "NA"
    s <- gsub("&", "&amp;", s, fixed = TRUE)
    s <- gsub("<", "&lt;", s, fixed = TRUE)
    s <- gsub(">", "&gt;", s, fixed = TRUE)
    s
  }

  badge_html <- function(val) {
    v <- as.character(val)
    cls <- switch(
      v,
      PASS = "b-pass",
      VERIFIED_REFERENCE = "b-pass",
      CAUTION = "b-caut",
      CAUTION_BULK_AVG_PROXY = "b-caut",
      GUARD = "b-guard",
      FALLBACK_RAW_UNDER_GUARD = "b-guard",
      FALLBACK_RAW_LOW_ABUNDANCE_TARGET = "b-guard",
      "b-na"
    )
    sprintf("<span class='badge %s'>%s</span>", cls, esc(if (v == "VERIFIED_REFERENCE") "REFERENCE_CHECKS_PASSED" else v))
  }

  df_to_table <- function(df) {
    if (is.null(df) || nrow(df) == 0L) return("<p class='muted'>No records.</p>")
    hdr <- paste0("<tr>", paste(sprintf("<th>%s</th>", esc(colnames(df))), collapse = ""), "</tr>")
    rows <- vapply(seq_len(nrow(df)), function(i) {
      cells <- vapply(seq_len(ncol(df)), function(j) {
        val <- df[i, j]
        txt <- if (is.numeric(val)) sprintf("%.4g", val) else as.character(val)
        if (colnames(df)[j] %in% c("severity", "audit_status", "reference_status", "target_abundance_status")) {
          sprintf("<td>%s</td>", badge_html(txt))
        } else {
          sprintf("<td>%s</td>", esc(txt))
        }
      }, character(1))
      paste0("<tr>", paste(cells, collapse = ""), "</tr>")
    }, character(1))
    paste0("<table><thead>", hdr, "</thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table>")
  }

  body_parts <- c(
    "<h2>Analysis Plan and Next Steps</h2>",
    "<p>The plan links each model to its execution status and biological estimand. The default comparator follows the audit rules. Reference-check eligibility describes the supplied metadata.</p>",
    df_to_table(summarize_analysis_plan(x)[, c("compartment", "model", "execution_status", "estimand", "next_step"), drop = FALSE]),
    "<p class='muted'>Pathway ranking, significant-call recovery and null calibration are separate endpoints. Inspect engine assumptions and directional conflicts when interpreting calls.</p>"
  )

  if (inherits(x, "compguard_audit")) {
    m <- x$metrics
    body_parts <- c(
      body_parts,
      sprintf("<div class='kpi-grid'>
        <div class='kpi'><div class='k-lbl'>Overall Status</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>Reference Status</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>Target Abundance</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>Conditional R&sup2; / VIF</div><div class='k-val'>%.3f / %.2f</div></div>
        <div class='kpi'><div class='k-lbl'>Residual df</div><div class='k-val'>%d / %d</div></div>
      </div>",
              badge_html(x$status), badge_html(x$reference_status),
              badge_html(x$target_abundance_status), m$R2_cond, m$VIF_cond, m$df_adj, m$df_raw),
      sprintf("<p><strong>Target compartment:</strong> %s &nbsp;|&nbsp; <strong>Estimand scope:</strong> %s &nbsp;|&nbsp; <strong>Audit routing rule:</strong> <code>%s</code></p>",
              esc(if (is.null(x$target_lineage)) "Bulk-wide" else x$target_lineage),
              esc(x$covariate_estimand_scope), esc(x$recommended_strategy)),
      "<h2>Pre-Flight Audit Flags</h2>",
      df_to_table(x$flags)
    )
  } else if (inherits(x, "compguard_result")) {
    m <- x$audit$metrics
    body_parts <- c(
      body_parts,
      sprintf("<div class='kpi-grid'>
        <div class='kpi'><div class='k-lbl'>Default Comparator</div><div class='k-val'><code>%s</code></div></div>
        <div class='kpi'><div class='k-lbl'>Routing Status</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>GSEA Engine</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>Conditional R&sup2; (VIF)</div><div class='k-val'>%.3f (%.2f)</div></div>
        <div class='kpi'><div class='k-lbl'>Reference Status</div><div class='k-val'>%s</div></div>
      </div>",
              esc(x$primary_model), badge_html(x$primary_status),
              esc(x$gsea_engine), m$R2_cond, m$VIF_cond, badge_html(x$reference_status)),
      sprintf("<p><strong>Test assumptions:</strong> %s &nbsp;|&nbsp; <strong>Statistic type:</strong> %s</p>",
              esc(.compguard_engine_label(x$gsea_engine)), esc(x$stat_type)),
      "<h2>Pre-Flight Audit Flags</h2>",
      df_to_table(x$audit$flags),
      "<h2>Model Execution Diagnostics</h2>",
      df_to_table(x$model_diagnostics),
      sprintf("<h2>Top %d Pathway Concordance Summary</h2>", as.integer(top_n)),
      df_to_table(utils::head(x$pathway_summary[, intersect(
        c("pathway", "tier", "stat_Raw", "padj_Raw", "stat_Primary", "padj_Primary",
          "transform_sensitive", "concordant_and_stable"),
        colnames(x$pathway_summary)
      ), drop = FALSE], as.integer(top_n)))
    )
  } else {
    body_parts <- c(
      body_parts,
      sprintf("<div class='kpi-grid'>
        <div class='kpi'><div class='k-lbl'>Bulk Default Comparator</div><div class='k-val'><code>%s</code></div></div>
        <div class='kpi'><div class='k-lbl'>GSEA Engine</div><div class='k-val'>%s</div></div>
        <div class='kpi'><div class='k-lbl'>Compartments Audited</div><div class='k-val'>%d</div></div>
        <div class='kpi'><div class='k-lbl'>Leakage-Flagged Calls</div><div class='k-val'>%d</div></div>
      </div>",
              esc(x$bulk_result$primary_model), esc(x$gsea_engine),
              nrow(x$compartment_summary), sum(x$compartment_summary$n_leakage_flagged, na.rm = TRUE)),
      "<h2>Compartment-Level Audit &amp; Multiplicity Summary</h2>",
      df_to_table(x$compartment_summary),
      sprintf("<h2>Top %d Compartment Pathway Calls (Global BH-Adjusted P Values)</h2>", as.integer(top_n)),
      if (nrow(x$compartment_gsea) > 0L) {
        ord <- x$compartment_gsea[order(x$compartment_gsea$padj_global), , drop = FALSE]
        df_to_table(utils::head(ord[, intersect(
          c("compartment", "pathway", "stat", "pval", "padj", "padj_global",
            "target_median_share", "leakage_risk_flag"),
          colnames(ord)
        ), drop = FALSE], as.integer(top_n)))
      } else {
        "<p class='muted'>No compartment-specific Z matrices were executed.</p>"
      }
    )
  }

  html <- paste0(
    "<!DOCTYPE html><html lang='en'><head><meta charset='UTF-8'><title>", esc(title), "</title>",
    "<style>",
    "body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Arial,sans-serif;max-width:1160px;margin:28px auto;padding:0 20px;color:#0f172a;background:#fff;line-height:1.5;}",
    "h1{font-size:22px;border-bottom:2px solid #0f172a;padding-bottom:8px;margin-bottom:18px;}",
    "h2{font-size:16px;color:#1e293b;margin-top:26px;border-left:4px solid #1d4ed8;padding-left:10px;}",
    ".kpi-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px;margin:16px 0;}",
    ".kpi{background:#f8fafc;border:1px solid #cbd5e1;border-radius:6px;padding:10px 14px;}",
    ".k-lbl{font-size:11px;text-transform:uppercase;color:#64748b;font-weight:700;letter-spacing:0.4px;}",
    ".k-val{font-size:16px;font-weight:700;margin-top:4px;color:#0f172a;}",
    "table{width:100%;border-collapse:collapse;font-size:12.5px;margin:10px 0 20px;}",
    "th{background:#f1f5f9;text-align:left;padding:7px 9px;border-top:2px solid #0f172a;border-bottom:1px solid #94a3b8;font-weight:700;}",
    "td{padding:6px 9px;border-bottom:1px solid #e2e8f0;vertical-align:top;overflow-wrap:anywhere;}",
    "tr:nth-child(even){background:#f8fafc;}",
    ".badge{display:inline-block;padding:2px 7px;border-radius:4px;font-size:11px;font-weight:700;}",
    ".b-pass{background:#ccfbf1;color:#0f766e;}.b-caut{background:#fef3c7;color:#b45309;}",
    ".b-guard{background:#fee2e2;color:#b91c1c;}.b-na{background:#e2e8f0;color:#475569;}",
    ".muted{color:#64748b;font-style:italic;}code{background:#f1f5f9;padding:1px 5px;border-radius:3px;}",
    "</style></head><body>",
    "<h1>", esc(title), "</h1>",
    paste(body_parts, collapse = "\n"),
    "<p class='muted'>Generated by CompGuard ", as.character(utils::packageVersion("CompGuard")), " on ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "</p>",
    "</body></html>"
  )

  dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
  writeLines(html, con = output_file, useBytes = TRUE)
  invisible(normalizePath(output_file, mustWork = FALSE))
}
