#' Diagnostic Visualizations for CompGuard Audits and Guarded GSEA
#'
#' Generates publication-ready \pkg{ggplot2} diagnostic plots from either a
#' \code{"compguard_result"} or \code{"compguard_audit"} object:
#' \describe{
#'   \item{concordance}{Scatter plot comparing \code{Whole_Raw} NES against the
#'     primary comparator NES, colored by objective concordance class.}
#'   \item{clr_sensitivity}{Range strip showing NES drift and significance
#'     instability across the CLR pseudocount grid (\code{eps = 1e-4, 1e-3, 1e-2}).}
#'   \item{collinearity}{Bar chart of per-cell-type conditional correlation with
#'     the binary group contrast annotated with \code{R2_cond}, \code{VIF_cond},
#'     QR rank, and \code{df_ratio}.}
#' }
#'
#' @param x An object of class \code{"compguard_result"} or
#'   \code{"compguard_audit"}.
#' @param type Character string specifying plot type: \code{"concordance"}
#'   (default for \code{compguard_result}), \code{"clr_sensitivity"}, or
#'   \code{"collinearity"} (default for \code{compguard_audit}).
#' @param top_n Integer number of top pathways to display in
#'   \code{"clr_sensitivity"} (default \code{15L}).
#'
#' @return A \code{ggplot} object.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 250, n_samples = 20)
#' res <- run_guarded_gsea(ex$counts, ex$group, P = ex$P_cell,
#'                         P_type = "P_cell", Z_epi = ex$Z_epi,
#'                         ref_meta = ex$ref_meta,
#'                         pathways = ex$pathways, n_perm_simple = 1000L)
#' p1 <- plot_comp_audit(res, type = "concordance")
#' p2 <- plot_comp_audit(res, type = "collinearity")
plot_comp_audit <- function(x,
                            type = c("concordance", "clr_sensitivity", "collinearity"),
                            top_n = 15L) {
  if (inherits(x, "compguard_audit")) {
    type <- "collinearity"
    audit_obj <- x
  } else if (inherits(x, "compguard_result")) {
    type <- match.arg(type)
    audit_obj <- x$audit
  } else {
    stop("`x` must be a `compguard_result` or `compguard_audit` object.", call. = FALSE)
  }

  tier_cols <- c(
    Concordant = "#1B7837",
    Adjusted_only = "#2166AC",
    Raw_only = "#D95F02",
    Direction_conflict = "#B2182B",
    Single_model = "#7570B3",
    Not_significant = "#BDBDBD"
  )

  if (type == "concordance") {
    df <- x$pathway_summary
    df$label <- sub("^HALLMARK_", "", df$pathway)
    x_col <- if ("stat_Raw" %in% colnames(df)) "stat_Raw" else "NES_Raw"
    y_col <- if ("stat_Primary" %in% colnames(df)) "stat_Primary" else "NES_Primary"
    st_lbl <- if (!is.null(x$stat_type) && identical(x$stat_type, "signed_z")) "Signed Z" else "NES"
    sub_title <- if (!is.null(audit_obj)) {
      sprintf("Audit: %s | Ref: %s | R2_cond=%.2f (VIF=%.2f) | df=%d/%d | Primary: %s",
              audit_obj$status, x$reference_status, audit_obj$metrics$R2_cond,
              audit_obj$metrics$VIF_cond, audit_obj$metrics$df_adj,
              audit_obj$metrics$df_raw, x$primary_model)
    } else {
      paste("Primary model:", x$primary_model)
    }
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], color = tier)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey50", linewidth = 0.5) +
      ggplot2::geom_point(size = 2.6, alpha = 0.88) +
      ggplot2::scale_color_manual(values = tier_cols, drop = FALSE, name = "Concordance Class") +
      ggplot2::labs(
        title = "CompGuard Pathway Concordance",
        subtitle = sub_title,
        x = paste0("Unadjusted Bulk ", st_lbl, " (Whole_Raw)"),
        y = paste0("Primary Comparator ", st_lbl, " (", x$primary_model, ")")
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    return(p)
  }

  if (type == "clr_sensitivity") {
    clr_df <- x$clr_stability
    clr_df <- clr_df[is.finite(clr_df$clr_nes_range), , drop = FALSE]
    if (nrow(clr_df) == 0L) {
      stop("No multi-epsilon CLR results available to plot.", call. = FALSE)
    }
    clr_df <- clr_df[order(-clr_df$clr_nes_range), , drop = FALSE]
    clr_df <- utils::head(clr_df, as.integer(top_n))
    clr_df$label <- factor(
      sub("^HALLMARK_", "", clr_df$pathway),
      levels = rev(sub("^HALLMARK_", "", clr_df$pathway))
    )
    clr_df$status <- ifelse(clr_df$clr_eps_unstable, "Call/Sign Unstable", "Call Stable")

    p <- ggplot2::ggplot(clr_df, ggplot2::aes(y = label, color = status)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.4) +
      ggplot2::geom_segment(
        ggplot2::aes(x = clr_nes_min, xend = clr_nes_max, yend = label),
        linewidth = 1.1
      ) +
      ggplot2::geom_point(ggplot2::aes(x = clr_nes_min), size = 2.4) +
      ggplot2::geom_point(ggplot2::aes(x = clr_nes_max), size = 2.4) +
      ggplot2::scale_color_manual(
        values = c("Call/Sign Unstable" = "#B2182B", "Call Stable" = "#4575B4"),
        name = "CLR Sensitivity"
      ) +
      ggplot2::labs(
        title = "CLR Pseudocount Sensitivity",
        subtitle = paste("Grid eps:", paste(x$params$clr_eps_grid, collapse = ", ")),
        x = "NES Range Across CLR Pseudocount Grid",
        y = NULL
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
    return(p)
  }

  # type == "collinearity"
  if (is.null(audit_obj) || length(audit_obj$celltype_cors) == 0L) {
    stop("No composition audit correlations available (was `P` supplied?).", call. = FALSE)
  }
  cors <- audit_obj$celltype_cors
  df_c <- data.frame(
    cell_type = names(cors),
    cor_group = as.numeric(cors),
    stringsAsFactors = FALSE
  )
  df_c <- df_c[is.finite(df_c$cor_group), , drop = FALSE]
  df_c <- df_c[order(df_c$cor_group), , drop = FALSE]
  df_c$cell_type <- factor(df_c$cell_type, levels = df_c$cell_type)
  df_c$direction <- ifelse(df_c$cor_group >= 0, "Enriched in Positive Group", "Depleted in Positive Group")

  sub_t <- sprintf("Status: %s | R2_cond=%.3f (VIF=%.2f) | rank=%d | df=%d/%d (ratio=%.2f)",
                   audit_obj$status, audit_obj$metrics$R2_cond,
                   audit_obj$metrics$VIF_cond, audit_obj$metrics$rank_adj,
                   audit_obj$metrics$df_adj, audit_obj$metrics$df_raw,
                   audit_obj$metrics$df_ratio)
  ggplot2::ggplot(df_c, ggplot2::aes(x = cell_type, y = cor_group, fill = direction)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(
      values = c("Enriched in Positive Group" = "#D6604D",
                 "Depleted in Positive Group" = "#4393C3"),
      name = NULL
    ) +
    ggplot2::labs(
      title = "Conditional Cell-Type Collinearity with Group Contrast",
      subtitle = sub_t,
      x = NULL,
      y = if (isTRUE(audit_obj$metrics$paired)) "Partial Correlation (given patient)" else "Pearson Correlation with Group"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
