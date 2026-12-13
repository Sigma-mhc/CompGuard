#' Equal-Weight, Organ-System-Balanced, and GLOBOCAN-Weighted Benchmark Summary
#'
#' Aggregates per-cancer benchmark metrics (e.g., Signed F1, continuous Spearman
#' correlation, or direction-flip rates) across three complementary weighting
#' schemes side-by-side to prevent both small-cohort distortion and
#' majority-cancer dominance:
#' \enumerate{
#'   \item \strong{Equal-weight}: arithmetic mean across evaluable cancers.
#'   \item \strong{Organ-system-balanced}: mean first within each organ system,
#'     then equal weight across organ systems.
#'   \item \strong{GLOBOCAN-2022 incidence-weighted}: weighted by locked
#'     histology-adjusted global incidence counts
#'     (\code{\link{pan_cancer_incidence}}), accompanied by leave-one-cancer-out
#'     (LOCO) range sensitivity.
#' }
#'
#' By default (\code{stratify_by_tier = TRUE}), summaries are strictly
#' stratified between \code{TierA_Tumor_vs_Normal} and
#' \code{TierB_Within_Tumor_Subtype} contrasts so heterogeneous contrast regimes
#' are never silently pooled.
#'
#' @param df Data frame with at least columns \code{cancer}, a grouping/strategy
#'   column (default \code{"strategy"}), and a numeric metric column (default
#'   \code{"value"}).
#' @param metric_col Character name of the numeric metric column.
#' @param group_cols Character vector of grouping columns (e.g.
#'   \code{c("strategy", "engine")}).
#' @param incidence_table Optional data frame matching
#'   \code{\link{pan_cancer_incidence}} (must contain \code{cancer},
#'   \code{organ_system}, \code{est_histology_cases}, and
#'   \code{contrast_tier}). Defaults to built-in \code{pan_cancer_incidence}.
#' @param stratify_by_tier Logical; if \code{TRUE} (default), summarizes
#'   \code{TierA_Tumor_vs_Normal} and \code{TierB_Within_Tumor_Subtype}
#'   separately before optionally reporting an \code{"All_Combined"} row.
#' @param include_combined Logical; whether to also include an explicit
#'   \code{"All_Combined"} summary row when \code{stratify_by_tier = TRUE}
#'   (default \code{FALSE}).
#'
#' @return A data frame containing \code{contrast_tier}, \code{group_cols},
#'   \code{n_cancers_eval}, \code{n_organ_systems}, \code{mean_equal},
#'   \code{mean_organ_balanced}, \code{mean_globocan_weighted},
#'   \code{globocan_loco_min}, and \code{globocan_loco_max}.
#' @export
#' @examples
#' df <- data.frame(
#'   cancer = c("LUAD", "BRCA", "COAD", "PRAD", "PAAD", "GBM"),
#'   strategy = rep("Deconv_Z", 6),
#'   f1 = c(0.60, 0.75, 0.73, 0.60, 0.91, 0.95)
#' )
#' summarize_weighted_benchmark(df, metric_col = "f1", group_cols = "strategy")
summarize_weighted_benchmark <- function(df,
                                         metric_col = "value",
                                         group_cols = "strategy",
                                         incidence_table = NULL,
                                         stratify_by_tier = TRUE,
                                         include_combined = FALSE) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data.frame.", call. = FALSE)
  }
  req <- c("cancer", metric_col, group_cols)
  miss <- setdiff(req, colnames(df))
  if (length(miss) > 0L) {
    stop("Missing required column(s) in `df`: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  if (is.null(incidence_table)) {
    incidence_table <- pan_cancer_incidence
  }
  inc_req <- c("cancer", "organ_system", "est_histology_cases", "contrast_tier")
  if (!all(inc_req %in% colnames(incidence_table))) {
    stop("`incidence_table` must contain: ", paste(inc_req, collapse = ", "), call. = FALSE)
  }

  # Prefer exact codes. Map TCGA aliases only if the supplied table lacks them.
  inc_use <- incidence_table[, inc_req, drop = FALSE]
  inc_use$cancer <- as.character(inc_use$cancer)
  if (anyDuplicated(inc_use$cancer)) stop("Duplicate cancer codes in incidence_table.")
  for (code in c("LAML", "DLBC")) {
    key <- if (code == "LAML") "AML" else "DLBCL"
    if (!(code %in% inc_use$cancer) && key %in% inc_use$cancer) {
      alias <- inc_use[inc_use$cancer == key, , drop = FALSE]
      alias$cancer <- code
      inc_use <- rbind(inc_use, alias)
    }
  }
  df$cancer <- as.character(df$cancer)
  df$.cg_order <- seq_len(nrow(df))
  # Avoid .x/.y suffix collision if df already contains organ_system / contrast_tier / est_histology_cases
  drop_dup <- intersect(setdiff(inc_req, "cancer"), colnames(df))
  df_clean <- if (length(drop_dup) > 0L) df[, setdiff(colnames(df), drop_dup), drop = FALSE] else df
  merged <- merge(
    df_clean,
    inc_use,
    by = "cancer",
    all.x = TRUE,
    sort = FALSE
  )
  merged <- merged[order(merged$.cg_order), , drop = FALSE]
  merged$.cg_order <- NULL
  for (field in intersect(c("contrast_tier", "organ_system"), names(df))) {
    original <- as.character(df[[field]])
    use <- !is.na(original) & nzchar(trimws(original))
    merged[[field]] <- as.character(merged[[field]])
    merged[[field]][use] <- original[use]
  }
  if (isTRUE(stratify_by_tier)) {
    merged$contrast_tier <- as.character(merged$contrast_tier)
    merged$contrast_tier[is.na(merged$contrast_tier) | !nzchar(trimws(merged$contrast_tier))] <- "Unassigned"
  }
  unmapped <- unique(merged$cancer[is.na(merged$est_histology_cases)])
  if (length(unmapped) > 0L) {
    warning("Cancer code(s) absent from incidence_table will be excluded from GLOBOCAN weighting: ",
            paste(unmapped, collapse = ", "), call. = FALSE)
  }

  calc_block <- function(sub_df, tier_label) {
    grp_key <- interaction(sub_df[, group_cols, drop = FALSE], drop = TRUE, sep = "||")
    splits <- split(sub_df, grp_key)
    rows <- lapply(splits, function(g_df) {
      valid <- g_df[is.finite(g_df[[metric_col]]), , drop = FALSE]
      n_eval <- nrow(valid)
      if (n_eval == 0L) {
        out_row <- g_df[1L, group_cols, drop = FALSE]
        out_row$contrast_tier <- tier_label
        out_row$n_cancers_eval <- 0L
        out_row$n_organ_systems <- 0L
        out_row$mean_equal <- NA_real_
        out_row$mean_organ_balanced <- NA_real_
        out_row$mean_globocan_weighted <- NA_real_
        out_row$globocan_loco_min <- NA_real_
        out_row$globocan_loco_max <- NA_real_
        return(out_row)
      }
      vals <- valid[[metric_col]]
      mean_eq <- mean(vals)

      # Organ-system balanced mean
      has_org <- !is.na(valid$organ_system)
      if (any(has_org)) {
        org_means <- tapply(vals[has_org], valid$organ_system[has_org], mean)
        mean_org <- mean(org_means)
        n_org <- length(org_means)
      } else {
        mean_org <- NA_real_
        n_org <- 0L
      }

      # GLOBOCAN incidence-weighted mean + LOCO range
      has_w <- is.finite(valid$est_histology_cases) & valid$est_histology_cases > 0
      if (any(has_w)) {
        vw <- vals[has_w]
        ww <- valid$est_histology_cases[has_w]
        mean_glob <- sum(vw * ww) / sum(ww)
        if (length(vw) >= 2L) {
          loco <- vapply(seq_along(vw), function(k) {
            sum(vw[-k] * ww[-k]) / sum(ww[-k])
          }, numeric(1))
          loco_min <- min(loco)
          loco_max <- max(loco)
        } else {
          loco_min <- mean_glob
          loco_max <- mean_glob
        }
      } else {
        mean_glob <- NA_real_
        loco_min <- NA_real_
        loco_max <- NA_real_
      }

      out_row <- valid[1L, group_cols, drop = FALSE]
      out_row$contrast_tier <- tier_label
      out_row$n_cancers_eval <- as.integer(n_eval)
      out_row$n_organ_systems <- as.integer(n_org)
      out_row$mean_equal <- mean_eq
      out_row$mean_organ_balanced <- mean_org
      out_row$mean_globocan_weighted <- mean_glob
      out_row$globocan_loco_min <- loco_min
      out_row$globocan_loco_max <- loco_max
      out_row
    })
    do.call(rbind, rows)
  }

  res_list <- list()
  if (isTRUE(stratify_by_tier)) {
    tiers <- sort(unique(stats::na.omit(merged$contrast_tier)))
    for (tr in tiers) {
      res_list[[tr]] <- calc_block(merged[!is.na(merged$contrast_tier) & merged$contrast_tier == tr, , drop = FALSE], tr)
    }
    if (isTRUE(include_combined)) {
      res_list[["All_Combined"]] <- calc_block(merged, "All_Combined")
    }
  } else {
    res_list[["All_Combined"]] <- calc_block(merged, "All_Combined")
  }

  out <- do.call(rbind, res_list)
  rownames(out) <- NULL
  col_ord <- c("contrast_tier", group_cols, "n_cancers_eval", "n_organ_systems",
               "mean_equal", "mean_organ_balanced", "mean_globocan_weighted",
               "globocan_loco_min", "globocan_loco_max")
  out[, col_ord, drop = FALSE]
}
