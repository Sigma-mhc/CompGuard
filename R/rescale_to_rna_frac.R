#' Rescale Cell-Count Proportions to Estimated Total-RNA Fractions
#'
#' Converts cell-count proportions (\code{P_cell}, e.g., from MuSiC, Bisque,
#' flow cytometry, or single-cell cell counts) into estimated total-RNA
#' fractions (\code{P_RNA_hat}) using pan-epithelial relative per-cell mRNA
#' content priors calibrated across 10 solid-tumor cohorts
#' (\code{\link{epi10_cellsize_priors}}).
#'
#' This rescaling is intended as an optional sensitivity analysis when only
#' cell-count proportions are available and matched single-cell reference
#' expression is absent. In the EPI10 leave-one-cancer-out evaluation, rescaling
#' achieved a modest gain over \code{P_cell} (median delta F1 = +0.042, 6/10
#' cancers improved) while remaining below unadjusted \code{Whole_Raw} on
#' average across all 10 cohorts (mean delta F1 = -0.029); it is therefore opt-in rather than enabled by
#' default in \code{\link{run_guarded_gsea}}.
#'
#' @param P_cell Numeric matrix or data.frame of sample-by-cell-type cell-count
#'   proportions (must be finite and non-negative).
#' @param lineage_map Optional named character vector mapping column names of
#'   \code{P_cell} to canonical lineages in \code{priors$lineage}. Unspecified
#'   columns are automatically matched via \code{\link{compguard_lineage_dict}}.
#' @param priors Optional data.frame with columns \code{lineage} and
#'   \code{s_global}. All \code{s_global} values must be strictly positive and
#'   finite, and \code{lineage} entries must be unique. Defaults to
#'   \code{\link{epi10_cellsize_priors}}.
#' @param default_scale Numeric fallback prior for unmapped cell types
#'   (default \code{1.0}; must be strictly positive and finite).
#' @param normalize Logical; if \code{TRUE} (default), rows are re-normalized
#'   to sum to 1.
#' @param return_details Logical; if \code{TRUE}, returns a list containing
#'   \code{P_RNA_hat} and a mapping audit table \code{mapping}. If \code{FALSE}
#'   (default), returns the rescaled numeric matrix directly with attribute
#'   \code{"compguard_mapping"}.
#'
#' @return A numeric matrix of estimated RNA fractions (same dimensions and
#'   dimnames as \code{P_cell}), or a list when \code{return_details = TRUE}.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 20)
#' res <- rescale_to_rna_frac(ex$P_cell, return_details = TRUE)
#' print(res$mapping)
#' head(res$P_RNA_hat)
rescale_to_rna_frac <- function(P_cell,
                                lineage_map = NULL,
                                priors = NULL,
                                default_scale = 1.0,
                                normalize = TRUE,
                                return_details = FALSE) {
  P <- .clean_prop_matrix(P_cell, allow_negative = FALSE)

  if (!is.numeric(default_scale) || length(default_scale) != 1L ||
      !is.finite(default_scale) || default_scale <= 0) {
    stop("`default_scale` must be a single strictly positive finite number.", call. = FALSE)
  }

  if (is.null(priors)) {
    priors <- epi10_cellsize_priors
  }
  if (!is.data.frame(priors) || !all(c("lineage", "s_global") %in% colnames(priors))) {
    stop("`priors` must be a data.frame containing columns `lineage` and `s_global`.",
         call. = FALSE)
  }
  if (any(is.na(priors$lineage)) || anyDuplicated(priors$lineage)) {
    stop("`priors$lineage` must contain unique non-NA lineage names.", call. = FALSE)
  }
  if (!is.numeric(priors$s_global) || any(!is.finite(priors$s_global)) ||
      any(priors$s_global <= 0)) {
    stop("`priors$s_global` must contain strictly positive finite values.", call. = FALSE)
  }

  raw_types <- colnames(P)
  state_cols <- .detect_state_columns(raw_types)
  mapped <- .map_celltypes_to_lineages(raw_types, lineage_map = lineage_map)
  s_lookup <- stats::setNames(priors$s_global, priors$lineage)

  scales <- rep(default_scale, length(raw_types))
  names(scales) <- raw_types
  matched_flag <- rep(FALSE, length(raw_types))
  status_vec <- rep("Unmapped", length(raw_types))

  for (i in seq_along(raw_types)) {
    lin <- mapped[i]
    if (raw_types[i] %in% state_cols && (is.null(lineage_map) || !(raw_types[i] %in% names(lineage_map)))) {
      status_vec[i] <- "Unresolved_State"
    } else if (!is.na(lin) && lin %in% names(s_lookup)) {
      scales[i] <- unname(s_lookup[lin])
      matched_flag[i] <- TRUE
      status_vec[i] <- unname(lin)
    }
  }

  if (any(status_vec == "Unresolved_State")) {
    warning("Detected unresolved cell-state/proliferation column(s): ",
            paste(raw_types[status_vec == "Unresolved_State"], collapse = ", "),
            ". Collapse state columns into parent lineages before rescaling or adjustment.",
            call. = FALSE)
  }
  if (any(status_vec == "Unmapped")) {
    warning("Unmapped cell-type column(s) fell back to `default_scale = ", default_scale, "`: ",
            paste(raw_types[status_vec == "Unmapped"], collapse = ", "),
            ". Supply `lineage_map` to map them explicitly.",
            call. = FALSE)
  }

  P_hat <- sweep(P, 2L, scales, "*")
  if (isTRUE(normalize)) {
    rs <- rowSums(P_hat)
    if (any(rs <= 1e-12)) {
      stop("One or more rows sum to zero after rescaling and cannot be normalized.", call. = FALSE)
    }
    P_hat <- P_hat / rs
  }
  dimnames(P_hat) <- dimnames(P)

  mapping_df <- data.frame(
    column = raw_types,
    canonical_lineage = status_vec,
    scale_s = unname(scales),
    matched_prior = matched_flag,
    stringsAsFactors = FALSE
  )
  attr(P_hat, "compguard_mapping") <- mapping_df

  if (isTRUE(return_details)) {
    return(list(P_RNA_hat = P_hat, mapping = mapping_df))
  }
  P_hat
}
