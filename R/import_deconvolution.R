#' Deconvolution-Backend-Agnostic Importer for CompGuard
#'
#' Harmonizes cell-type proportion matrices (\code{P}) and optional
#' compartment-specific purified expression matrices (\code{Z_list}) exported
#' from diverse deconvolution backends into a strictly unit-typed
#' \code{"compguard_deconv"} S3 object.
#'
#' Explicitly distinguishes total-RNA fractions (\code{"P_RNA"}, e.g.,
#' BayesPrism/InstaPrism \code{theta}), cell-count fractions (\code{"P_cell"},
#' e.g., MuSiC/Bisque), signature-weighted relative fractions
#' (\code{"relative_score"}, e.g., CIBERSORTx relative mode), and unnormalized
#' absolute scores (\code{"absolute_score"}, e.g., CIBERSORTx absolute mode or
#' xCell/MCP-counter). This prevents silent mixing of incompatible simplex scales
#' in \code{\link{audit_composition}} and \code{\link{run_guarded_gsea}}.
#'
#' @param x Input deconvolution output: a BayesPrism/InstaPrism-like list
#'   (\code{theta} / \code{Z}), a MuSiC list (\code{Est.prop.weighted}), a
#'   Bisque list (\code{bulk.props}), a CIBERSORTx data.frame/matrix (optionally
#'   containing trailing \code{P-value}/\code{Correlation}/\code{RMSE}/
#'   \code{Absolute score} columns), a list with \code{P} and optional
#'   \code{Z_list}, or a plain numeric sample-by-cell-type matrix.
#' @param backend Character string naming the deconvolution backend:
#'   \code{"auto"} (default), \code{"bayesprism"}, \code{"instaprism"},
#'   \code{"cibersortx"}, \code{"music"}, \code{"bisque"}, or \code{"matrix"}.
#' @param P_type Optional explicit override of the proportion scale:
#'   \code{"P_RNA"}, \code{"P_cell"}, \code{"relative_score"}, or
#'   \code{"absolute_score"}. When \code{NULL}, inferred strictly from
#'   \code{backend} and simplex properties.
#' @param Z_list Optional named list of deconvolved compartment expression
#'   matrices (each \code{genes x samples}), or a 3D array
#'   (\code{samples x genes x celltypes} or \code{genes x samples x celltypes}).
#' @param sample_col Optional column name (e.g. \code{"Mixture"}) when \code{x}
#'   is a CIBERSORTx-style data.frame whose first column stores sample IDs.
#' @param target_compartments Optional character vector restricting which
#'   compartments in \code{Z_list} are retained.
#'
#' @return An S3 object of class \code{"compguard_deconv"} containing:
#' \describe{
#'   \item{P}{Cleaned numeric sample-by-cell-type matrix.}
#'   \item{P_type}{Strict unit classification: \code{"P_RNA"}, \code{"P_cell"},
#'     \code{"relative_score"}, or \code{"absolute_score"}.}
#'   \item{Z_list}{Named list of compartment expression matrices
#'     (\code{genes x samples}), or \code{NULL}.}
#'   \item{backend}{Resolved backend identifier.}
#'   \item{simplex_ok}{Logical; whether row sums lie within 0.05 of 1.}
#'   \item{provenance}{List of import metadata and warnings.}
#' }
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 20)
#' dec <- import_deconvolution(
#'   list(P = ex$P_RNA, Z_list = ex$Z_list),
#'   backend = "bayesprism"
#' )
#' print(dec)
import_deconvolution <- function(x,
                                 backend = c("auto", "bayesprism", "instaprism",
                                             "cibersortx", "music", "bisque", "matrix"),
                                 P_type = NULL,
                                 Z_list = NULL,
                                 sample_col = NULL,
                                 target_compartments = NULL) {
  backend <- match.arg(backend)
  notes <- character(0)
  P_raw <- NULL
  Z_extracted <- Z_list

  # Helper to normalize a 3D array or named list into genes x samples matrices
  normalize_z_list <- function(z_obj, sample_ids) {
    if (is.null(z_obj)) return(NULL)
    out <- list()
    if (is.array(z_obj) && length(dim(z_obj)) == 3L) {
      d <- dim(z_obj)
      dn <- dimnames(z_obj)
      ct_names <- if (!is.null(dn) && !is.null(dn[[3L]])) dn[[3L]] else paste0("Compartment_", seq_len(d[3L]))
      for (k in seq_len(d[3L])) {
        mat <- z_obj[, , k, drop = TRUE]
        # BayesPrism Z is samples x genes x celltypes; transpose to genes x samples
        if (!is.null(rownames(mat)) && all(sample_ids %in% rownames(mat))) {
          mat <- t(mat)
        } else if (nrow(mat) == length(sample_ids) && ncol(mat) != length(sample_ids)) {
          mat <- t(mat)
        }
        out[[ct_names[k]]] <- as.matrix(mat)
      }
    } else if (is.list(z_obj) && !is.data.frame(z_obj)) {
      if (is.null(names(z_obj)) || any(names(z_obj) == "")) {
        stop("`Z_list` must be a named list of compartment matrices.", call. = FALSE)
      }
      for (nm in names(z_obj)) {
        mat <- as.matrix(z_obj[[nm]])
        if (!is.numeric(mat)) {
          stop("Compartment matrix `", nm, "` in `Z_list` must be numeric.", call. = FALSE)
        }
        if (!is.null(rownames(mat)) && all(sample_ids %in% rownames(mat)) &&
            (is.null(colnames(mat)) || !all(sample_ids %in% colnames(mat)))) {
          mat <- t(mat)
        }
        out[[nm]] <- mat
      }
    } else if (is.matrix(z_obj) || is.data.frame(z_obj)) {
      out[["Target"]] <- as.matrix(z_obj)
    } else {
      stop("`Z_list` must be a named list of matrices or a 3D array.", call. = FALSE)
    }
    if (!is.null(target_compartments)) {
      keep <- intersect(target_compartments, names(out))
      out <- out[keep]
    }
    if (length(out) == 0L) return(NULL)
    out
  }

  # Auto-detect backend when requested
  if (backend == "auto") {
    if (is.list(x) && !is.data.frame(x)) {
      if ("Est.prop.weighted" %in% names(x)) {
        backend <- "music"
      } else if ("bulk.props" %in% names(x)) {
        backend <- "bisque"
      } else if (any(c("theta", "theta.cv", "posterior.theta_f", "Prism.res") %in% names(x))) {
        backend <- "bayesprism"
      } else if (any(c("Post.ini.ct", "map") %in% names(x))) {
        backend <- "instaprism"
      } else if ("P" %in% names(x)) {
        backend <- "matrix"
      } else {
        stop("Could not auto-detect deconvolution backend from list elements: ",
             paste(names(x), collapse = ", "), call. = FALSE)
      }
    } else if (is.data.frame(x) && any(grepl("^(mixture|p[-_. ]?value|correlation|rmse|absolute)",
                                             colnames(x), ignore.case = TRUE))) {
      backend <- "cibersortx"
    } else if (is.matrix(x) || is.data.frame(x)) {
      backend <- "matrix"
    } else {
      stop("Unsupported input object `x` for import_deconvolution().", call. = FALSE)
    }
  }

  inferred_type <- NULL

  if (backend %in% c("bayesprism", "instaprism")) {
    inferred_type <- "P_RNA"
    if (is.list(x) && !is.data.frame(x)) {
      if ("theta" %in% names(x)) {
        P_raw <- x$theta
      } else if ("P" %in% names(x)) {
        P_raw <- x$P
      } else if ("Post.ini.ct" %in% names(x) && is.list(x$Post.ini.ct) && "theta" %in% names(x$Post.ini.ct)) {
        P_raw <- t(x$Post.ini.ct$theta)
      } else {
        stop("Could not locate proportion matrix (`theta` or `P`) in ", backend, " object.", call. = FALSE)
      }
      if (is.null(Z_extracted)) {
        if ("Z_list" %in% names(x)) Z_extracted <- x$Z_list
        else if ("Z" %in% names(x)) Z_extracted <- x$Z
      }
    } else {
      P_raw <- x
    }
  } else if (backend == "music") {
    inferred_type <- "P_cell"
    P_raw <- if (is.list(x) && !is.data.frame(x) && "Est.prop.weighted" %in% names(x)) {
      x$Est.prop.weighted
    } else {
      x
    }
  } else if (backend == "bisque") {
    inferred_type <- "P_cell"
    if (is.list(x) && !is.data.frame(x) && "bulk.props" %in% names(x)) {
      # Bisque bulk.props is celltypes x samples
      P_raw <- t(as.matrix(x$bulk.props))
    } else {
      P_raw <- x
    }
  } else if (backend == "cibersortx") {
    df <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!is.null(sample_col) && sample_col %in% colnames(df)) {
      rownames(df) <- as.character(df[[sample_col]])
      df[[sample_col]] <- NULL
    } else if (!is.numeric(df[[1L]])) {
      rownames(df) <- as.character(df[[1L]])
      df[[1L]] <- NULL
    }
    has_abs <- any(grepl("absolute", colnames(df), ignore.case = TRUE))
    drop_meta <- grepl("^(p[-_. ]?value|correlation|rmse|absolute)", colnames(df), ignore.case = TRUE)
    if (any(drop_meta)) {
      notes <- c(notes, paste("Dropped CIBERSORTx summary columns:",
                              paste(colnames(df)[drop_meta], collapse = ", ")))
      df <- df[, !drop_meta, drop = FALSE]
    }
    P_raw <- as.matrix(df)
    storage.mode(P_raw) <- "numeric"
    rs_dev <- max(abs(rowSums(P_raw) - 1))
    inferred_type <- if (has_abs || rs_dev > 0.15) "absolute_score" else "relative_score"
  } else {
    # Generic matrix or list(P = ..., Z_list = ...)
    if (is.list(x) && !is.data.frame(x) && "P" %in% names(x)) {
      P_raw <- x$P
      if (is.null(Z_extracted) && "Z_list" %in% names(x)) Z_extracted <- x$Z_list
      if (is.null(P_type) && "P_type" %in% names(x)) inferred_type <- x$P_type
    } else {
      P_raw <- x
    }
  }

  P <- .clean_prop_matrix(P_raw, allow_negative = FALSE)
  if (is.null(rownames(P))) {
    rownames(P) <- paste0("S", seq_len(nrow(P)))
  }
  simplex_dev <- max(abs(rowSums(P) - 1))
  simplex_ok <- isTRUE(simplex_dev <= 0.05)

  resolved_type <- if (!is.null(P_type)) {
    match.arg(P_type, c("P_RNA", "P_cell", "relative_score", "absolute_score"))
  } else if (!is.null(inferred_type)) {
    inferred_type
  } else if (simplex_ok) {
    notes <- c(notes, "Generic simplex matrix imported without explicit P_type; defaulting to `P_RNA` (specify `P_type = 'P_cell'` if cell-count fractions).")
    "P_RNA"
  } else {
    notes <- c(notes, sprintf("Row sums deviate from 1 (max|rowSum-1|=%.3f); classified as `absolute_score`.", simplex_dev))
    "absolute_score"
  }

  if (resolved_type %in% c("P_RNA", "P_cell") && !simplex_ok) {
    warning(sprintf("Imported `%s` matrix has max|rowSum - 1| = %.3f (> 0.05); verify simplex normalization.",
                    resolved_type, simplex_dev), call. = FALSE)
  }

  Z_clean <- normalize_z_list(Z_extracted, sample_ids = rownames(P))

  structure(
    list(
      P = P,
      P_type = resolved_type,
      Z_list = Z_clean,
      backend = backend,
      simplex_ok = simplex_ok,
      simplex_dev = simplex_dev,
      provenance = list(
        n_samples = nrow(P),
        n_celltypes = ncol(P),
        celltypes = colnames(P),
        z_compartments = if (!is.null(Z_clean)) names(Z_clean) else character(0),
        notes = notes
      )
    ),
    class = "compguard_deconv"
  )
}

#' @export
print.compguard_deconv <- function(x, ...) {
  cat("CompGuard Harmonized Deconvolution Object\n")
  cat("  Backend       : ", x$backend, "\n", sep = "")
  cat("  Scale (P_type): ", x$P_type,
      sprintf(" (simplex_ok=%s, max_dev=%.4f)\n", x$simplex_ok, x$simplex_dev), sep = "")
  cat(sprintf("  Proportions P : %d samples x %d cell types (%s)\n",
              nrow(x$P), ncol(x$P), paste(utils::head(colnames(x$P), 6L), collapse = ", ")))
  if (!is.null(x$Z_list)) {
    cat("  Purified Z    : ", length(x$Z_list), " compartment(s) [",
        paste(names(x$Z_list), collapse = ", "), "]\n", sep = "")
  } else {
    cat("  Purified Z    : none\n")
  }
  if (length(x$provenance$notes) > 0L) {
    cat("  Notes         :\n")
    for (nt in x$provenance$notes) cat("    - ", nt, "\n", sep = "")
  }
  invisible(x)
}
