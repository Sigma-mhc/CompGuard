#' GLS / Cholesky Block Pre-Whitened Competitive Gene Set Test (camera_gls)
#'
#' Performs a competitive gene-set test analogous to \code{\link[limma]{camera}}
#' with empirical inter-gene correlation (\code{inter.gene.cor = NA}) while
#' rigorously accounting for repeated-measures or within-donor correlation via
#' gene-specific weighted generalized least squares (GLS) and Cholesky block
#' pre-whitening.
#'
#' Unlike \code{limma::camera.default()}, which ignores \code{block} and
#' \code{correlation} arguments with an \code{"Extra arguments disregarded"}
#' warning, \code{camera_gls()} transforms both the weighted expression matrix
#' and the design matrix by the inverse Cholesky factor \eqn{R^{-T}} of the
#' compound-symmetric block correlation matrix \eqn{V = (1-\rho)I + \rho ZZ^T},
#' matching \code{\link[limma]{gls.series}} and \code{\link[limma]{fry}}
#' mathematically. Inter-gene correlation \eqn{\hat{\rho}_{\mathrm{IG}}} is
#' estimated directly on the GLS-whitened residual effects, and floored at 0
#' when \code{allow.neg.cor = FALSE} to prevent anti-conservative variance
#' inflation factors below 1.
#'
#' When \code{block = NULL}, \code{correlation = NULL}, \code{correlation <= 0},
#' or all blocks are singletons, \code{camera_gls()} cleanly dispatches to
#' \code{limma::camera()} with zero disregarded-argument warnings.
#'
#' @param v An \code{EList} (e.g., from \code{\link[limma]{voom}}), numeric
#'   expression matrix, or object accepted by \code{\link[limma]{getEAWP}}.
#' @param index Named list of integer index vectors or character gene-symbol
#'   vectors specifying gene sets.
#' @param design Numeric design matrix (samples x coefficients).
#' @param contrast Integer column index, coefficient name, or numeric contrast
#'   vector specifying the target contrast (default \code{ncol(design)}).
#' @param block Optional vector/factor of blocking IDs (e.g., patient/donor IDs)
#'   for repeated-measures correlation modeling.
#' @param correlation Optional numeric consensus within-block correlation (e.g.,
#'   from \code{\link[limma]{duplicateCorrelation}}). Clamped to
#'   \code{<= 0.99} for numerical stability.
#' @param allow.neg.cor Logical; if \code{FALSE} (default), negative estimated
#'   inter-gene correlations are floored at 0 (\code{VIF >= 1}).
#' @param sort Logical; whether to sort output by ascending two-sided p-value
#'   (default \code{TRUE}).
#'
#' @return A data frame with columns \code{NGenes}, \code{Correlation},
#'   \code{Direction}, \code{PValue}, and \code{FDR}, with gene-set names as
#'   rownames.
#' @export
#' @examples
#' ex <- simulate_compguard_example(n_genes = 200, n_samples = 24)
#' dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = ex$counts))
#' des <- stats::model.matrix(~ ex$group)
#' v <- limma::voom(dge, des, plot = FALSE)
#' idx <- limma::ids2indices(ex$pathways, rownames(v))
#' res <- camera_gls(v, index = idx, design = des, contrast = 2L)
#' head(res)
camera_gls <- function(v,
                       index,
                       design,
                       contrast = ncol(design),
                       block = NULL,
                       correlation = NULL,
                       allow.neg.cor = FALSE,
                       sort = TRUE) {
  if (!is.list(index) || length(index) == 0L) {
    stop("`index` must be a non-empty list of gene indices or symbols.", call. = FALSE)
  }

  p <- ncol(design)
  if (!is.null(block)) {
    if (length(block) != nrow(design) || anyNA(block)) stop("Invalid block length or missing IDs.")
    if (!is.null(names(block)) && !is.null(colnames(v)))
      block <- .align_patient_vector(block, nrow(design), colnames(v))
  }
  if (is.character(contrast)) {
    if (length(contrast) != 1L || !contrast %in% colnames(design)) stop("Unknown contrast name.")
    contrast <- match(contrast, colnames(design))
  }
  if (!is.numeric(contrast) || any(!is.finite(contrast)) ||
      (length(contrast) == 1L && (contrast < 1 || contrast > p || contrast != floor(contrast))) ||
      (length(contrast) != 1L && (length(contrast) != p || !any(contrast != 0))))
    stop("Invalid contrast index or vector.", call. = FALSE)
  # Clean fallback to limma::camera when no repeated-measures block correlation applies
  use_fallback <- is.null(block) ||
    is.null(correlation) ||
    !is.finite(correlation) ||
    correlation <= 0 ||
    length(unique(block)) == length(block)

  if (use_fallback) {
    return(limma::camera(
      v,
      index = index,
      design = design,
      contrast = contrast,
      inter.gene.cor = NA,
      allow.neg.cor = allow.neg.cor,
      sort = sort
    ))
  }

  rho <- min(as.numeric(correlation), 0.99)
  y_obj <- limma::getEAWP(v)
  y <- y_obj$exprs
  weights <- y_obj$weights
  G <- nrow(y)
  n <- ncol(y)
  ID <- rownames(y)
  if (is.null(ID)) ID <- as.character(seq_len(G))

  design <- as.matrix(design)
  if (nrow(design) != n) {
    stop("nrow(design) must equal ncol(v).", call. = FALSE)
  }
  if (length(block) != n) {
    stop("length(block) must equal ncol(v).", call. = FALSE)
  }
  p <- ncol(design)
  df.residual <- n - p
  if (df.residual < 1L) {
    stop("No residual degrees of freedom available for camera_gls().", call. = FALSE)
  }

  # Reorder/transform design so target contrast sits in column p
  if (is.character(contrast)) {
    contrast <- which(contrast == colnames(design))[1L]
    if (is.na(contrast)) {
      stop("Named `contrast` not found in colnames(design).", call. = FALSE)
    }
  }
  if (length(contrast) == 1L) {
    contrast <- as.integer(contrast)
    X <- if (contrast < p) {
      cbind(design[, -contrast, drop = FALSE], design[, contrast, drop = FALSE])
    } else {
      design
    }
  } else {
    X <- limma::contrastAsCoef(design, contrast, first = FALSE)$design
  }

  # Compound-symmetric block correlation matrix and upper Cholesky factor R (R^T R = V)
  blk <- as.vector(block)
  ub <- unique(blk)
  Z_blk <- matrix(blk, n, length(ub)) == matrix(ub, n, length(ub), byrow = TRUE)
  cormatrix <- Z_blk %*% (rho * t(Z_blk))
  diag(cormatrix) <- 1.0
  R <- chol(cormatrix)

  # Exact gene-wise weighted GLS / Cholesky whitening + QR orthogonal projection
  if (is.null(weights)) {
    y_w <- t(backsolve(R, t(y), transpose = TRUE))
    X_w <- backsolve(R, X, transpose = TRUE)
    qrX <- qr(X_w)
    if (qrX$rank < p) {
      stop("Whitened design matrix is rank-deficient in camera_gls().", call. = FALSE)
    }
    eff_all <- t(qr.qty(qrX, t(y_w)))
    unscaledt <- eff_all[, p]
    if (qrX$qr[p, p] < 0) unscaledt <- -unscaledt
    U_raw <- eff_all[, (p + 1L):n, drop = FALSE]
  } else {
    weights <- as.matrix(weights)
    sw <- sqrt(pmax(weights, 1e-12))
    unscaledt <- numeric(G)
    U_raw <- matrix(0, nrow = G, ncol = df.residual)
    for (g in seq_len(G)) {
      wX <- X * sw[g, ]
      wy <- y[g, ] * sw[g, ]
      wy <- backsolve(R, wy, transpose = TRUE)
      wX <- backsolve(R, wX, transpose = TRUE)
      qrX <- qr(wX)
      if (qrX$rank < p) {
        stop("Weighted whitened design matrix is rank-deficient for gene ", g, ".", call. = FALSE)
      }
      ef <- qr.qty(qrX, wy)
      unscaledt[g] <- if (qrX$qr[p, p] < 0) -ef[p] else ef[p]
      U_raw[g, ] <- ef[(p + 1L):n]
    }
  }
  names(unscaledt) <- ID
  rownames(U_raw) <- ID

  # Empirical Bayes variance moderation + GLS-whitened inter-gene correlation VIF
  sigma2 <- rowMeans(U_raw^2)
  U <- U_raw / sqrt(pmax(sigma2, 1e-8))
  sv <- limma::squeezeVar(sigma2, df = df.residual)
  modt <- unscaledt / sqrt(sv$var.post)
  df.total <- min(df.residual + sv$df.prior, G * df.residual)
  Stat <- limma::zscoreT(modt, df = df.total, approx = TRUE, method = "hill")
  df.camera <- min(df.residual, G - 2L)

  meanStat <- mean(Stat)
  varStat <- stats::var(Stat)
  nsets <- length(index)
  tab <- matrix(NA_real_, nsets, 5L)
  rownames(tab) <- names(index)
  colnames(tab) <- c("NGenes", "Correlation", "Down", "Up", "TwoSided")

  for (i in seq_len(nsets)) {
    iset <- index[[i]]
    if (is.character(iset)) iset <- which(ID %in% iset)
    iset <- iset[is.finite(iset) & iset >= 1L & iset <= G]
    m <- length(iset)
    m2 <- G - m
    if (m < 1L || m2 < 1L) {
      tab[i, ] <- c(m, NA_real_, NA_real_, NA_real_, NA_real_)
      next
    }
    StatInSet <- Stat[iset]
    if (m > 1L) {
      Uset <- U[iset, , drop = FALSE]
      vif <- m * mean(colMeans(Uset)^2)
      cor_est <- (vif - 1) / (m - 1)
    } else {
      vif <- 1.0
      cor_est <- NA_real_
    }
    tab[i, 1L] <- m
    tab[i, 2L] <- if (!allow.neg.cor && is.finite(cor_est)) max(0, cor_est) else cor_est
    if (!allow.neg.cor) vif <- max(1.0, vif)
    meanStatInSet <- mean(StatInSet)
    delta <- G / m2 * (meanStatInSet - meanStat)
    varStatPooled <- ((G - 1) * varStat - delta^2 * m * m2 / G) / (G - 2)
    if (!is.finite(varStatPooled) || varStatPooled <= 0) {
      tab[i, 3L:4L] <- c(1, 1)
    } else {
      two.sample.t <- delta / sqrt(varStatPooled * (vif / m + 1 / m2))
      tab[i, 3L] <- stats::pt(two.sample.t, df = df.camera)
      tab[i, 4L] <- stats::pt(two.sample.t, df = df.camera, lower.tail = FALSE)
    }
  }
  tab[, 5L] <- 2 * pmin(tab[, 3L], tab[, 4L])
  out <- as.data.frame(tab, stringsAsFactors = FALSE)
  out$Direction <- ifelse(out$Down < out$Up, "Down", "Up")
  out$PValue <- pmin(1, pmax(0, out$TwoSided))
  out$Down <- out$Up <- out$TwoSided <- NULL
  if (nsets > 1L) {
    out$FDR <- stats::p.adjust(out$PValue, method = "BH")
  } else {
    out$FDR <- out$PValue
  }
  if (isTRUE(sort) && nsets > 1L) {
    out <- out[order(out$PValue, na.last = TRUE), , drop = FALSE]
  }
  out
}
