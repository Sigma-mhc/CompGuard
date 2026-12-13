#!/usr/bin/env Rscript
# ==============================================================================
# Pan-Organ Independent Second-Backend Validation (v2 - Audit-Hardened):
#   1. Unified full-gene CPM normalization on BOTH signature S and mixture Y
#      before post-hoc normalized NNLS (fixing CPM denominator asymmetry).
#   2. Two TCA arms (refit_W = FALSE, zero stale cache):
#        (a) TCA_Z_NNLS        using cross-fitted unified-CPM NNLS W_use
#        (b) TCA_Z_Oracle_PRNA using true P_RNA W_use (disentangles proportion
#            estimation error from tensor expression reconstruction error)
#   3. Exact unified R5-WP2 truth & bulk baseline pipeline:
#        - Frozen Hallmark RDS (no live msigdbr dependency)
#        - Exact per-matrix min_count = 10 filter + voom + 2-pass duplicateCorrelation
#          with donor/patient_id fallback (fixes COAD repeated donor!)
#        - fgseaMultilevel(eps = 0, nPermSimple = 5000, seed = 42), fry, camera_gls
#   4. Observable (zero-truth) CompGuard variance-shrinkage diagnostic:
#        - z_var_ratio_bulk = median_g(Var(Z_g) / Var(X_tca_bulk_g)) on identical
#          genes, identical matched samples, identical log2(CPM+1) scale,
#          evaluated at pre-fixed CompGuard threshold < 0.20 (no refitting).
#        - Retrospective z_var_ratio_truth_retro kept separate and explicitly labelled.
#   5. Full reproducibility exports: results TSV, per-pathway TSV.GZ, 2x2 diagnostic
#      confusion TSV, input SHA-256 manifest, and environment lockfile.
# ==============================================================================

parse_args <- function(args) {
  cfg <- list(
    cohort_root  = path.expand("~/ccRCC_FM_Readout/results/route2_revision_r5_20261209/wp1_cohorts"),
    hallmark_rds = path.expand("~/ccRCC_FM_Readout/CompGuard_R5R3_20261213_013312/Validation/AML_history_linux/frozen_7_5_1_Hallmarks.rds"),
    out_dir      = path.expand("~/ccRCC_FM_Readout/nc_second_backend_20261213/v2_out"),
    r_lib        = path.expand("~/ccRCC_FM_Readout/nc_second_backend_20261213/R_lib"),
    ncores       = min(16L, parallel::detectCores()),
    cohorts      = "LUAD_Core,STAD,COAD_Extended,GBM_CNS,AML,LBCL",
    no_cache     = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--no-cache") { cfg$no_cache <- TRUE; i <- i + 1L; next }
    if (i < length(args) && startsWith(a, "--")) {
      k <- gsub("-", "_", sub("^--", "", a))
      if (k %in% names(cfg)) cfg[[k]] <- if (k == "ncores") as.integer(args[i + 1L]) else args[i + 1L]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  cfg
}

cfg <- parse_args(commandArgs(trailingOnly = TRUE))
if (dir.exists(cfg$r_lib)) .libPaths(c(cfg$r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(limma)
  library(edgeR)
  library(fgsea)
  library(nnls)
  library(TCA)
  library(CompGuard)
})

set.seed(42)
dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
cache_dir <- file.path(cfg$out_dir, "tca_v2_caches")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(cfg$hallmark_rds))
HALLMARKS <- readRDS(cfg$hallmark_rds)
stopifnot(is.list(HALLMARKS), length(HALLMARKS) == 50L)

sha256_file <- function(p) {
  out <- tryCatch(system2("sha256sum", shQuote(p), stdout = TRUE), error = function(e) "")
  if (length(out) > 0L && nzchar(out[1])) strsplit(trimws(out[1]), "\\s+")[[1]][1] else NA_character_
}

message(sprintf("[TCA-V2 START] %s | cores=%d | TCA=%s | CompGuard=%s | Hallmarks=%d",
                Sys.time(), cfg$ncores, as.character(packageVersion("TCA")),
                as.character(packageVersion("CompGuard")), length(HALLMARKS)))

# Write environment lockfile
env_lines <- c(
  paste0("timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("R_version: ", R.version.string),
  paste0("platform: ", R.version$platform),
  paste0("hallmark_rds: ", cfg$hallmark_rds),
  paste0("hallmark_sha256: ", sha256_file(cfg$hallmark_rds)),
  "packages:"
)
for (pkg in c("CompGuard", "TCA", "nnls", "limma", "edgeR", "fgsea", "Matrix")) {
  env_lines <- c(env_lines, sprintf("  %s: %s", pkg, as.character(packageVersion(pkg))))
}
writeLines(env_lines, file.path(cfg$out_dir, "nc_second_backend_tca_v2_env_lock.txt"))

# 1. Build out-of-sample fold signature with full-gene CPM per lineage
build_fold_sig <- function(cdir, ref_fold, keep_cts) {
  sc_mtx <- Matrix::readMM(gzfile(file.path(cdir, paste0("SC_fold", ref_fold, ".mtx.gz"))))
  sc_lab <- read.delim(file.path(cdir, paste0("SC_fold", ref_fold, "_labels.tsv")), stringsAsFactors = FALSE)
  genes_f <- file.path(cdir, paste0("SC_fold", ref_fold, "_genes.tsv"))
  if (file.exists(genes_f)) {
    gn <- readLines(genes_f, warn = FALSE)
  } else {
    gn <- rownames(read.delim(gzfile(file.path(cdir, "pb_whole.tsv.gz")),
                              stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  }
  if (nrow(sc_mtx) == nrow(sc_lab) && ncol(sc_mtx) == length(gn)) {
    sc_mtx <- Matrix::t(sc_mtx)
  }
  rownames(sc_mtx) <- gn
  ct_col <- if ("lineage" %in% colnames(sc_lab)) sc_lab$lineage else sc_lab$cell_type
  sig_list <- list()
  for (ct in keep_cts) {
    idx <- which(ct_col == ct)
    if (length(idx) < 5L) next
    rs <- Matrix::rowSums(sc_mtx[, idx, drop = FALSE])
    if (sum(rs) <= 0) next
    sig_list[[ct]] <- rs / sum(rs) * 1e6
  }
  S <- do.call(cbind, sig_list)
  rownames(S) <- gn
  cv <- apply(S, 1L, function(x) stats::sd(x) / (mean(x) + 1))
  top_g <- names(sort(cv, decreasing = TRUE))[seq_len(min(1500L, nrow(S)))]
  S[top_g, , drop = FALSE]
}

# 2. Unified full-gene CPM normalization on mixture Y BEFORE subsetting to signature genes
#    followed by post-hoc normalized NNLS
nnls_posthoc_unified_fold <- function(S, Y_full) {
  Y_cpm_full <- edgeR::cpm(pmax(Y_full, 0))
  cg <- intersect(rownames(S), rownames(Y_cpm_full))
  Sw <- log1p(S[cg, , drop = FALSE])
  Yw <- log1p(Y_cpm_full[cg, , drop = FALSE])
  P <- matrix(0, ncol(Yw), ncol(Sw), dimnames = list(colnames(Y_full), colnames(Sw)))
  for (i in seq_len(ncol(Yw))) {
    fit <- nnls::nnls(Sw, Yw[, i])
    b <- pmax(fit$x, 0)
    P[i, ] <- if (sum(b) > 0) b / sum(b) else rep(1 / ncol(Sw), ncol(Sw))
  }
  P
}

# 3. Prepare floored/filtered W_use for TCA
prep_W_use <- function(W_mat) {
  col_ok <- colSums(W_mat > 0) >= 3L & apply(W_mat, 2L, stats::sd) > 1e-6
  W_u <- W_mat[, col_ok, drop = FALSE]
  W_u <- pmax(W_u, 1e-4)
  W_u <- W_u / rowSums(W_u)
  W_u
}

classify_abund <- function(w_vec) {
  med <- stats::median(w_vec, na.rm = TRUE)
  p02 <- mean(w_vec < 0.02, na.rm = TRUE)
  p05 <- mean(w_vec < 0.05, na.rm = TRUE)
  st  <- if (med < 0.05 || p02 > 0.30) "GUARD" else if (med < 0.15 || p05 > 0.15) "CAUTION" else "PASS"
  list(med = med, pct_lt02 = p02, pct_lt05 = p05, status = st)
}

# 4. Exact unified R5-WP2 3-engine runner (counts+voom OR log2-CPM for TCA)
run_3eng <- function(mat, grp, P_cov = NULL, is_log = FALSE, block = NULL, min_count = 10) {
  mat <- as.matrix(mat)
  if (!is_log) {
    mat <- pmax(mat, 0)
    min_s <- min(max(4L, ceiling(0.10 * ncol(mat))), max(2L, floor(ncol(mat) / 2L)))
    keep <- rowSums(mat >= min_count) >= min_s
    mat <- mat[keep, , drop = FALSE]
  }
  if (nrow(mat) < 50L) return(NULL)

  g <- factor(grp, levels = c("Control", "Case"))
  if (length(unique(g)) < 2L) return(NULL)
  des_info <- tryCatch(
    CompGuard:::.build_design(g, P = P_cov, transform = "linear", clr_eps = 1e-4),
    error = function(e) NULL
  )
  if (is.null(des_info) || !isTRUE(des_info$estimable_adj) || des_info$df_adj <= 1L) return(NULL)
  design <- des_info$design

  blk_cor <- NA_real_
  use_blk <- !is.null(block) && length(unique(block)) < length(block) && any(table(block) > 1L)

  if (!is_log) {
    dge <- suppressWarnings(edgeR::calcNormFactors(edgeR::DGEList(counts = mat)))
    v <- limma::voom(dge, design, plot = FALSE)
    if (use_blk) {
      dc1 <- suppressWarnings(tryCatch(limma::duplicateCorrelation(v, design, block = block), error = function(e) NULL))
      if (!is.null(dc1) && is.finite(dc1$consensus.correlation) && dc1$consensus.correlation > 0) {
        cor1 <- min(dc1$consensus.correlation, 0.99)
        v <- limma::voom(dge, design, plot = FALSE, block = block, correlation = cor1)
        dc2 <- suppressWarnings(tryCatch(limma::duplicateCorrelation(v, design, block = block), error = function(e) NULL))
        blk_cor <- if (!is.null(dc2) && is.finite(dc2$consensus.correlation) && dc2$consensus.correlation > 0) {
          min(dc2$consensus.correlation, 0.99)
        } else cor1
      } else {
        use_blk <- FALSE
      }
    }
  } else {
    v <- mat
    if (use_blk) {
      dc1 <- suppressWarnings(tryCatch(limma::duplicateCorrelation(v, design, block = block), error = function(e) NULL))
      if (!is.null(dc1) && is.finite(dc1$consensus.correlation) && dc1$consensus.correlation > 0) {
        blk_cor <- min(dc1$consensus.correlation, 0.99)
      } else {
        use_blk <- FALSE
      }
    }
  }

  fit <- if (use_blk && is.finite(blk_cor)) {
    limma::eBayes(limma::lmFit(v, design, block = block, correlation = blk_cor))
  } else {
    limma::eBayes(limma::lmFit(v, design))
  }

  tt <- limma::topTable(fit, coef = des_info$coef_idx, number = Inf, sort.by = "none")
  t_vec <- stats::setNames(tt$t, rownames(tt))
  r <- sort(t_vec[is.finite(t_vec)], decreasing = TRUE)

  set.seed(42)
  fg <- suppressWarnings(fgsea::fgseaMultilevel(
    pathways = HALLMARKS, stats = r,
    minSize = 15L, maxSize = 500L, eps = 0, nPermSimple = 5000L, nproc = 1L
  ))
  df_fg <- data.frame(pathway = fg$pathway, stat = fg$NES, pval = fg$pval, padj = fg$padj, stringsAsFactors = FALSE)

  idx <- limma::ids2indices(HALLMARKS, rownames(v))
  idx <- idx[vapply(idx, length, integer(1)) >= 15L]
  if (length(idx) == 0L) {
    return(list(fgsea = df_fg, fry = NULL, camera_gls = NULL,
                R2 = des_info$R2_cond, blk_cor = blk_cor, n_genes = nrow(mat)))
  }

  fr <- if (use_blk && is.finite(blk_cor)) {
    limma::fry(v, index = idx, design = design, contrast = des_info$coef_idx, block = block, correlation = blk_cor)
  } else {
    limma::fry(v, index = idx, design = design, contrast = des_info$coef_idx)
  }
  df_fr <- data.frame(
    pathway = rownames(fr),
    stat = CompGuard:::.signed_z_from_p(fr$PValue, fr$Direction),
    pval = fr$PValue, padj = fr$FDR, stringsAsFactors = FALSE
  )

  cm <- CompGuard::camera_gls(
    v, index = idx, design = design, contrast = des_info$coef_idx,
    block = if (use_blk && is.finite(blk_cor)) block else NULL,
    correlation = if (use_blk && is.finite(blk_cor)) blk_cor else NULL
  )
  df_cm <- data.frame(
    pathway = rownames(cm),
    stat = CompGuard:::.signed_z_from_p(cm$PValue, cm$Direction),
    pval = cm$PValue, padj = cm$FDR, stringsAsFactors = FALSE
  )

  list(fgsea = df_fg, fry = df_fr, camera_gls = df_cm,
       R2 = des_info$R2_cond, blk_cor = blk_cor, n_genes = nrow(mat))
}

score_vs_truth <- function(pred, truth, alpha = 0.05) {
  if (is.null(pred) || is.null(truth)) {
    return(c(f1 = NA_real_, rho = NA_real_, n_truth = NA_real_, n_pred = NA_real_, tp = NA_real_, flips = NA_real_))
  }
  m <- merge(truth, pred, by = "pathway", suffixes = c("_t", "_p"), all.x = TRUE)
  ok <- is.finite(m$stat_t) & is.finite(m$stat_p)
  rho <- if (sum(ok) >= 10L) stats::cor(m$stat_t[ok], m$stat_p[ok], method = "spearman") else NA_real_
  tsig <- !is.na(m$padj_t) & m$padj_t < alpha
  psig <- !is.na(m$padj_p) & m$padj_p < alpha
  same <- is.finite(m$stat_t) & is.finite(m$stat_p) & sign(m$stat_t) == sign(m$stat_p)
  nt <- sum(tsig); np <- sum(psig)
  tp <- sum(tsig & psig & same)
  fl <- sum(tsig & psig & !same)
  f1 <- if (nt == 0L) NA_real_ else if (tp == 0L) 0 else 2 * tp / (nt + np)
  c(f1 = f1, rho = rho, n_truth = nt, n_pred = np, tp = tp, flips = fl)
}

compute_var_ratio <- function(Z_mat, ref_mat, min_var = 1e-4) {
  cg <- intersect(rownames(Z_mat), rownames(ref_mat))
  if (length(cg) < 20L) return(NA_real_)
  v_ref <- apply(ref_mat[cg, , drop = FALSE], 1L, stats::var)
  v_z   <- apply(Z_mat[cg, , drop = FALSE], 1L, stats::var)
  ok    <- is.finite(v_ref) & v_ref > min_var & is.finite(v_z)
  if (sum(ok) < 20L) return(NA_real_)
  stats::median(v_z[ok] / v_ref[ok], na.rm = TRUE)
}

fit_or_load_tca <- function(X_tca, W_use, tag, coh) {
  # Full SHA-256 digest of complete ordered matrices, dimnames, and package version
  tmp_sig <- tempfile(fileext = ".rds")
  saveRDS(list(X = X_tca, W = W_use, x_dn = dimnames(X_tca), w_dn = dimnames(W_use),
               tca_ver = as.character(packageVersion("TCA")), refit_W = FALSE),
          tmp_sig, compress = FALSE)
  full_sha <- sha256_file(tmp_sig)
  unlink(tmp_sig)
  cf <- file.path(cache_dir, sprintf("tca_v2_%s_%s_%s.rds", coh, tag, substr(full_sha, 1L, 16L)))
  if (!cfg$no_cache && file.exists(cf)) {
    obj <- readRDS(cf)
    if (identical(obj$full_sha, full_sha)) {
      message(sprintf("  [CACHE-HIT] %s (%s) sha256=%s", coh, tag, substr(full_sha, 1L, 12L)))
      return(obj$Z_list)
    }
  }
  t1 <- proc.time()[["elapsed"]]
  tca_mdl <- TCA::tca(X = X_tca, W = W_use, refit_W = FALSE,
                      parallel = TRUE, num_cores = cfg$ncores,
                      log_file = NULL, verbose = FALSE)
  Z_list <- TCA::tensor(X = X_tca, tca.mdl = tca_mdl,
                        parallel = TRUE, num_cores = cfg$ncores,
                        log_file = NULL, verbose = FALSE)
  names(Z_list) <- colnames(W_use)
  saveRDS(list(Z_list = Z_list, full_sha = full_sha), cf)
  message(sprintf("  [TCA-FIT] %s (%s): %.1fs (sha256=%s)", coh, tag, proc.time()[["elapsed"]] - t1, substr(full_sha, 1L, 12L)))
  Z_list
}

COHORTS <- trimws(strsplit(cfg$cohorts, ",")[[1]])
all_rows <- list()
all_pw_rows <- list()
manifest_rows <- list()

for (coh in COHORTS) {
  t0 <- proc.time()[["elapsed"]]
  cdir <- file.path(cfg$cohort_root, coh)
  f_meta <- file.path(cdir, "sample_meta.tsv")
  f_cc   <- file.path(cdir, "cell_counts.tsv")
  f_prna <- file.path(cdir, "P_RNA.tsv")
  f_pb   <- file.path(cdir, "pb_whole.tsv.gz")

  meta <- read.delim(f_meta, stringsAsFactors = FALSE)
  cc   <- read.delim(f_cc, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
  prna <- as.matrix(read.delim(f_prna, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  pb_whole <- as.matrix(read.delim(gzfile(f_pb), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  storage.mode(pb_whole) <- "numeric"

  u_all <- intersect(meta$unit, colnames(pb_whole))
  meta <- meta[match(u_all, meta$unit), , drop = FALSE]
  pb_whole <- pb_whole[, u_all, drop = FALSE]
  cc <- cc[u_all, , drop = FALSE]
  prna <- prna[u_all, , drop = FALSE]

  # Record donor column used for repeated-measures blocking (fixes COAD P1-2)
  blk_col <- if ("donor" %in% colnames(meta)) "donor" else if ("patient_id" %in% colnames(meta)) "patient_id" else NA_character_

  # 1. Patient-split 2-fold out-of-sample unified-CPM post-hoc normalized NNLS
  all_cts <- colnames(cc)
  W_nnls <- matrix(0, length(u_all), length(all_cts), dimnames = list(u_all, all_cts))
  for (tf in c(0L, 1L)) {
    rf <- 1L - tf
    t_sids <- meta$unit[meta$fold == tf]
    if (length(t_sids) == 0L) next
    S_rf <- build_fold_sig(cdir, rf, all_cts)
    P_tf <- nnls_posthoc_unified_fold(S_rf, pb_whole[, t_sids, drop = FALSE])
    W_nnls[t_sids, colnames(P_tf)] <- P_tf
  }
  W_use_nnls <- prep_W_use(W_nnls)
  W_use_prna <- prep_W_use(prna)

  # 2. Prepare log2-CPM bulk matrix for TCA (expressed genes; >=10 counts in >=10% samples)
  keep_g <- rowSums(pb_whole >= 10) >= max(5L, ceiling(0.10 * ncol(pb_whole)))
  pb_f <- pb_whole[keep_g, , drop = FALSE]
  dge_all <- suppressWarnings(edgeR::calcNormFactors(edgeR::DGEList(counts = pmax(pb_f, 0))))
  X_log <- edgeR::cpm(dge_all, log = TRUE, prior.count = 1)
  rv <- apply(X_log, 1L, stats::sd)
  X_tca <- X_log[rv > 1e-6, , drop = FALSE]

  manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
    cohort = coh, organ_system = meta$organ_system[1], n_samples_total = ncol(pb_whole),
    n_genes_raw = nrow(pb_whole), n_genes_tca = nrow(X_tca),
    n_lineages_nnls = ncol(W_use_nnls), n_lineages_prna = ncol(W_use_prna),
    block_col = blk_col, pb_whole_sha256 = sha256_file(f_pb),
    p_rna_sha256 = sha256_file(f_prna), meta_sha256 = sha256_file(f_meta),
    stringsAsFactors = FALSE
  )

  message(sprintf("\n[TCA-V2] %s (%s): n=%d samples, %d genes, %d NNLS / %d PRNA lineages",
                  coh, meta$organ_system[1], ncol(X_tca), nrow(X_tca), ncol(W_use_nnls), ncol(W_use_prna)))

  Z_nnls_list <- fit_or_load_tca(X_tca, W_use_nnls, "nnls_unified", coh)
  Z_prna_list <- fit_or_load_tca(X_tca, W_use_prna, "oracle_prna", coh)

  # 3. Evaluate all powered compartments (>=30 target cells, >=6/group)
  for (tgt in colnames(W_use_nnls)) {
    pf <- file.path(cdir, paste0("PB_", tgt, ".tsv.gz"))
    if (!file.exists(pf)) next
    ok_u <- rownames(cc)[cc[, tgt] >= 30]
    meta_s <- meta[meta$unit %in% ok_u, , drop = FALSE]
    if (sum(meta_s$group == "Control") < 6L || sum(meta_s$group == "Case") < 6L) next
    u_ord <- meta_s$unit
    blk_s <- if (!is.na(blk_col)) meta_s[[blk_col]] else NULL
    n_rep_units <- if (!is.null(blk_s)) sum(duplicated(blk_s)) else 0L

    pb_tgt_full <- as.matrix(read.delim(gzfile(pf), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))[, u_ord, drop = FALSE]
    storage.mode(pb_tgt_full) <- "numeric"
    pb_wh_full  <- pb_whole[, u_ord, drop = FALSE]

    # Abundance & fraction metrics for BOTH W_nnls (full & matched subset) and W_use_nnls
    ab_nnls         <- classify_abund(W_nnls[, tgt])
    ab_nnls_matched <- classify_abund(W_nnls[u_ord, tgt])
    ab_wuse         <- classify_abund(W_use_nnls[, tgt])
    ab_prna         <- classify_abund(prna[, tgt])

    nnls_cor <- suppressWarnings(stats::cor(W_nnls[u_ord, tgt], prna[u_ord, tgt]))
    nnls_mae <- mean(abs(W_nnls[u_ord, tgt] - prna[u_ord, tgt]))
    wuse_cor <- suppressWarnings(stats::cor(W_use_nnls[u_ord, tgt], prna[u_ord, tgt]))
    wuse_mae <- mean(abs(W_use_nnls[u_ord, tgt] - prna[u_ord, tgt]))

    # Exact matched-sample matrices for TCA & variance-ratio diagnostics
    X_bulk_u <- X_tca[, u_ord, drop = FALSE]
    z_nnls_u <- Z_nnls_list[[tgt]][, u_ord, drop = FALSE]
    z_prna_u <- if (tgt %in% names(Z_prna_list)) Z_prna_list[[tgt]][, u_ord, drop = FALSE] else NULL

    # (A) OBSERVABLE (zero-truth) bulk-referenced variance ratio on identical genes, samples, log2-CPM scale
    #     Matches CompGuard::run_guarded_gsea() min_var = 1e-4 and pre-fixed threshold < 0.20!
    zvr_bulk_nnls <- compute_var_ratio(z_nnls_u, X_bulk_u, min_var = 1e-4)
    zvr_bulk_prna <- if (!is.null(z_prna_u)) compute_var_ratio(z_prna_u, X_bulk_u, min_var = 1e-4) else NA_real_

    # (B) RETROSPECTIVE mechanistic variance ratio vs PB_target log2-CPM (explicitly labelled retrospective!)
    cg_tr <- intersect(rownames(X_tca), rownames(pb_tgt_full))
    dge_t <- suppressWarnings(edgeR::calcNormFactors(edgeR::DGEList(counts = pmax(pb_tgt_full[cg_tr, , drop = FALSE], 0))))
    tr_log <- edgeR::cpm(dge_t, log = TRUE, prior.count = 1)
    zvr_truth_nnls_retro <- compute_var_ratio(z_nnls_u[cg_tr, , drop = FALSE], tr_log, min_var = 0.01)
    zvr_truth_prna_retro <- if (!is.null(z_prna_u)) compute_var_ratio(z_prna_u[cg_tr, , drop = FALSE], tr_log, min_var = 0.01) else NA_real_

    # Unified Full-Gene Truth (exact match to R5-WP2!)
    tr <- run_3eng(pb_tgt_full, meta_s$group, P_cov = NULL, is_log = FALSE, block = blk_s)
    if (is.null(tr)) next

    strats <- list(
      Whole_Raw         = run_3eng(pb_wh_full, meta_s$group, P_cov = NULL, is_log = FALSE, block = blk_s),
      Adj_Linear_NNLS   = run_3eng(pb_wh_full, meta_s$group, P_cov = W_use_nnls[u_ord, , drop = FALSE], is_log = FALSE, block = blk_s),
      Adj_Linear_PRNA   = run_3eng(pb_wh_full, meta_s$group, P_cov = W_use_prna[u_ord, , drop = FALSE], is_log = FALSE, block = blk_s),
      TCA_Z_NNLS        = run_3eng(z_nnls_u, meta_s$group, P_cov = NULL, is_log = TRUE, block = blk_s),
      TCA_Z_Oracle_PRNA = if (!is.null(z_prna_u)) run_3eng(z_prna_u, meta_s$group, P_cov = NULL, is_log = TRUE, block = blk_s) else NULL
    )

    for (sn in names(strats)) {
      res <- strats[[sn]]
      if (is.null(res)) next
      is_oracle <- grepl("PRNA", sn)
      zvr_b <- if (sn == "TCA_Z_NNLS") zvr_bulk_nnls else if (sn == "TCA_Z_Oracle_PRNA") zvr_bulk_prna else NA_real_
      zvr_t <- if (sn == "TCA_Z_NNLS") zvr_truth_nnls_retro else if (sn == "TCA_Z_Oracle_PRNA") zvr_truth_prna_retro else NA_real_
      for (eng in c("fgsea", "fry", "camera_gls")) {
        sc <- score_vs_truth(res[[eng]], tr[[eng]])
        all_rows[[length(all_rows) + 1L]] <- data.frame(
          cohort = coh, organ_system = meta_s$organ_system[1], compartment = tgt,
          n_samples = length(u_ord), n_repeat_units = n_rep_units,
          blk_cor_truth = tr$blk_cor, blk_cor_model = res$blk_cor, n_genes_model = res$n_genes,
          backend = if (is_oracle) "Oracle_PRNA_TCA" else "NNLS_Unified_TCA",
          strategy = sn, engine = eng,
          nnls_median_share = ab_nnls$med, nnls_pct_lt02 = ab_nnls$pct_lt02, nnls_abund_status = ab_nnls$status,
          nnls_matched_abund_status = ab_nnls_matched$status,
          nnls_cor = nnls_cor, nnls_mae = nnls_mae,
          wuse_median_share = ab_wuse$med, wuse_pct_lt02 = ab_wuse$pct_lt02, wuse_abund_status = ab_wuse$status,
          wuse_cor = wuse_cor, wuse_mae = wuse_mae,
          prna_median_share = ab_prna$med, prna_abund_status = ab_prna$status,
          z_var_ratio_bulk = zvr_b,
          high_shrinkage_bulk_lt020 = if (is.finite(zvr_b)) zvr_b < 0.20 else NA,
          z_var_ratio_truth_retro = zvr_t,
          f1 = sc["f1"], rho = sc["rho"], n_truth = sc["n_truth"], n_pred = sc["n_pred"],
          tp = sc["tp"], flips = sc["flips"], stringsAsFactors = FALSE
        )
        # Store per-pathway trace for reproducibility
        if (!is.null(res[[eng]]) && !is.null(tr[[eng]])) {
          mp <- merge(tr[[eng]], res[[eng]], by = "pathway", suffixes = c("_truth", "_pred"), all.x = TRUE)
          mp$cohort <- coh; mp$compartment <- tgt; mp$strategy <- sn; mp$engine <- eng
          all_pw_rows[[length(all_pw_rows) + 1L]] <- mp[, c("cohort", "compartment", "strategy", "engine",
                                                            "pathway", "stat_truth", "padj_truth", "stat_pred", "padj_pred")]
        }
      }
    }
    message(sprintf("  [OK] %s | %-22s | n=%3d (rep=%d) | nnls_r=%.3f mae=%.3f (%-7s) | zvr_bulk=%.3f (oracle=%.3f)",
                    coh, tgt, length(u_ord), n_rep_units, nnls_cor, nnls_mae, ab_nnls$status,
                    zvr_bulk_nnls, zvr_bulk_prna))
  }
  message(sprintf("[TCA-V2 DONE] %s in %.1fs", coh, proc.time()[["elapsed"]] - t0))
}

df_out <- do.call(rbind, all_rows)
rownames(df_out) <- NULL
write.table(df_out, file.path(cfg$out_dir, "nc_second_backend_tca_v2_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

df_man <- do.call(rbind, manifest_rows)
write.table(df_man, file.path(cfg$out_dir, "nc_second_backend_tca_v2_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

df_pw <- do.call(rbind, all_pw_rows)
gzf <- gzfile(file.path(cfg$out_dir, "nc_second_backend_tca_v2_pathways.tsv.gz"), "w")
write.table(df_pw, gzf, sep = "\t", quote = FALSE, row.names = FALSE)
close(gzf)

# 5. Per-metric valid-n summary (FIXES P1-5: never drops rows with NA F1!)
cat("\n=== SECOND BACKEND V2 SUMMARY (PER-METRIC VALID N) ===\n")
for (eng in c("fgsea", "fry", "camera_gls")) {
  cat(sprintf("\n--- Engine: %s ---\n", eng))
  for (st in c("Whole_Raw", "Adj_Linear_NNLS", "Adj_Linear_PRNA", "TCA_Z_NNLS", "TCA_Z_Oracle_PRNA")) {
    sub <- df_out[df_out$engine == eng & df_out$strategy == st, ]
    if (nrow(sub) == 0L) next
    n_rho <- sum(is.finite(sub$rho))
    n_f1  <- sum(is.finite(sub$f1))
    cat(sprintf("  %-18s | rho=%.3f (med=%.3f, n=%2d) | F1=%.3f (n=%2d) | flips=%2d | low(<0.5)=%2d/%2d\n",
                st,
                mean(sub$rho, na.rm = TRUE), stats::median(sub$rho, na.rm = TRUE), n_rho,
                if (n_f1 > 0L) mean(sub$f1, na.rm = TRUE) else NA_real_, n_f1,
                sum(sub$flips, na.rm = TRUE),
                sum(sub$rho < 0.5, na.rm = TRUE), n_rho))
  }
}

# 6. Pre-fixed observable diagnostic confusion tables across both sample scopes (7 rows x 18 cols)
eval_rule <- function(sub_df, flag_vec, rule_name, sample_scope, diagnostic_stage, truth_free) {
  fail <- sub_df$rho < 0.5
  n_tot <- nrow(sub_df)
  n_fail <- sum(fail, na.rm = TRUE)
  n_ok <- n_tot - n_fail
  n_flag <- sum(flag_vec, na.rm = TRUE)
  n_ret <- n_tot - n_flag
  tp_fail <- sum(flag_vec & fail, na.rm = TRUE)
  fp_flag <- sum(flag_vec & !fail, na.rm = TRUE)
  fn_miss <- sum(!flag_vec & fail, na.rm = TRUE)
  data.frame(
    rule = rule_name, sample_scope = sample_scope, diagnostic_stage = diagnostic_stage,
    truth_free = truth_free,
    n_total = n_tot, n_fail_lt05 = n_fail,
    n_flagged = n_flag, n_retained = n_ret, coverage = n_ret / n_tot,
    failures_captured = tp_fail, sensitivity_capture_rate = if (n_fail > 0L) tp_fail / n_fail else NA_real_,
    miss_rate_fnr = if (n_fail > 0L) fn_miss / n_fail else NA_real_,
    false_positive_rate = if (n_ok > 0L) fp_flag / n_ok else NA_real_,
    flagged_failure_rate = if (n_flag > 0L) tp_fail / n_flag else NA_real_,
    retained_failure_count = fn_miss,
    retained_failure_rate = if (n_ret > 0L) fn_miss / n_ret else NA_real_,
    flagged_mean_rho = if (n_flag > 0L) mean(sub_df$rho[flag_vec], na.rm = TRUE) else NA_real_,
    retained_mean_rho = if (n_ret > 0L) mean(sub_df$rho[!flag_vec], na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE
  )
}

fg_tca <- df_out[df_out$engine == "fgsea" & df_out$strategy == "TCA_Z_NNLS", ]
conf_df <- rbind(
  eval_rule(fg_tca, fg_tca$nnls_abund_status == "GUARD", "Abundance_GUARD_Wnnls", "full_cohort", "pre_analysis", TRUE),
  eval_rule(fg_tca, fg_tca$wuse_abund_status == "GUARD", "Abundance_GUARD_Wuse", "full_cohort", "pre_analysis", TRUE),
  eval_rule(fg_tca, fg_tca$z_var_ratio_bulk < 0.20, "Bulk_VarRatio_lt_0.20_CompGuard", "matched_subset", "post_reconstruction", TRUE),
  eval_rule(fg_tca, fg_tca$nnls_abund_status == "GUARD" | (fg_tca$z_var_ratio_bulk < 0.20), "Joint_FullAbund_or_BulkVar_lt_0.20", "full_cohort_abund+matched_bulkvar", "combined", TRUE),
  eval_rule(fg_tca, fg_tca$nnls_matched_abund_status == "GUARD", "Abundance_GUARD_MatchedSubset_Sensitivity", "matched_subset", "pre_analysis_sensitivity", TRUE),
  eval_rule(fg_tca, fg_tca$nnls_matched_abund_status == "GUARD" | (fg_tca$z_var_ratio_bulk < 0.20), "Joint_MatchedAbund_or_BulkVar_lt_0.20_Sensitivity", "matched_subset", "combined_sensitivity", TRUE),
  eval_rule(fg_tca, fg_tca$z_var_ratio_truth_retro < 0.25, "Retrospective_Truth_VarRatio_lt_0.25", "matched_subset", "retrospective_mechanistic", FALSE)
)
write.table(conf_df, file.path(cfg$out_dir, "nc_second_backend_tca_v2_confusion.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== DIAGNOSTIC CONFUSION MATRIX (TCA_Z_NNLS, fgsea, fail = rho < 0.5) ===\n")
print(conf_df)
cat("\n[TCA-V2 COMPLETE]\n")
