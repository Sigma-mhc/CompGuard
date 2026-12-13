library(Matrix)
COHORT_ROOT=commandArgs(TRUE)[1]
build_fold_sig <- function(cdir, ref_fold, keep_cts) {
  sc_mtx <- Matrix::readMM(gzfile(file.path(cdir, paste0("SC_fold", ref_fold, ".mtx.gz"))))
  sc_lab <- read.delim(file.path(cdir, paste0("SC_fold", ref_fold, "_labels.tsv")), stringsAsFactors = FALSE)
  genes_f <- file.path(cdir, paste0("SC_fold", ref_fold, "_genes.tsv"))
  if (file.exists(genes_f)) {
    gn <- readLines(genes_f, warn = FALSE)
  } else {
    pb_tmp <- read.delim(gzfile(file.path(cdir, "pb_whole.tsv.gz")), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1, nrows = 5)
    gn <- rownames(read.delim(gzfile(file.path(cdir, "pb_whole.tsv.gz")), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  }
  # Ensure genes x cells orientation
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

nnls_simplex_fold <- function(S, Y) {
  cg <- intersect(rownames(S), rownames(Y))
  Sw <- log1p(S[cg, , drop = FALSE])
  Yw <- log1p(edgeR::cpm(pmax(Y[cg, , drop = FALSE], 0)))
  P <- matrix(0, ncol(Yw), ncol(Sw), dimnames = list(colnames(Y), colnames(Sw)))
  for (i in seq_len(ncol(Yw))) {
    fit <- nnls::nnls(Sw, Yw[, i])
    b <- pmax(fit$x, 0)
    P[i, ] <- if (sum(b) > 0) b / sum(b) else rep(1 / ncol(Sw), ncol(Sw))
  }
  P
}

COHORTS <- c("LUAD_Core", "STAD", "COAD_Extended", "GBM_CNS", "AML", "LBCL")
all_rows <- list()

for (coh in COHORTS) {
  t0 <- proc.time()[["elapsed"]]
  cdir <- file.path(COHORT_ROOT, coh)
  meta <- read.delim(file.path(cdir, "sample_meta.tsv"), stringsAsFactors = FALSE)
  cc   <- read.delim(file.path(cdir, "cell_counts.tsv"), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
  prna <- as.matrix(read.delim(file.path(cdir, "P_RNA.tsv"), stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  pb_whole <- as.matrix(read.delim(gzfile(file.path(cdir, "pb_whole.tsv.gz")),
                                   stringsAsFactors = FALSE, check.names = FALSE, row.names = 1))
  u_all <- intersect(meta$unit, colnames(pb_whole))
  meta <- meta[match(u_all, meta$unit), , drop = FALSE]
  pb_whole <- pb_whole[, u_all, drop = FALSE]
  cc <- cc[u_all, , drop = FALSE]
  prna <- prna[u_all, , drop = FALSE]

  # 1. Patient-split 2-fold out-of-sample NNLS proportions W_nnls (zero leakage!)
  all_cts <- colnames(cc)
  W_nnls <- matrix(0, length(u_all), length(all_cts), dimnames = list(u_all, all_cts))
  W2=W_nnls
  for(tf in 0:1){
    u=meta$unit[meta$fold==tf];S=build_fold_sig(cdir,1-tf,all_cts);Y=pb_whole[,u,drop=FALSE]
    Y2=log1p(edgeR::cpm(Y)[rownames(S),,drop=FALSE])
    for(i in u){b=nnls::nnls(log1p(S),Y2[,i])$x;W2[i,colnames(S)]=if(sum(b)>0)b/sum(b) else 1/length(b)}
  }
  U=pmax(W2[,colSums(W2>0)>=3 & apply(W2,2,sd)>1e-6,drop=FALSE],1e-4)
  U=U/rowSums(U)
  guard=function(v) median(v)<.05||mean(v<.02)>.30
  for(tgt in colnames(U)){
    u=meta$unit[cc[,tgt]>=30]
    if(sum(meta$group[cc[,tgt]>=30]=="Case")<6||sum(meta$group[cc[,tgt]>=30]=="Control")<6)next
    w=U[,tgt]
    all_rows[[length(all_rows)+1]]=data.frame(cohort=coh,compartment=tgt,r=cor(w[u],prna[u,tgt]),mae=mean(abs(w[u]-prna[u,tgt])),guard=guard(w),matched=guard(w[u]))
  }
}
write.table(do.call(rbind,all_rows),"../matched.tsv",sep="\t",quote=FALSE,row.names=FALSE)
