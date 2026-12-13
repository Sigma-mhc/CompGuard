test_that("study design overrides incidence tiers and aliases retain all rows", {
 d <- data.frame(cancer=c("GBM","PAAD","LAML","DLBC"),contrast_tier=c("A","B","B","B"),strategy="test",value=1:4)
 a <- summarize_weighted_benchmark(d,metric_col="value",group_cols="strategy")
 expect_equal(a$n_cancers_eval,c(1,3))
 expect_equal(a$mean_equal,c(1,3))
 expect_true(all(is.finite(a$mean_globocan_weighted)))
})
test_that("named groups and proportions align without silent permutations", {
 ids <- paste0("s",1:40)
 g <- setNames(rep(c("A","B"),each=20),ids)
 x <- ifelse(g=="A",.2,.8)+seq_len(40)/1000
 P <- cbind(X=x,Y=1-x)
 rownames(P) <- ids
 a <- audit_composition(P=P,group=g)
 b <- audit_composition(P=P[c(1:20*2,1:20*2-1),],group=g)
 expect_equal(a$metrics$R2_cond,b$metrics$R2_cond)
 expect_identical(a$status,b$status)
 names(g)[1] <- "missing"
 expect_error(audit_composition(P=P,group=g),"missing")
 rownames(P)[1] <- ids[2]
 expect_error(audit_composition(P=P,group=g),"unique")
})
test_that("GLS contrast bounds apply before dispatch", {
 v <- matrix(seq_len(60),6)
 x <- cbind(1,rep(0:1,5))
 for (r in c(0,.4)) {
  expect_error(camera_gls(v,list(a=1:2),x,3,rep(1:5,each=2),r),"contrast")
  expect_error(camera_gls(v,list(a=1:2),x,0,rep(1:5,each=2),r),"contrast")
 }
})
test_that("multi-compartment audit and fits use a common named order", {
 ex <- simulate_compguard_example(n_genes=320L,n_samples=24L,seed=42L)
 fit <- function(p) run_multi_compartment_gsea(counts=ex$counts,group=ex$group,
   P=p,P_type="P_RNA",Z_list=ex$Z_list,ref_meta=ex$ref_meta,
   pathways=ex$pathways,gsea_engine="fry")
 expect_equal(fit(ex$P_RNA)$compartment_summary,fit(ex$P_RNA[24:1,])$compartment_summary)
})
