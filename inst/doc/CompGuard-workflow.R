## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>")

## ----run----------------------------------------------------------------------
library(CompGuard)
ex <- simulate_compguard_example(n_genes=320, n_samples=24, seed=42)
result <- run_multi_compartment_gsea(
  counts=ex$counts, group=ex$group, P=ex$P_RNA, P_type="P_RNA",
  Z_list=ex$Z_list, ref_meta=ex$ref_meta, pathways=ex$pathways,
  gsea_engine="fry"
)
print(result)

## ----plan---------------------------------------------------------------------
plan <- summarize_analysis_plan(result)
knitr::kable(plan[, c("compartment", "model", "execution_status", "estimand", "selection_status")])

## ----export-------------------------------------------------------------------
bundle <- export_compguard_results(result, tempfile("compguard_example_"))
list.files(bundle)

## ----audit--------------------------------------------------------------------
aud <- audit_composition(ex$P_RNA, ex$group, ref_meta=ex$ref_meta,
                         target_lineage="T_NK")
summarize_analysis_plan(aud)

