# CompGuard

**Pan-organ benchmarking and CompGuard diagnostics define failure boundaries of bulk tumor pathway composition adjustment**

`CompGuard` (v1.1.0) is an open-source R framework connecting pre-analysis composition and reference diagnostics, correlation-aware pathway testing (`camera_gls()` and `fry`), and auditable multi-model reporting across solid and hematologic malignancies.

## Installation

```r
# Install directly from GitHub
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Sigma-mhc/CompGuard")
```

Core dependencies: `limma`, `edgeR`, `fgsea`, and `ggplot2` (R >= 4.1.0). Supplying a named gene-set list avoids runtime downloads; `msigdbr` is optional.

## Start with your biological estimand

| Biological question | Model output | Interpretation |
| :--- | :--- | :--- |
| What differs in the whole tissue? | `Whole_Raw` | Marginal tissue shift (includes composition and within-compartment changes). |
| What differs conditional on measured composition? | `Adj_Linear_*` and CLR sensitivities | Composition-conditional bulk association. |
| What differs in estimated target expression? | `Deconv_Z_*` / legacy `BP_Z_epi_Direct` | Reference-dependent compartment-intrinsic association. |

## Quickstart

```r
library(CompGuard)

ex <- simulate_compguard_example(n_genes = 320, n_samples = 24, seed = 42)
result <- run_multi_compartment_gsea(
  counts = ex$counts,
  group = ex$group,
  P = ex$P_RNA,
  P_type = "P_RNA",
  Z_list = ex$Z_list,
  ref_meta = ex$ref_meta,
  pathways = ex$pathways,
  gsea_engine = "fry"
)

summarize_analysis_plan(result)
result$compartment_summary
result$compartment_gsea
export_compguard_results(result, "compguard_example_results")
```

Open `compguard_example_results/report.html` to inspect the full pathway concordance table, execution diagnostics, audit flags, analysis plan, recorded settings, session info, and manifest.

## Reference-audit contracts & gating policies (v1.1.0)

CompGuard separates three reference metadata contracts:
- `source_ref_meta`: audits the available source-atlas training pool (diagnostic only).
- `ref_meta`: audits the cells actually sampled for fitting (retaining `reference_fold` and counting residual `Other` cells physically without certifying them as a predefined named lineage).
- `reference_manifest`: maps each analyzed sample (`sample_id`, `test_donor_id`, `reference_fold`) to verify fold-level zero donor leakage.

Under the default `reference_policy = "comparison"`, quantity- or donor-sparsity warnings allow target-expression computation only when manifest integrity and zero fold-level donor overlap are verified, tagging outputs as `UNVERIFIED_REFERENCE_COMPARISON` with zero automatic promotion to primary. Setting `reference_policy = "strict"` retains unconditional blocking. Manifest failures, donor leakage, and mixed-modality references remain hard blocks under all policies.

## Repository layout & reproducibility

- `R/`, `man/`, `data/`, `tests/`, `vignettes/`: Complete `CompGuard` R package (13 exported functions, 3 built-in datasets, 216 passing `testthat` assertions, `R CMD check --no-manual` Status: OK).
- `analysis/second_backend_tca/`: Audit-hardened frequentist second-backend validation (`NNLS + TCA v1.2.1` + stabilized measured-`P_RNA` oracle control arm) across six cohorts representing five organ systems (35 powered cohort-compartment pairs, 25,920 per-pathway records, 95-file input SHA-256 manifest, frozen `frozen_7_5_1_Hallmarks.rds`, `CompGuard` 1.0.0 vs 1.1.0 / candidate 1.0.1.9004 AST equivalence audit, and 7-row × 18-column confusion rebuild scripts).
  - Offline 7×18 confusion table verification:
    ```bash
    Rscript analysis/second_backend_tca/rebuild_confusion_7rows.R \
      analysis/second_backend_tca/nc_second_backend_tca_v2_results.tsv \
      analysis/second_backend_tca/matched_subset_nnls_sensitivity.tsv \
      /tmp/rebuilt_confusion_7rows.tsv
    ```
- `source_data/`: Pan-organ multi-compartment master tables, 24-cohort TCGA full-design-matrix audit, explicit 24-cancer GLOBOCAN 2022 weight mapping, shared-source cluster bootstrap, native policy replays (`strict` 0/58 and `comparison` 30/58), and standalone relative-path Figure 6 reproduction script:
  ```bash
  Rscript source_data/build_tcga24_single_source_and_fig6.R
  ```

## Authors & Correspondence

Huchao Mao¹ (Independent First Author), Cheng Huang¹, Chaowei Ding¹, Xupeng Ye¹, Anying Liang², Siyuan Wang², Jiarui Lin², Yi Wang², Shuyao Chen², Jiayue Zhang², Wei Chen¹\*, Hang Huang¹\*, Yan Zhang¹\*

1. Department of Urology, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou, Zhejiang, China
2. Wenzhou Medical University, Wenzhou, Zhejiang, China

\*Correspondence: Wei Chen (`chenweiuro@wmu.edu.cn`), Hang Huang (`huanghang@wmu.edu.cn`), Yan Zhang (`zhangyan@wmu.edu.cn`).  
Package maintainer: Huchao Mao (`MaoHuchao777@wmu.edu.cn`).

## License

MIT License (see `LICENSE`).
