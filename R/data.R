#' Pan-Epithelial Single-Cell RNA Content Priors (EPI10)
#'
#' Frozen pan-cancer relative per-cell mRNA content priors (\code{s_global})
#' calibrated across 10 independent epithelial solid-tumor single-cell RNA-seq
#' cohorts (1,575,368 unique cells across 484 patient samples: PAAD, BLCA, LUAD,
#' COAD, BRCA, PRAD, LIHC, HNSC, KIRC, and LUSC). All priors are normalized
#' relative to \code{Epithelial = 1.0} using within-cancer sample medians
#' aggregated by equal-weight geometric mean across cancers.
#'
#' @format A data frame with 9 rows (8 canonical solid-tumor lineages plus
#'   \code{Other}) and 17 columns.
#' @source Locked EPI10 benchmark (\code{r4_wp1b_canonical_priors_weighted.tsv}).
"epi10_cellsize_priors"

#' Pan-Organ-System Cell-Type Alias to Canonical Lineage Dictionary
#'
#' Regular-expression mapping rules converting common scRNA-seq and bulk
#' deconvolution column labels across epithelial solid tumors, central nervous
#' system tumors, melanoma, hematopoietic/lymphoid malignancies, and normal
#' parenchymal/stromal tissues into canonical lineage classes. Proliferation
#' and cell-cycle state labels (such as \code{Cycling}, \code{Mitotic},
#' \code{G2M}) are intentionally excluded so they are flagged as
#' \code{Unresolved_State} rather than mapped into a lineage.
#'
#' @format A data frame with columns \code{pattern} and \code{lineage}.
"compguard_lineage_dict"

#' GLOBOCAN 2022 Global Cancer Incidence and Organ-System Reference Table
#'
#' Frozen global cancer incidence counts (Bray et al., CA Cancer J Clin 2024;
#' GLOBOCAN 2022), organ-system taxonomy, pre-registered IARC histology split
#' fractions, and default contrast-tier annotations (\code{TierA_Tumor_vs_Normal}
#' vs \code{TierB_Within_Tumor_Subtype}) used by
#' \code{\link{summarize_weighted_benchmark}}.
#'
#' @format A data frame with 24 rows and 10 columns:
#' \describe{
#'   \item{cancer}{Standardized TCGA/pan-cancer abbreviation.}
#'   \item{organ_system}{Human organ-system grouping.}
#'   \item{globocan_site}{Primary GLOBOCAN 2022 anatomical site.}
#'   \item{globocan_site_rank}{Global incidence rank of the primary site.}
#'   \item{site_new_cases_2022}{Estimated global new cases in 2022 for the site.}
#'   \item{histology_split_frac}{Pre-registered histology share within aggregate sites.}
#'   \item{contrast_tier}{Default benchmark contrast tier.}
#'   \item{primary_tissue_class}{Dominant parenchymal/malignant tissue class.}
#'   \item{est_histology_cases}{Estimated histology-level new cases.}
#'   \item{global_weight}{Normalized global incidence weight summing to 1.}
#' }
"pan_cancer_incidence"
