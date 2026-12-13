#!/usr/bin/env Rscript
# ==============================================================================
# Standalone Relative-Path TCGA 24-Cohort Single-Source Script + Figure 6
# Run from either the submission root or 05_Source_Data/:
#   Rscript 05_Source_Data/build_tcga24_single_source_and_fig6.R
# Dependencies bundled in 05_Source_Data/:
#   - r5_wp3_tcga24_full_audit.tsv
#   - p5_tcga_LUSC_TvsN_50hallmarks.tsv
#   - theme_compguard.R
#   - CompGuard (>= 1.0.1.9004)
# ==============================================================================

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
SCRIPT_DIR <- if (length(file_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
} else {
  normalizePath(".")
}
SRC_NC <- SCRIPT_DIR
NC_ROOT <- dirname(SRC_NC)
FIG_NC  <- file.path(NC_ROOT, "02_Figures")
dir.create(FIG_NC, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(CompGuard)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(ggrepel)
})

source(file.path(SRC_NC, "theme_compguard.R"))

t24 <- read.delim(file.path(SRC_NC, "r5_wp3_tcga24_full_audit.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(t24) == 24L, length(unique(t24$cancer)) == 24L, sum(t24$n_samples) == 9616L)

# 1. Explicit 24-row mapping joined against CompGuard::pan_cancer_incidence
inc <- CompGuard::pan_cancer_incidence
alias_map <- c("LAML" = "AML", "DLBC" = "DLBCL")
t24_key <- ifelse(t24$cancer %in% names(alias_map), alias_map[t24$cancer], t24$cancer)
idx <- match(t24_key, inc$cancer)
stopifnot(!any(is.na(idx)))

map_df <- data.frame(
  cancer = t24$cancer,
  incidence_key = t24_key,
  contrast_tier = t24$contrast_tier,
  contrast_desc = t24$contrast_desc,
  organ_system = inc$organ_system[idx],
  globocan_site = inc$globocan_site[idx],
  globocan_site_rank = inc$globocan_site_rank[idx],
  site_new_cases_2022 = inc$site_new_cases_2022[idx],
  histology_split_frac = inc$histology_split_frac[idx],
  est_histology_cases = inc$est_histology_cases[idx],
  n_samples = t24$n_samples,
  R2_cond = t24$R2_cond,
  rho_lin_vs_clr = t24$rho_lin_vs_clr,
  weight_source = "GLOBOCAN 2022 (Bray et al., CA Cancer J Clin 2024; CompGuard::pan_cancer_incidence v1.0.1.9004)",
  stringsAsFactors = FALSE
)
stopifnot(nrow(map_df) == 24L, !any(is.na(map_df$organ_system)), !any(is.na(map_df$est_histology_cases)))
write.table(map_df, file.path(SRC_NC, "r5_wp3_tcga24_weights_and_mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Recompute r5_wp3_tcga24_globocan_summary.tsv directly via CompGuard 1.0.1.9004
t24_for_sum <- t24
t24_for_sum$strategy <- "TCGA_Full_Design_Audit"
metrics <- c("R2_cond", "rho_lin_vs_clr", "lost_lin", "gained_lin")
w_list <- lapply(metrics, function(m) {
  res <- CompGuard::summarize_weighted_benchmark(
    t24_for_sum, metric_col = m, group_cols = "strategy", include_combined = TRUE
  )
  res$metric <- m
  res
})
t24g <- do.call(rbind, w_list)
rownames(t24g) <- NULL
write.table(t24g, file.path(SRC_NC, "r5_wp3_tcga24_globocan_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

n_org_all <- t24g$n_organ_systems[t24g$contrast_tier == "All_Combined" & t24g$metric == "R2_cond"]
n_tierA   <- t24g$n_cancers_eval[t24g$contrast_tier == "TierA_Tumor_vs_Normal" & t24g$metric == "R2_cond"]
n_tierB   <- t24g$n_cancers_eval[t24g$contrast_tier == "TierB_Within_Tumor_Subtype" & t24g$metric == "R2_cond"]
r2_tierA  <- t24g$mean_equal[t24g$contrast_tier == "TierA_Tumor_vs_Normal" & t24g$metric == "R2_cond"]
r2_tierB  <- t24g$mean_equal[t24g$contrast_tier == "TierB_Within_Tumor_Subtype" & t24g$metric == "R2_cond"]
rho_glob  <- t24g$mean_globocan_weighted[t24g$contrast_tier == "All_Combined" & t24g$metric == "rho_lin_vs_clr"]

stopifnot(n_tierA == 16L, n_tierB == 8L, n_org_all == 15L)
cat(sprintf("[TCGA-SINGLE-SOURCE] 24 cancers (%d Tier A, %d Tier B) | %d organ systems | R2_A=%.6f | R2_B=%.6f | rho_glob=%.6f\n",
            n_tierA, n_tierB, n_org_all, r2_tierA, r2_tierB, rho_glob))

# 3. Render Figure 6 directly from bundled relative-path source data
lusc50 <- read.delim(file.path(SRC_NC, "p5_tcga_LUSC_TvsN_50hallmarks.tsv"), stringsAsFactors = FALSE)

lin_short <- c(
  "Epithelial"          = "Epi",
  "Malignant_CNS"       = "CNS",
  "Melanocytic"         = "Mel",
  "Hematopoietic_Blast" = "Blast",
  "B_Plasma"            = "B/Pl",
  "Fibroblast"          = "Fibro"
)

t24 <- t24 %>%
  mutate(
    is_tierA  = contrast_tier == "TierA_Tumor_vs_Normal",
    tier_lbl  = factor(ifelse(is_tierA, sprintf("Tier A: Tumor vs Normal (%d/24)", n_tierA),
                              sprintf("Tier B: Within-Tumor Clinical (%d/24)", n_tierB)),
                       levels = c(sprintf("Tier A: Tumor vs Normal (%d/24)", n_tierA),
                                  sprintf("Tier B: Within-Tumor Clinical (%d/24)", n_tierB))),
    lin_tag   = lin_short[target_lineage]
  ) %>%
  arrange(tier_lbl, desc(R2_cond)) %>%
  mutate(
    row_idx = row_number(),
    y = ifelse(is_tierA, 27.2 - row_idx, 25.9 - row_idx)
  )

r2_x0 <- 6.35; r2_sc <- 6.65
pal_lost <- scales::col_numeric(c("#FFFBEB", "#FDE68A", "#F59E0B", "#C2410C", "#7C2D12"), domain = c(0, 20))
pal_gain <- scales::col_numeric(c("#F8FAFC", "#CCFBF1", "#5EEAD4", "#0F766E"), domain = c(0, 18))

a_dat <- t24 %>%
  mutate(
    x_n       = 2.15 + (n_samples / 1200) * 1.45,
    x_r2      = r2_x0 + R2_cond * r2_sc,
    lost_fill = pal_lost(pmin(lost_lin, 20)),
    lost_txt  = ifelse(lost_lin >= 11, "white", "#0F172A"),
    gain_fill = pal_gain(pmin(gained_lin, 18)),
    gain_txt  = ifelse(gained_lin >= 10, "white", "#0F172A"),
    dot_col   = case_when(
      audit_status == "GUARD"   ~ "#DC2626",
      audit_status == "CAUTION" ~ "#D97706",
      TRUE                      ~ "#1D4ED8"
    ),
    r2_vif_lbl = sprintf("%.2f (%.2f)", R2_cond, VIF_cond),
    status_col = case_when(
      audit_status == "GUARD"   ~ "#DC2626",
      audit_status == "CAUTION" ~ "#D97706",
      TRUE                      ~ "#0F766E"
    )
  )

zebra24 <- a_dat %>% filter(row_idx %% 2 == 1)

p_a <- ggplot(a_dat) +
  geom_rect(data = zebra24, aes(xmin = 0.15, xmax = 15.10, ymin = y - 0.44, ymax = y + 0.44), fill = "#F8FAFC", color = NA) +
  annotate("segment", x = 0.15, xend = 15.10, y = 28.05, yend = 28.05, color = "#0F172A", linewidth = 0.65) +
  annotate("segment", x = 0.15, xend = 15.10, y = 27.05, yend = 27.05, color = "#CBD5E1", linewidth = 0.45) +
  annotate("segment", x = 0.15, xend = 15.10, y = 1.25,  yend = 1.25,  color = "#0F172A", linewidth = 0.55) +
  annotate("text", x = 1.05, y = 27.55, label = "Cohort", hjust = 1, size = 2.40, fontface = "bold", color = "#0F172A", family = "Arial") +
  annotate("text", x = 1.55, y = 27.55, label = "Target", hjust = 0.5, size = 2.30, fontface = "bold", color = "#475569", family = "Arial") +
  annotate("text", x = 2.95, y = 27.55, label = "Full n", hjust = 0.5, size = 2.35, fontface = "bold", color = "#0F172A", family = "Arial") +
  annotate("text", x = 4.55, y = 27.55, label = "Lost", hjust = 0.5, size = 2.35, fontface = "bold", color = "#9A3412", family = "Arial") +
  annotate("text", x = 5.45, y = 27.55, label = "Gain", hjust = 0.5, size = 2.35, fontface = "bold", color = "#0F766E", family = "Arial") +
  annotate("text", x = 5.00, y = 28.48, label = "Hallmarks", hjust = 0.5, size = 2.10, fontface = "bold", color = "#475569", family = "Arial") +
  annotate("text", x = 9.05, y = 28.48, label = "Unified collinearity scale: bottom R² · top VIF = 1/(1−R²)",
           hjust = 0.5, size = 2.15, fontface = "bold", color = "#475569", family = "Arial") +
  annotate("text", x = c(r2_x0, r2_x0 + 0.25 * r2_sc, r2_x0 + 0.50 * r2_sc, r2_x0 + 0.75 * r2_sc), y = 27.55,
           label = c("VIF 1.0", "1.33", "2.00", "4.00"), size = 2.10, fontface = "bold",
           color = c("#475569", "#D97706", "#C2410C", "#991B1B"), family = "Arial") +
  annotate("text", x = 13.38, y = 27.55, label = "df_adj", hjust = 0.5, size = 2.30, fontface = "bold", color = "#1E3A8A", family = "Arial") +
  annotate("text", x = 14.52, y = 27.55, label = "Status", hjust = 0.5, size = 2.30, fontface = "bold", color = "#0F172A", family = "Arial") +
  annotate("text", x = 13.95, y = 28.48, label = "Full-matrix audit", hjust = 0.5, size = 2.10, fontface = "bold", color = "#475569", family = "Arial") +
  annotate("text", x = 0.20, y = 26.78,
           label = sprintf("TIER A: TUMOR VS NORMAL (%d/24 · FULL DESIGN MATRIX · MEAN R² = %.3f)", n_tierA, r2_tierA),
           hjust = 0, size = 1.92, fontface = "bold", color = "#1D4ED8", family = "Arial") +
  annotate("segment", x = 0.15, xend = 15.10, y = 10.50, yend = 10.50, linetype = "dashed", color = "#94A3B8", linewidth = 0.48) +
  annotate("text", x = 0.20, y = 9.95,
           label = sprintf("TIER B: WITHIN-TUMOR CLINICAL CONTRAST (%d/24 · FULL DESIGN MATRIX · MEAN R² = %.3f)", n_tierB, r2_tierB),
           hjust = 0, size = 1.92, fontface = "bold", color = "#0F766E", family = "Arial") +
  geom_text(aes(x = 1.05, y = y, label = cancer), hjust = 1, size = 2.35, fontface = "bold", color = "#0F172A", family = "Arial") +
  geom_text(aes(x = 1.55, y = y, label = lin_tag,
                color = ifelse(lin_tag == "Epi", "#475569", "#0F766E")),
            hjust = 0.5, size = 2.05, fontface = ifelse(a_dat$lin_tag == "Epi", "plain", "bold"), family = "Arial") +
  geom_rect(aes(xmin = 2.15, xmax = x_n, ymin = y - 0.26, ymax = y + 0.26), fill = "#CBD5E1", color = NA) +
  geom_text(aes(x = x_n + 0.07, y = y, label = n_samples), hjust = 0, size = 1.95, color = "#475569", fontface = "bold", family = "Arial") +
  geom_rect(aes(xmin = 4.16, xmax = 4.94, ymin = y - 0.35, ymax = y + 0.35, fill = lost_fill), color = "white", linewidth = 0.5) +
  geom_text(aes(x = 4.55, y = y, label = lost_lin, color = lost_txt), size = 2.15, fontface = "bold", family = "Arial") +
  geom_rect(aes(xmin = 5.06, xmax = 5.84, ymin = y - 0.35, ymax = y + 0.35, fill = gain_fill), color = "white", linewidth = 0.5) +
  geom_text(aes(x = 5.45, y = y, label = gained_lin, color = gain_txt), size = 2.15, fontface = "bold", family = "Arial") +
  annotate("rect", xmin = r2_x0 + 0.25 * r2_sc, xmax = r2_x0 + 0.50 * r2_sc, ymin = 1.28, ymax = 26.45, fill = "#FFFBEB", alpha = 0.72) +
  annotate("rect", xmin = r2_x0 + 0.50 * r2_sc, xmax = r2_x0 + 0.78 * r2_sc, ymin = 1.28, ymax = 26.45, fill = "#FEF2F2", alpha = 0.72) +
  annotate("segment", x = r2_x0, xend = r2_x0, y = 1.28, yend = 26.45, color = "#94A3B8", linewidth = 0.45) +
  annotate("segment", x = r2_x0 + 0.25 * r2_sc, xend = r2_x0 + 0.25 * r2_sc, y = 1.28, yend = 26.45, linetype = "dashed", color = "#D97706", linewidth = 0.48) +
  annotate("segment", x = r2_x0 + 0.50 * r2_sc, xend = r2_x0 + 0.50 * r2_sc, y = 1.28, yend = 26.45, linetype = "dotted", color = "#DC2626", linewidth = 0.52) +
  geom_segment(aes(x = r2_x0, xend = x_r2, y = y, yend = y, color = dot_col), linewidth = 1.35, alpha = 0.48) +
  geom_point(aes(x = x_r2, y = y, fill = dot_col), shape = 21, size = 2.8, color = "white", stroke = 0.5) +
  geom_text(aes(x = x_r2 + 0.12, y = y, label = r2_vif_lbl), hjust = 0, size = 1.95, fontface = "bold", color = "#0F172A", family = "Arial") +
  annotate("text", x = c(r2_x0, r2_x0 + 0.25 * r2_sc, r2_x0 + 0.50 * r2_sc, r2_x0 + 0.75 * r2_sc), y = 0.72,
           label = c("R² 0.00", "0.25 (audit)", "0.50 (CAUTION)", "0.75 (GUARD)"),
           size = 1.98, fontface = "bold", color = c("#475569", "#D97706", "#C2410C", "#991B1B"), family = "Arial") +
  geom_text(aes(x = 13.38, y = y, label = df_adj), hjust = 0.5, size = 2.05, fontface = "bold", color = "#1E3A8A", family = "Arial") +
  geom_point(aes(x = 14.12, y = y, fill = status_col), shape = 21, size = 2.6, color = "white", stroke = 0.45) +
  geom_text(aes(x = 14.28, y = y, label = audit_status, color = status_col), hjust = 0, size = 1.82, fontface = "bold", family = "Arial") +
  annotate("text", x = 13.95, y = 0.72, label = "24/24 full STAR-Counts (n = 9,616)", size = 1.88, color = "#64748B", family = "Arial") +
  scale_fill_identity() +
  scale_color_identity() +
  coord_cartesian(xlim = c(0.10, 15.15), ylim = c(0.35, 28.85), expand = FALSE) +
  theme_void() +
  labs(title = sprintf("Pan-organ 24-cohort full-design-matrix TCGA audit (n = 9,616 samples · %d organ systems · NNLS signature weights)", n_org_all)) +
  theme(plot.title = element_text(size = 10.3, face = "bold", color = "#0F172A", family = "Arial", margin = margin(b = 3, l = 4)))

b_df <- t24 %>%
  mutate(
    hi_lbl = ifelse(cancer %in% c("KIRC", "KICH", "THCA", "PAAD", "LUSC", "GBM", "LAML", "BRCA", "LUAD", "DLBC"),
                    sprintf("%s (%.2f)", cancer, rho_lin_vs_clr), "")
  )

p_b <- ggplot(b_df, aes(x = R2_cond, y = rho_lin_vs_clr)) +
  geom_vline(xintercept = 0.25, linetype = "dashed", color = "#D97706", linewidth = 0.45) +
  geom_vline(xintercept = 0.50, linetype = "dotted", color = "#DC2626", linewidth = 0.50) +
  geom_hline(yintercept = 0.90, linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
  geom_point(aes(fill = tier_lbl, size = lost_lin), shape = 21, color = "white", stroke = 0.55, alpha = 0.92) +
  ggrepel::geom_text_repel(
    aes(label = hi_lbl),
    size = 2.25, fontface = "bold", color = "#0F172A", family = "Arial",
    box.padding = 0.35, point.padding = 0.25, segment.size = 0.28, segment.color = "#64748B",
    max.overlaps = 20, seed = 42
  ) +
  scale_fill_manual(
    values = setNames(c("#1D4ED8", "#0F766E"),
                      c(sprintf("Tier A: Tumor vs Normal (%d/24)", n_tierA),
                        sprintf("Tier B: Within-Tumor Clinical (%d/24)", n_tierB))),
    name = NULL
  ) +
  scale_size_continuous(range = c(2.4, 5.4), breaks = c(2, 10, 18), name = "Lost Hallmarks") +
  scale_x_continuous(limits = c(0, 0.80), breaks = seq(0, 0.75, 0.25)) +
  scale_y_continuous(limits = c(0.48, 1.02), breaks = seq(0.5, 1.0, 0.1)) +
  labs(
    title = "Linear vs CLR concordance (24 TCGA)",
    subtitle = sprintf("GLOBOCAN-weighted ρ = %.3f; KIRC & THCA flip", rho_glob),
    x = "Conditional collinearity (R²_cond)", y = "Linear vs CLR NES Spearman ρ"
  ) +
  theme_pub(8.3) +
  theme(
    legend.position = "bottom", legend.box = "vertical", legend.margin = margin(t = -3),
    legend.spacing.y = unit(0.05, "cm"), legend.text = element_text(size = 7.1),
    panel.grid.major = element_line(color = "#F1F5F9", linewidth = 0.35)
  ) +
  guides(
    fill = guide_legend(nrow = 2, override.aes = list(size = 3.0)),
    size = guide_legend(override.aes = list(fill = "#64748B", color = "white"))
  )

lusc_w <- lusc50 %>%
  select(pathway, model, NES, padj) %>%
  pivot_wider(names_from = model, values_from = c(NES, padj)) %>%
  mutate(
    pw_short = gsub("^HALLMARK_", "", pathway),
    status_lin = case_when(
      padj_Whole_Raw < 0.05 & padj_Adj_Linear_BPtheta < 0.05 ~ "Concordant",
      padj_Whole_Raw < 0.05 & padj_Adj_Linear_BPtheta >= 0.05 ~ "Raw_only",
      padj_Whole_Raw >= 0.05 & padj_Adj_Linear_BPtheta < 0.05 ~ "Adjusted_only",
      TRUE ~ "NS"
    )
  )

p_c <- ggplot(lusc_w, aes(x = NES_Whole_Raw, y = NES_Adj_Linear_BPtheta, fill = status_lin)) +
  geom_hline(yintercept = 0, color = "#CBD5E1", linewidth = 0.45) +
  geom_vline(xintercept = 0, color = "#CBD5E1", linewidth = 0.45) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
  geom_point(shape = 21, size = 2.8, color = "white", stroke = 0.45) +
  scale_fill_manual(values = c("Concordant" = "#1D4ED8", "Raw_only" = "#D97706", "Adjusted_only" = "#0F766E", "NS" = "#CBD5E1"), name = NULL) +
  annotate("label", x = -2.6, y = 3.0, label = "34 → 32 sig Hallmarks\n5 Raw_only · 3 Adj_only",
           size = 2.15, fill = "#EFF6FF", color = "#1E3A8A", label.size = 0.3, hjust = 0, family = "Arial") +
  scale_x_continuous(limits = c(-3.0, 4.4)) +
  scale_y_continuous(limits = c(-3.0, 4.4)) +
  labs(
    title = "TCGA-LUSC (n = 562): Raw vs Linear",
    subtitle = "RNA-scale linear adjustment preserves rank order",
    x = "Whole Raw NES", y = "Linear BPtheta NES"
  ) +
  theme_pub(8.3) +
  theme(
    legend.position = "inside", legend.position.inside = c(0.80, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "#E2E8F0", linewidth = 0.3),
    panel.grid.major = element_line(color = "#F8FAFC", linewidth = 0.35)
  )

hi_lusc <- lusc_w %>%
  filter(pw_short %in% c("OXIDATIVE_PHOSPHORYLATION","ESTROGEN_RESPONSE_LATE","P53_PATHWAY")) %>%
  mutate(lbl = recode(pw_short,
    "OXIDATIVE_PHOSPHORYLATION" = "OXPHOS\n(+2.00 → +0.84, NS)",
    "ESTROGEN_RESPONSE_LATE" = "Estrogen Late\n(sign flip)",
    "P53_PATHWAY" = "p53 Pathway\n(sign flip)"
  ))

p_d <- ggplot(lusc_w, aes(x = NES_Adj_Linear_BPtheta, y = NES_Adj_CLR_Ptheta)) +
  annotate("rect", xmin = 0, xmax = 4.4, ymin = -3.0, ymax = 0, fill = "#FEF2F2", alpha = 0.72) +
  annotate("rect", xmin = -3.0, xmax = 0, ymin = 0, ymax = 4.4, fill = "#FEF2F2", alpha = 0.72) +
  annotate("text", x = 4.2, y = -2.8, label = "Sign-flip quadrant", hjust = 1, size = 2.0, fontface = "italic", color = "#B91C1C", family = "Arial") +
  geom_hline(yintercept = 0, color = "#94A3B8", linewidth = 0.45) +
  geom_vline(xintercept = 0, color = "#94A3B8", linewidth = 0.45) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
  geom_point(fill = "#94A3B8", shape = 21, size = 2.5, color = "white", stroke = 0.4, alpha = 0.85) +
  geom_point(data = hi_lusc, fill = "#DC2626", shape = 21, size = 3.8, color = "#0F172A", stroke = 0.65) +
  ggrepel::geom_text_repel(data = hi_lusc, aes(label = lbl),
                           size = 2.25, fontface = "bold", color = "#991B1B", box.padding = 0.45, segment.size = 0.35, seed = 42, family = "Arial") +
  scale_x_continuous(limits = c(-3.0, 4.4)) +
  scale_y_continuous(limits = c(-3.0, 4.4)) +
  labs(
    title = "TCGA-LUSC (n = 562): Linear vs CLR",
    subtitle = "CLR drops OXPHOS & flips Estrogen Late and p53",
    x = "Linear BPtheta NES", y = "CLR(BPtheta) NES"
  ) +
  theme_pub(8.3)

bot_5 <- (p_b | p_c | p_d) + plot_layout(widths = c(1.10, 1.00, 1.00))
fig6 <- (p_a / bot_5) +
  plot_layout(heights = c(1.58, 1.00)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(plot.tag = element_text(size = 13, face = "bold", family = "Arial"))
  )

save_pub_figure(fig6, "Figure6", width = 14.8, height = 12.6, out_dir = FIG_NC)
cat("[DONE] Standalone relative-path TCGA tables + Figure 6 rebuilt!\n")
