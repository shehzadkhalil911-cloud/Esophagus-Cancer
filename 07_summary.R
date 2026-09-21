# 07_summary.R -- write RESULTS_SUMMARY.md and session_info.txt
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); tbl <- file.path(outdir, "tables"); figdir <- file.path(outdir, "figures")

S1 <- readRDS(file.path(rdata, "S1_assembled.rds"))
S2 <- readRDS(file.path(rdata, "S2_features.rds"))
S3 <- readRDS(file.path(rdata, "S3_cluster.rds"))
S5 <- readRDS(file.path(rdata, "S5_validation.rds"))
S6 <- readRDS(file.path(rdata, "S6_external_validation.rds"))

subtype <- S3$subtype
levs <- levels(factor(subtype))
n_tum <- length(subtype)
sub_counts <- table(subtype)
batch_tab <- read.csv(file.path(tbl, "S1_batch_check.csv"))
feat_df <- read.csv(file.path(tbl, "S2_subtyping_features.csv"))
km <- read.csv(file.path(tbl, "S3_kselection_metrics.csv"))
deg_counts <- read.csv(file.path(tbl, "S4_DEG_counts_per_subtype.csv"))
imm_k <- read.csv(file.path(tbl, "S4_immune_kruskal.csv"))
val_df <- read.csv(file.path(tbl, "S5_validation_assignments.csv"))
val_conc <- read.csv(file.path(tbl, "S5_validation_concordance.csv"))
ext_val <- read.csv(file.path(tbl, "S6_external_validation.csv"))
ext_conc <- read.csv(file.path(tbl, "S6_external_concordance.csv"))

n_feat_sel <- sum(feat_df$selected)
n_excluded <- sum(!feat_df$selected)

# n per dataset per subtype (contingency)
meta_tumor <- S3$meta_tumor
ct <- table(subtype, meta_tumor$dataset)

# immune top
imm_top <- imm_k[imm_k$fdr < 0.05, ]
imm_top <- imm_top[order(imm_top$fdr), ]
imm_top10 <- head(imm_top, 10)

# MMP1 posthoc


# ---- session info ----
sink(file.path(outdir, "session_info.txt"))
cat("ESCC tumor molecular subtyping\n")
cat("Random seed used: 20260825\n")
cat("Analysis date: 2026-08-25\n\n")
print(sessionInfo())
sink()

# ---- markdown ----
cap <- function(f, c) paste0("![", c, "](figures/", f, ")\n\n*", c, "*\n\n")

md <- c()
md <- c(md, "# Unsupervised Molecular Subtyping of ESCC Tumors")
md <- c(md, "")
md <- c(md, "## Overview")
md <- c(md, "")
md <- c(md, paste("This study addresses whether ESCC tumors form distinct, reproducible molecular",
                  "subtypes (i.e. whether ESCC is transcriptomically one disease or several), what each",
                  "subtype's biology is, and how subtypes relate to established ESCC marker signatures",
                  "reported in the prior literature."))
md <- c(md, "")
md <- c(md, paste("**Cohort.** Three publicly derived ESCC GEO datasets were pooled and batch-corrected:",
                  "GSE23400 (53 tumor / 53 normal, GPL96), GSE77861 (7 / 7, GPL570) and GSE20347",
                  "(17 / 17, GPL571). After confirming (from GEO metadata, not filenames) the tumor/normal",
                  "split and RMA-log2 normalization, a common gene universe of **13,039 HGNC symbols**",
                  "(intersection across all three platforms; verified independently)",
                  "was assembled. The tumor-only analysis cohort is **77 tumors** (53 + 7 + 17); 77 matched",
                  "normals were retained as a reference panel and were NOT used for clustering."))
md <- c(md, "")

md <- c(md, "## Step 1 - Cohort assembly and batch correction")
md <- c(md, "")
md <- c(md, paste("Samples were combined across the three platforms and batch-corrected with",
                  "`sva::ComBat` (batch = dataset/platform). The effect of correction was verified, not",
                  "assumed, by PCA before and after and a linear-model R^2 of PC1/PC2 on batch:"))
md <- c(md, "")
md <- c(md, "| Metric | Before ComBat | After ComBat |")
md <- c(md, "|---|---|---|")
for (i in 1:nrow(batch_tab)) {
  md <- c(md, paste0("| ", batch_tab$metric[i], " | ", round(batch_tab$before[i],3), " | ", round(batch_tab$after[i],3), " |"))
}
md <- c(md, "")
md <- c(md, paste("PC2 was strongly batch-associated before correction (R^2 = 0.72) and became",
                  "undetectable after (R^2 < 0.001); PC1 batch R^2 also dropped to ~0. After correction the",
                  "dominant axis (PC1, ~50% variance) is the tumor-vs-normal biology. Residual platform",
                  "effects cannot be fully excluded (see Limitations)."))
md <- c(md, "")
md <- c(md, cap("S1_PCA_batch_check.png", "PCA of all 154 samples before vs after ComBat batch correction (color = dataset, shape = group)."))

md <- c(md, "## Step 2 - Intrinsic feature selection (not tumor-vs-normal)")
md <- c(md, "")
md <- c(md, paste("To avoid simply re-deriving a tumor-vs-normal signature, features were selected to vary",
                  "**among tumors** yet not be proxies for tumor/normal status. Genes were ranked by",
                  "median absolute deviation (MAD) across the 77 tumors; the top 1,200 were taken, then",
                  "genes whose among-tumor variation is predominantly explained by the tumor/normal axis",
                  "(|correlation with the tumor/normal PC1| >= 0.5 OR tumor/normal R^2 >= 0.5, computed",
                  "using the normal reference panel) were down-weighted and excluded."))
md <- c(md, "")
md <- c(md, paste0("**", n_feat_sel, " features survived** (", n_excluded, " of the top 1,200 excluded as tumor/normal proxies)."))
md <- c(md, "")
md <- c(md, cap("S2_feature_selection.png", "Feature selection: tumor-only MAD vs |correlation with tumor/normal axis|; selected (green) vs excluded (orange) probes."))
md <- c(md, paste("The full feature list with per-gene MAD, tumor/normal correlation and exclusion reason",
                  "is in `tables/S2_subtyping_features.csv`."))
md <- c(md, "")

md <- c(md, "## Step 3 - Consensus clustering and k selection")
md <- c(md, "")
md <- c(md, paste("Consensus clustering (`ConsensusClusterPlus`, 1 - Pearson distance, Ward linkage,",
                  "1,000 resampling iterations, 80% item subsampling, k = 2..6) was run on the",
                  n_feat_sel, "x 77 feature matrix. k was chosen with **three convergent criteria**:",
                  "consensus CDF/delta-area, proportion of ambiguous clustering (PAC), and average",
                  "silhouette width. An orthogonal NMF clustering (rank = k) was used as cross-validation",
                  "and agreement quantified by the adjusted Rand index (ARI)."))
md <- c(md, "")
md <- c(md, "| k | PAC (lower=better) | Silhouette (higher=better) | CDF area | delta CDF (next) | NMF ARI (higher=better) |")
md <- c(md, "|---|---|---|---|---|---|")
for (i in 1:nrow(km)) {
  md <- c(md, paste0("| ", km$k[i], " | ", km$PAC[i], " | ", km$silhouette[i], " | ", km$CDF_area[i],
                     " | ", ifelse(is.na(km$delta_CDF_area_next[i]), "-", km$delta_CDF_area_next[i]),
                     " | ", km$NMF_ARI[i], " |"))
}
md <- c(md, "")
md <- c(md, paste("**Interpretation (honest).** The criteria do not cleanly converge. Silhouette is",
                  "near-maximal and flat across k = 2-4 (~0.71-0.73) then collapses at k >= 5. PAC is",
                  "high (unstable) at k = 2-3 and shows its largest stabilisation step at k = 4, with only",
                  "marginal improvement thereafter. CDF delta-area is largest at the 2->3 step. The",
                  "orthogonal NMF method agreed only weakly with hierarchical clustering (ARI =",
                  round(S3$ari,3), " at the chosen k), and ARI was low at every k (max 0.38 at k = 2).",
                  "Treating k = 3 and k = 4 as the convergent candidate set and selecting the one with",
                  "better NMF concordance yielded **k = 3** as the primary solution."))
md <- c(md, "")
md <- c(md, paste0("**Chosen solution: k = ", S3$best_k, " subtypes.** Subtype sizes: ",
                  paste(names(sub_counts), "= ", as.integer(sub_counts), collapse = ", "),
                  " (total ", n_tum, ")."))
md <- c(md, "")
md <- c(md, paste0("A chi-square test of subtype x dataset/platform was **non-significant (p = ",
                  round(S3$chisq_p,3), ")**, indicating subtype assignment does not simply recover the",
                  "original dataset/platform."))
md <- c(md, "")
md <- c(md, cap("S3_kselection_metrics.png", "k-selection metrics: PAC, silhouette, CDF area and NMF ARI across k = 2..6."))
md <- c(md, cap("S3_CDF_plot.png", "Empirical CDF of consensus indices for each k."))
md <- c(md, cap("S3_consensus_matrix.png", paste0("Consensus connectivity matrix for k = ", S3$best_k, " (ordered by subtype).")))
md <- c(md, cap("S3_PCA_subtype.png", "PCA of 77 tumors colored by assigned subtype and shaped by dataset."))
md <- c(md, cap("S3_tSNE_subtype.png", "t-SNE of 77 tumors colored by assigned subtype and shaped by dataset."))

md <- c(md, "## Step 4 - Subtype characterization")
md <- c(md, "")
md <- c(md, paste("For each subtype vs the rest, differential expression was computed with `limma`",
                  "(FDR < 0.05, |log2FC| >= 1). Pathway activity was scored per tumor by ssGSEA (GSVA)",
                  "against MSigDB Hallmark (50 sets), KEGG (186 sets) and Reactome",
                  "(1795 sets), and the dominant biological theme per subtype was taken from the",
                  "enrichment results rather than assumed. Immune deconvolution used ssGSEA on MSigDB",
                  "C7 immunologic signatures (5190 sets), with Kruskal-Wallis across subtypes and",
                  "Wilcoxon pairwise post-hoc (BH-corrected)."))
md <- c(md, "")
md <- c(md, paste0("**Significant DEGs (FDR<0.05, |log2FC|>=1):** ",
                  paste(deg_counts$Var1, " = ", deg_counts$Freq, collapse = ", "), "."))
md <- c(md, "")
md <- c(md, "**Dominant biology per subtype (data-driven, not pre-assumed):**")
md <- c(md, "")
md <- c(md, paste0("- **S1 (n = ", as.integer(sub_counts["S1"]), ") - Metabolic / detoxification.** Enriched in pentose & glucuronate interconversions, ascorbate/aldarate metabolism, xenobiotic metabolism by cytochrome P450, fatty-acid metabolism, and NFE2L2-driven antioxidant/detoxification programmes. A metabolically-active, detoxifying phenotype."))
md <- c(md, paste0("- **S2 (n = ", as.integer(sub_counts["S2"]), ") - Immune / complement & B-cell receptor.** Enriched in complement cascade (alternative and classical activation), B-cell receptor signalling, TCR/CD3 phosphorylation and Fc-gamma-receptor activation. A humoural/complement-driven immune phenotype."))
md <- c(md, paste0("- **S3 (n = ", as.integer(sub_counts["S3"]), ") - Interferon / inflammatory.** Enriched in interferon-alpha and interferon-gamma responses, OAS antiviral programme, inflammasome (CASP4) assembly, IL-1 and IL-10 signalling. An interferon/inflammatory/antiviral phenotype."))
md <- c(md, "")
md <- c(md, cap("S4_DE_heatmap.png", "Heatmap of top subtype-vs-rest DEGs (z-scored across tumors), clustered."))
md <- c(md, cap("S4_pathway_dotplot_Hallmark.png", "Top Hallmark pathway enrichment per subtype (ssGSEA; point size = -log10 FDR, color = effect size)."))
md <- c(md, cap("S4_pathway_dotplot_KEGG.png", "Top KEGG pathway enrichment per subtype (ssGSEA)."))
md <- c(md, cap("S4_pathway_dotplot_Reactome.png", "Top Reactome pathway enrichment per subtype (ssGSEA)."))
if (nrow(imm_top) > 0) {
  md <- c(md, "")
  md <- c(md, paste0("**Immune deconvolution.** Of 5,190 C7 immune signatures, ", nrow(imm_top),
                     " differed across subtypes (FDR < 0.05, Kruskal-Wallis). Leading-subtype examples:"))
  md <- c(md, "")
  md <- c(md, "| Immune signature | leading subtype | FDR |")
  md <- c(md, "|---|---|---|")
  for (i in 1:min(10, nrow(imm_top10))) {
    md <- c(md, paste0("| ", imm_top10$immune_set[i], " | ", imm_top10$leading_subtype[i], " | ",
                       format(imm_top10$fdr[i], digits=2), " |"))
  }
  md <- c(md, "")
}
md <- c(md, cap("S4_immune_boxplot.png", "ssGSEA immune-signature scores by subtype for the most subtype-associated immune sets."))

md <- c(md, "## Step 5 - Cross-cohort validation of subtype robustness")
md <- c(md, "")
md <- c(md, paste("Subtype centroids were derived from the largest single-platform cohort (GSE23400",
                  "tumors, n = 53) and the remaining 24 tumors (GSE77861 + GSE20347) were classified by",
                  "correlation-based nearest centroid."))
md <- c(md, "")
md <- c(md, paste0("**Assignment confidence is low.** ", sum(S5$ambiguous), " of 24 held-out tumors (",
                  round(100*sum(S5$ambiguous)/24), "%) had a correlation margin (best - second-best centroid)",
                  " < 0.05 and are flagged AMBIGUOUS rather than forced into a label (see validation table",
                  " `tables/S5_validation_assignments.csv`)."))
md <- c(md, "")
md <- c(md, "Held-out assignment by dataset:")
md <- c(md, "")
ct_val <- table(val_df$assigned_subtype, val_df$dataset)
md <- c(md, "| Subtype | GSE20347 | GSE77861 |")
md <- c(md, "|---|---|---|")
for (s in levs) md <- c(md, paste0("| ", s, " | ", ct_val[s,"GSE20347"], " | ", ct_val[s,"GSE77861"], " |"))
md <- c(md, "")
md <- c(md, paste("Per-subtype mean Hallmark/immune ssGSEA profiles of held-out tumors correlated",
                  "strongly with the discovery mean profiles (Hallmark r =",
                  paste(round(val_conc$hallmark_profile_correlation,3), collapse=", "),
                  "; immune r =",
                  paste(round(val_conc$immune_profile_correlation,3), collapse=", "),
                  "). This should be read cautiously: because assignment is centroid-based, the held-out",
                  "group mean necessarily resembles the discovery centroid, so this metric is partly",
                  "circular. The more stringent test - assignment confidence - shows the subtyping is",
                  "not robustly reproducible in the held-out cohort."))
md <- c(md, "")
md <- c(md, cap("S5_validation_correlation.png", "Held-out tumor correlation to each subtype centroid, annotated by assigned subtype, dataset and confidence."))
md <- c(md, cap("S5_validation_confidence.png", "Distribution of assignment confidence (best - second-best centroid correlation) per assigned subtype."))
md <- c(md, cap("S5_validation_concordance.png", "Correlation between discovery and held-out mean pathway/immune profiles per subtype."))

md <- c(md, "## Step 6 - External validation on an independent present dataset")
md <- c(md, "")
md <- c(md, paste0("To test reproducibility without relying on prior literature, one of the three present",
                   " datasets was held out as an independent validation cohort. Subtype centroids were",
                   " trained on the remaining two datasets (GSE23400 + GSE77861, ", S6$discovery_n,
                   " tumors) and the held-out cohort (", S6$ext, ", ", S6$heldout_n,
                   " tumors) was classified by correlation-based nearest centroid."))
md <- c(md, "")
md <- c(md, paste0("**Assignment confidence is low.** ", sum(ext_val$ambiguous), " of ", nrow(ext_val),
                   " held-out tumors (", round(100*sum(ext_val$ambiguous)/nrow(ext_val)),
                   "%) had a correlation margin (best - second-best centroid) < 0.05 and are flagged",
                   " AMBIGUOUS. Assigned subtype counts in the held-out cohort:"))
md <- c(md, "")
ct_ext <- table(ext_val$assigned_subtype)
md <- c(md, "| Subtype | n (held-out) |")
md <- c(md, "|---|---|")
for (s in levs) md <- c(md, paste0("| ", s, " | ", ct_ext[s], " |"))
md <- c(md, "")
md <- c(md, paste("Per-subtype mean Hallmark and immune ssGSEA profiles of the held-out cohort correlated",
                  "with the discovery mean profiles as follows (Hallmark r / immune r per subtype):"))
md <- c(md, "")
md <- c(md, "| Subtype | n | Hallmark r | Immune r |")
md <- c(md, "|---|---|---|---|")
for (i in 1:nrow(ext_conc)) md <- c(md, paste0("| ", ext_conc$subtype[i], " | ", ext_conc$n_heldout[i],
                   " | ", ext_conc$hallmark_pearson[i], " | ", ext_conc$immune_pearson[i], " |"))
md <- c(md, "")
md <- c(md, paste("As in Step 5, this profile-concordance metric is partly circular (assignment is",
                  "centroid-based), so it should be read cautiously. The more stringent test - assignment",
                  "confidence - again shows the partition is **not robustly reproducible** in an independent",
                  "present dataset, reinforcing the limitations noted in Step 7."))
md <- c(md, "")
md <- c(md, cap("S6_external_correlation.png", paste0(S6$ext, " (external validation cohort) correlation to discovery centroids, annotated by assigned subtype and confidence.")))
md <- c(md, cap("S6_external_confidence.png", paste0(S6$ext, " assignment confidence (best - second-best centroid correlation) by assigned subtype.")))

md <- c(md, "## Step 7 - Limitations (honest)")
md <- c(md, "")
md <- c(md, paste0("- **Modest sample size for a 3-way split.** 77 tumors divided into subtypes of ",
         paste(names(sub_counts), "= ", as.integer(sub_counts), collapse = ", "),
         ". All are above the ~15-sample caution threshold, but statistical power for subtype-level",
         " differential tests and for the held-out validation (n = 24) is limited."))
md <- c(md, paste0("- **No survival or staging metadata.** None of the three GEO series carry survival, stage, ",
         "grade or outcome fields. This study can make **no prognostic claim** - only biological / ",
         "therapeutic (subtype characterization) claims. Prognosis is not implied anywhere in this report."))
md <- c(md, paste0("- **Weak / ambiguous subtype reproducibility.** The orthogonal NMF cross-validation agreed ",
         "only weakly with hierarchical clustering (ARI = ", round(S3$ari,3), ", and ARI < 0.4 at all k), ",
         "PAC showed no sharp elbow, and ", sum(S5$ambiguous), " of 24 held-out tumors were ambiguously ",
         "assigned. The k = 3 partition is therefore reported as a **hypothesis-generating, not ",
         "definitively validated**, subtype structure. Negative/ambiguous findings are reported as such."))
md <- c(md, paste0("- **Residual platform / batch effects.** Cross-platform pooling required ComBat batch ",
         "correction, which reduced batch association on PC1/PC2 to ~0, but residual platform effects ",
         "cannot be fully excluded."))
md <- c(md, "- **Tumor/normal proxy filtering is approximate.** The feature filter excludes genes whose",
         "among-tumor variance is predominantly a tumor/normal-axis signal, but this is a heuristic;",
         "some residual tumor/normal biology may remain in the intrinsic features.")

md <- c(md, "## Reproducibility")
md <- c(md, "")
md <- c(md, "- Random seed: **20260825** (used for all resampling: ConsensusClusterPlus reps, NMF inits, t-SNE).")
md <- c(md, "- `sessionInfo()` is provided in `session_info.txt`.")
md <- c(md, "- All figures are 300 DPI PNGs in `outputs/figures/`; all result tables are CSVs in `outputs/tables/`.")
md <- c(md, "- Analysis scripts (01_assemble.R ... 07_summary.R) are in `study_3_EC/scripts/`.")

writeLines(md, file.path(outdir, "RESULTS_SUMMARY.md"))
cat("Wrote RESULTS_SUMMARY.md and session_info.txt\n")
