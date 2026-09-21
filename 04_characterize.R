# 04_characterize.R -- subtype characterization: DE, pathways (GSVA/ssGSEA), immune deconvolution
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata"); figdir <- file.path(outdir, "figures"); tbl <- file.path(outdir, "tables")

S1 <- readRDS(file.path(rdata, "S1_assembled.rds"))
S3 <- readRDS(file.path(rdata, "S3_cluster.rds"))
mat_tumor <- S1$mat_tumor; genes <- S1$genes
meta_tumor <- S3$meta_tumor; subtype <- S3$subtype
stopifnot(ncol(mat_tumor) == length(subtype))
cat("Tumors:", ncol(mat_tumor), " Subtypes:", table(subtype), "\n"); flush.console()

# ---------- (1) Differential expression per subtype vs rest (limma) ----------
design <- model.matrix(~ 0 + subtype)
levs <- levels(factor(subtype)); colnames(design) <- levs
K <- length(levs)
cm <- matrix(0, nrow = K, ncol = K, dimnames = list(levs, paste0(levs, "vsRest")))
for (i in 1:K) {
  cm[i, i] <- 1
  cm[-i, i] <- -1 / (K - 1)
}
fit <- lmFit(mat_tumor, design)
fit <- contrasts.fit(fit, cm)
fit <- eBayes(fit, trend = FALSE)
deg_list <- list()
for (s in levs) {
  tt <- topTable(fit, coef = paste0(s, "vsRest"), n = Inf, sort.by = "t")
  tt$subtype <- s
  tt$gene <- rownames(tt)
  deg_list[[s]] <- tt
}
deg_all <- do.call(rbind, deg_list)
deg_sig <- deg_all[deg_all$adj.P.Val < 0.05 & abs(deg_all$logFC) >= 1, ]
write.csv(deg_all, file.path(tbl, "S4_all_DEGs_subtype_vs_rest.csv"), row.names = FALSE)
write.csv(deg_sig, file.path(tbl, "S4_significant_DEGs_subtype_vs_rest.csv"), row.names = FALSE)
# top 30 per subtype by |logFC| for the heatmap
top_genes <- unique(unlist(lapply(deg_list, function(tt) head(rownames(tt[order(-abs(tt$logFC)),]), 30))))
cat("Significant DEGs (FDR<0.05, |log2FC|>=1):\n"); print(table(deg_sig$subtype)); flush.console()
write.csv(as.data.frame(table(deg_sig$subtype)), file.path(tbl, "S4_DEG_counts_per_subtype.csv"), row.names = FALSE)

# ---------- (2) Pathway activity via ssGSEA (GSVA) ----------
build_gsets <- function(collection, subcol = NULL) {
  if (is.null(subcol)) d <- msigdbr(collection = collection) else
    d <- msigdbr(collection = collection, subcollection = subcol)
  lst <- split(d$gene_symbol, d$gs_name)
  # keep only gene sets with >=5 genes present in our matrix
  present <- rownames(mat_tumor)
  lst <- lst[sapply(lst, function(v) sum(v %in% present) >= 5)]
  lst <- lapply(lst, function(v) v[v %in% present])
  lst
}
gs_h <- build_gsets("H"); cat("Hallmark sets:", length(gs_h), "\n"); flush.console()
gs_k <- build_gsets("C2", "CP:KEGG_LEGACY"); cat("KEGG sets:", length(gs_k), "\n"); flush.console()
gs_r <- build_gsets("C2", "CP:REACTOME"); cat("Reactome sets:", length(gs_r), "\n"); flush.console()
gs_imm <- build_gsets("C7"); cat("Immune (C7) sets:", length(gs_imm), "\n"); flush.console()

run_ssgsea <- function(gsets) {
  gp <- GSVA::ssgseaParam(as.matrix(mat_tumor), gsets)
  GSVA::gsva(gp, verbose = FALSE)
}
ss_h <- run_ssgsea(gs_h); ss_k <- run_ssgsea(gs_k); ss_r <- run_ssgsea(gs_r)
ss_imm <- run_ssgsea(gs_imm)
cat("ssGSEA done.\n"); flush.console()

# pathway enrichment summary per subtype (leading subtype = highest mean, KW test)
summarize_pathways <- function(scores, collection_name) {
  subs <- levels(factor(subtype))
  out <- data.frame()
  for (gs in rownames(scores)) {
    vals <- scores[gs, ]
    kw <- kruskal.test(vals ~ factor(subtype))$p.value
    means <- sapply(subs, function(s) mean(vals[subtype == s]))
    lead <- subs[which.max(means)]
    out <- rbind(out, data.frame(collection = collection_name, geneset = gs,
                                 kruskal_p = kw,
                                 mean_S1 = means[1], mean_S2 = means[2], mean_S3 = means[3],
                                 leading_subtype = lead,
                                 effect = max(means) - mean(means[-which.max(means)])))
  }
  out
}
pw_h <- summarize_pathways(ss_h, "Hallmark")
pw_k <- summarize_pathways(ss_k, "KEGG")
pw_r <- summarize_pathways(ss_r, "Reactome")
pw_all <- rbind(pw_h, pw_k, pw_r)
pw_all$fdr <- p.adjust(pw_all$kruskal_p, method = "BH")
write.csv(pw_all, file.path(tbl, "S4_pathway_enrichment_all.csv"), row.names = FALSE)
# top enriched per subtype per collection (fdr<0.05, leading)
top_pw <- list()
for (s in levels(factor(subtype))) {
  sub <- pw_all[pw_all$leading_subtype == s & pw_all$fdr < 0.05, ]
  sub <- sub[order(-sub$effect), ]
  top_pw[[s]] <- head(sub, 20)
}
saveRDS(list(ss_h = ss_h, ss_k = ss_k, ss_r = ss_r, ss_imm = ss_imm,
             pw_all = pw_all, top_pw = top_pw), file.path(rdata, "S4_pathways.rds"))
cat("Pathway summary done. Significant (fdr<0.05) leading sets per subtype:\n")
for (s in levels(factor(subtype))) cat(" ", s, ":", nrow(top_pw[[s]]), "\n")
flush.console()

# ---------- (3) Immune deconvolution (ssGSEA on immune signatures) ----------
imm_means <- data.frame(t(ss_imm))
imm_means$subtype <- subtype
kw_imm <- data.frame()
for (gs in rownames(ss_imm)) {
  vals <- ss_imm[gs, ]
  kw <- kruskal.test(vals ~ factor(subtype))$p.value
  means <- sapply(levels(factor(subtype)), function(s) mean(vals[subtype == s]))
  kw_imm <- rbind(kw_imm, data.frame(immune_set = gs, kruskal_p = kw,
                                     mean_S1 = means[1], mean_S2 = means[2], mean_S3 = means[3],
                                     leading_subtype = levels(factor(subtype))[which.max(means)]))
}
kw_imm$fdr <- p.adjust(kw_imm$kruskal_p, method = "BH")
# pairwise post-hoc (Wilcoxon) across the 3 subtypes for each significant set, BH-corrected
pairs <- combn(levels(factor(subtype)), 2, simplify = FALSE)
posthoc <- data.frame()
for (gs in kw_imm$immune_set[kw_imm$fdr < 0.05]) {
  vals <- ss_imm[gs, ]
  for (pr in pairs) {
    p <- wilcox.test(vals[subtype == pr[1]], vals[subtype == pr[2]])$p.value
    posthoc <- rbind(posthoc, data.frame(immune_set = gs, group1 = pr[1], group2 = pr[2], p.value = p))
  }
}
if (nrow(posthoc) > 0) posthoc$fdr <- p.adjust(posthoc$p.value, method = "BH")
write.csv(kw_imm, file.path(tbl, "S4_immune_kruskal.csv"), row.names = FALSE)
write.csv(posthoc, file.path(tbl, "S4_immune_posthoc.csv"), row.names = FALSE)
saveRDS(ss_imm, file.path(rdata, "S4_immune_scores.rds"))

# ---------- (4) FIGURES ----------
sub_cols <- c("#1b9e77","#d95f02","#7570b3"); names(sub_cols) <- levels(factor(subtype))

# DE heatmap (z-scored across tumors) for top DE genes
if (length(top_genes) > 1) {
  hm <- mat_tumor[top_genes, , drop = FALSE]
  hm <- t(scale(t(hm)))   # z-score per gene
  ann <- data.frame(Subtype = subtype, row.names = colnames(mat_tumor))
  p <- pheatmap::pheatmap(hm, cluster_rows = TRUE, cluster_cols = TRUE,
                          annotation_col = ann, show_rownames = FALSE,
                          main = "Top DE genes (subtype vs rest)", fontsize = 7)
  save_png(file.path(figdir, "S4_DE_heatmap.png"), 8, 8); print(p); close_fig()
}

# pathway dot plot: top enriched set per subtype, split into SEPARATE figures per
# collection so pathway names are legible (no cramped shared y-axis)
dot_df <- do.call(rbind, top_pw)
if (nrow(dot_df) > 0) {
  dot_df$subtype <- dot_df$leading_subtype
  for (coll in unique(dot_df$collection)) {
    sub <- dot_df[dot_df$collection == coll, ]
    h <- max(5, nrow(sub) / 9)
    ysize <- if (coll == "Reactome") 5 else 7
    p <- ggplot(sub, aes(x = subtype, y = reorder(geneset, effect),
                          size = -log10(fdr), color = effect)) +
      geom_point() + theme_bw() +
      labs(title = paste("Top pathway enrichment -", coll, "(ssGSEA)"),
           y = "Gene set", x = "Subtype") +
      theme(axis.text.y = element_text(size = ysize),
            axis.text.x = element_text(size = 10),
            legend.position = "right")
    save_png(file.path(figdir, paste0("S4_pathway_dotplot_", coll, ".png")), 7, h)
    print(p); close_fig()
  }
}

# immune boxplot: significant immune sets
sig_imm <- kw_imm$immune_set[kw_imm$fdr < 0.05]
if (length(sig_imm) > 0) {
  imm_df <- data.frame(
    score = as.vector(ss_imm[sig_imm, ]),
    set = rep(sig_imm, each = ncol(ss_imm)),
    subtype = rep(subtype, length(sig_imm))
  )
  # show top 12 by KW significance
  top_imm <- head(kw_imm$immune_set[order(kw_imm$fdr)], 12)
  imm_df2 <- imm_df[imm_df$set %in% top_imm, ]
  p <- ggplot(imm_df2, aes(x = subtype, y = score, fill = subtype)) +
    geom_boxplot(alpha = 0.7) + facet_wrap(~set, scales = "free_y") + theme_bw() +
    labs(title = "Immune signature scores by subtype (ssGSEA)", y = "ssGSEA score") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_png(file.path(figdir, "S4_immune_boxplot.png"), 12, 8); print(p); close_fig()
}
cat("Step 4 figures and tables written.\n"); flush.console()
