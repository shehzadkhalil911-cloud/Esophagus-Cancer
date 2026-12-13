## Corrected WGCNA (GSE23400) + cross-cohort module check (GSE53625)
## Fixes vs original: no forced inclusion of low-variance cuproptosis genes (circularity),
## kME computed for ALL genes against correctly named eigengenes, paired module-trait test,
## variance-matched null for cuproptosis placement, module replication in GSE53625.
suppressMessages({library(WGCNA); library(limma)}); options(stringsAsFactors = FALSE)
allowWGCNAThreads(2); set.seed(12345)
D <- paste0(Sys.getenv("ECC_PROJECT", ".."), "/"); OUT <- "output"
e1 <- as.matrix(read.csv(file.path(D, "data/processed_expr_gene.csv"), row.names = 1, check.names = FALSE))
grp <- ifelse(grepl("T$", colnames(e1)), "Tumor", "Normal"); pat <- substr(colnames(e1), 1, 4)
core21 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","DLST","MTF1","GLS","CDKN2A","SLC31A1","ATP7A","ATP7B","DBT","GCSH","HSPB1","HSPA9","NLRP3","NFE2L2","SLC31A2")
pro7 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB")

mad_g <- apply(e1, 1, mad); top <- names(sort(mad_g, decreasing = TRUE))[1:5000]
datExpr <- t(e1[top, ])
cat("cuproptosis core genes among top-5000 MAD genes:", sum(core21 %in% top), "\n")
gsg <- goodSamplesGenes(datExpr, verbose = 0); stopifnot(gsg$allOK)

sft <- pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "signed", corFnc = "bicor",
                         corOptions = list(maxPOutliers = 0.05), verbose = 0)
fi <- sft$fitIndices; fi$signedR2 <- -sign(fi$slope) * fi$SFT.R.sq
pw <- fi$Power[which(fi$signedR2 >= 0.85)[1]]; if (is.na(pw)) pw <- 12
cat("power =", pw, " signed R2 =", round(fi$signedR2[fi$Power == pw], 3), " mean k =", round(fi$mean.k.[fi$Power == pw], 1), "\n")
write.csv(fi, file.path(OUT, "wgcna_soft_threshold.csv"), row.names = FALSE)

net <- blockwiseModules(datExpr, power = pw, networkType = "signed", TOMType = "signed",
                        corType = "bicor", maxPOutliers = 0.05, maxBlockSize = 6000,
                        minModuleSize = 30, deepSplit = 2, mergeCutHeight = 0.25,
                        pamRespectsDendro = FALSE, numericLabels = FALSE, verbose = 0)
mods <- net$colors; MEs <- orderMEs(net$MEs)
print(table(mods))

## module-trait: point-biserial r and paired test on eigengene differences
mt <- do.call(rbind, lapply(colnames(MEs), function(me) {
  x <- MEs[[me]]; d <- sapply(unique(pat), function(p) x[pat == p & grp == "Tumor"] - x[pat == p & grp == "Normal"])
  r <- cor(x, as.numeric(grp == "Tumor"))
  mm <- sub("^ME", "", me); g <- names(mods)[mods == mm]
  data.frame(module = mm, n_genes = length(g), r_tumor = r, p_cor = corPvalueStudent(r, length(x)),
             paired_t_p = t.test(d)$p.value, mean_paired_diff = mean(d))
}))
mt$FDR_paired <- p.adjust(mt$paired_t_p, "BH")
mt$assoc <- ifelse(mt$module == "grey", "unassigned", ifelse(abs(mt$r_tumor) >= 0.5 & mt$FDR_paired < 0.05, "phenotype-associated", "no/weak"))

## kME for ALL 13,631 genes against each eigengene (fixes the original MM bug)
kME <- cor(t(e1), MEs, use = "p"); colnames(kME) <- sub("^ME", "kME_", colnames(kME))
kP  <- corPvalueStudent(kME, ncol(e1))
## DE stats for direction of each module
de <- read.csv(file.path(OUT, "DE_GSE23400_paired_limma.csv"), row.names = 1)
mt$median_member_logFC <- sapply(mt$module, function(m) median(de[names(mods)[mods == m], "logFC"]))
mt$prop_members_up <- sapply(mt$module, function(m) mean(de[names(mods)[mods == m], "logFC"] > 0))
mt$n_strict_DEGs <- sapply(mt$module, function(m) { g <- names(mods)[mods == m]; sum(de[g, "adj.P.Val"] < .05 & abs(de[g, "logFC"]) > 1) })
## hub genes (top 10 kME within module)
mt$top_hubs <- sapply(mt$module, function(m) {
  if (m == "grey") return(""); g <- names(mods)[mods == m]; k <- kME[g, paste0("kME_", m)]
  paste(head(g[order(-k)], 10), collapse = ", ") })
print(mt[, -ncol(mt)], digits = 3); write.csv(mt, file.path(OUT, "wgcna_module_trait.csv"), row.names = FALSE)

## cuproptosis placement via kME (all genes) vs SD-matched random genes
sd_all <- apply(e1, 1, sd); bins <- cut(rank(sd_all), 20, labels = FALSE); names(bins) <- rownames(e1)
nonGrey <- setdiff(unique(mods), "grey"); kcols <- paste0("kME_", nonGrey)
maxk <- apply(abs(kME[, kcols, drop = FALSE]), 1, max)
bestm <- nonGrey[apply(abs(kME[, kcols, drop = FALSE]), 1, which.max)]
cp <- data.frame(gene = core21, in_network = core21 %in% top, assigned_module = ifelse(core21 %in% top, mods[core21], "not in network"),
                 best_module_by_kME = bestm[match(core21, rownames(e1))], max_abs_kME = maxk[core21],
                 kME_best = kME[cbind(core21, paste0("kME_", bestm[match(core21, rownames(e1))]))],
                 SD = sd_all[core21], SD_percentile = rank(sd_all)[core21] / length(sd_all))
print(cp, digits = 3)
obs <- mean(maxk[core21]); B <- 5000
null <- replicate(B, mean(maxk[vapply(bins[core21], function(k) { p <- names(bins)[bins == k]; p[sample.int(length(p), 1)] }, "")]))
obs7 <- mean(maxk[pro7]); null7 <- replicate(B, mean(maxk[vapply(bins[pro7], function(k) { p <- names(bins)[bins == k]; p[sample.int(length(p), 1)] }, "")]))
plc <- data.frame(set = c("core21", "pro7"), observed_mean_max_abs_kME = c(obs, obs7),
                  null_mean = c(mean(null), mean(null7)), p_lower = c((1 + sum(null <= obs)) / (B + 1), (1 + sum(null7 <= obs7)) / (B + 1)),
                  p_upper = c((1 + sum(null >= obs)) / (B + 1), (1 + sum(null7 >= obs7)) / (B + 1)))
print(plc); write.csv(cp, file.path(OUT, "wgcna_cuproptosis_placement.csv"), row.names = FALSE)
write.csv(plc, file.path(OUT, "wgcna_cuproptosis_placement_null.csv"), row.names = FALSE)
write.csv(data.frame(gene = rownames(kME), module = ifelse(rownames(kME) %in% names(mods), mods[rownames(kME)], "not in network"), kME),
          file.path(OUT, "wgcna_kME_all_genes.csv"), row.names = FALSE)

## replication in GSE53625: eigengene of the same gene sets, paired tumour-normal test; kME concordance
L <- readRDS(file.path(OUT, "GSE53625_symbol_expr.rds")); e2 <- L$e2; m2 <- L$m2
rep <- do.call(rbind, lapply(nonGrey, function(mm) {
  g <- intersect(names(mods)[mods == mm], rownames(e2)); X <- t(e2[g, ])
  me <- moduleEigengenes(X, rep(mm, length(g)))$eigengenes[[1]]
  d <- sapply(unique(m2$patient), function(p) me[m2$patient == p & m2$group == "Tumor"] - me[m2$patient == p & m2$group == "Normal"])
  k1 <- kME[g, paste0("kME_", mm)]; k2 <- cor(X, me)
  data.frame(module = mm, n_shared = length(g), r_tumor_53625 = cor(me, as.numeric(m2$group == "Tumor")),
             paired_t_p_53625 = t.test(d)$p.value, kME_cor_across_cohorts = cor(k1, k2),
             prop_var_explained_53625 = moduleEigengenes(X, rep(mm, length(g)))$varExplained[[1]])
}))
rep$discovery_r_tumor <- mt$r_tumor[match(rep$module, mt$module)]
print(rep, digits = 3); write.csv(rep, file.path(OUT, "wgcna_module_replication_GSE53625.csv"), row.names = FALSE)
saveRDS(list(net = net, MEs = MEs, mods = mods, fi = fi, pw = pw, grp = grp, pat = pat, mt = mt), file.path(OUT, "wgcna_objects.rds"))
