## Paired DE, replication, and cuproptosis hypothesis tests in GSE23400 (discovery)
## and GSE53625 (independent validation). R 4.4 / limma.
suppressMessages({library(limma); library(data.table)})
set.seed(12345)
OUT <- "output"
D   <- paste0(Sys.getenv("ECC_PROJECT", ".."), "/")

## ---------------------------------------------------------------- data
e1 <- as.matrix(read.csv(file.path(D, "data/processed_expr_gene.csv"), row.names = 1, check.names = FALSE))
pa <- read.csv(file.path(D, "data/probe_annotation.csv"))
sym2ez1 <- tapply(pa$ENTREZID, pa$SYMBOL, function(v) v[1])
m1 <- data.frame(sample = colnames(e1), patient = substr(colnames(e1), 1, 4),
                 group = ifelse(grepl("T$", colnames(e1)), "Tumor", "Normal"))
L2 <- readRDS(file.path(OUT, "GSE53625_gene.rds"))
e2 <- L2$expr; m2 <- L2$meta; sym2 <- L2$sym
rownames(e2) <- sym2$symbol[match(rownames(e2), sym2$entrez)]
e2 <- e2[!is.na(rownames(e2)) & rownames(e2) != "" & !duplicated(rownames(e2)), ]
m2 <- m2[match(colnames(e2), m2$gsm), ]
m2$group <- m2$tissue_type

paired_fit <- function(e, patient, group) {
  pt <- factor(patient); gr <- factor(group, levels = c("Normal", "Tumor"))
  des <- model.matrix(~ pt + gr)
  fit <- eBayes(lmFit(e, des))
  tt  <- topTable(fit, coef = "grTumor", number = Inf, sort.by = "none", confint = TRUE)
  list(fit = fit, tt = tt, des = des, coef = "grTumor")
}
r1 <- paired_fit(e1, m1$patient, m1$group)
r2 <- paired_fit(e2, m2$patient, m2$group)
for (nm in c("r1", "r2")) {
  tt <- get(nm)$tt
  cat(nm, ": strict DEGs", sum(tt$adj.P.Val < .05 & abs(tt$logFC) > 1),
      " up", sum(tt$adj.P.Val < .05 & tt$logFC > 1), " down", sum(tt$adj.P.Val < .05 & tt$logFC < -1),
      " | FDR<0.05 any:", sum(tt$adj.P.Val < .05), "of", nrow(tt), "\n")
}
write.csv(r1$tt, file.path(OUT, "DE_GSE23400_paired_limma.csv"))
write.csv(r2$tt, file.path(OUT, "DE_GSE53625_paired_limma.csv"))

## sensitivity: drop pairs containing the 3 QC-flagged normals
keep <- !(m1$patient %in% c("AE06", "AE42", "AE45"))
r1s <- paired_fit(e1[, keep], m1$patient[keep], m1$group[keep])
s0 <- rownames(r1$tt)[r1$tt$adj.P.Val < .05 & abs(r1$tt$logFC) > 1]
s1 <- rownames(r1s$tt)[r1s$tt$adj.P.Val < .05 & abs(r1s$tt$logFC) > 1]
sens <- data.frame(analysis = c("all 53 pairs", "50 pairs (QC-flagged excluded)"),
                   n_DEG = c(length(s0), length(s1)),
                   overlap_with_primary = c(length(s0), length(intersect(s0, s1))),
                   logFC_correlation = c(1, cor(r1$tt$logFC, r1s$tt[rownames(r1$tt), "logFC"])))
write.csv(sens, file.path(OUT, "sensitivity_QC_outliers.csv"), row.names = FALSE); print(sens)

## ---------------------------------------------------------------- replication of DEG signature
sh <- intersect(rownames(r1$tt), rownames(r2$tt))
a <- r1$tt[sh, ]; b <- r2$tt[sh, ]
degs <- sh[a$adj.P.Val < .05 & abs(a$logFC) > 1]
rep <- data.frame(
  shared_genes = length(sh),
  logFC_pearson_all = cor(a$logFC, b$logFC),
  logFC_spearman_all = cor(a$logFC, b$logFC, method = "spearman"),
  discovery_DEGs_shared = length(degs),
  same_direction = sum(sign(a[degs, "logFC"]) == sign(b[degs, "logFC"])),
  same_direction_FDR05 = sum(sign(a[degs, "logFC"]) == sign(b[degs, "logFC"]) & b[degs, "adj.P.Val"] < .05),
  same_direction_strict = sum(sign(a[degs, "logFC"]) == sign(b[degs, "logFC"]) & b[degs, "adj.P.Val"] < .05 & abs(b[degs, "logFC"]) > 1),
  logFC_pearson_DEGs = cor(a[degs, "logFC"], b[degs, "logFC"]))
write.csv(rep, file.path(OUT, "replication_DEG_signature.csv"), row.names = FALSE); print(t(rep))
write.csv(data.frame(gene = sh, logFC_23400 = a$logFC, logFC_53625 = b$logFC, FDR_23400 = a$adj.P.Val,
                     FDR_53625 = b$adj.P.Val, DEG_23400 = sh %in% degs), file.path(OUT, "crosscohort_logFC.csv"), row.names = FALSE)

## ---------------------------------------------------------------- cuproptosis gene sets
core21 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","DLST","MTF1","GLS","CDKN2A",
            "SLC31A1","ATP7A","ATP7B","DBT","GCSH","HSPB1","HSPA9","NLRP3","NFE2L2","SLC31A2")
pro7  <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB")      # Tsvetkov 2022 sensitising (lipoylation/PDH) genes
anti3 <- c("MTF1","GLS","CDKN2A")                                  # Tsvetkov 2022 resistance genes
tsv10 <- c(pro7, anti3)
cu_transport <- c("SLC31A1","SLC31A2","ATP7A","ATP7B")
expd <- read.csv(file.path(D, "Cuproptosis genes.csv"))[[1]]
mito_ctx <- setdiff(expd, core21)

sets <- list(core21 = core21, tsvetkov10 = tsv10, pro_lipoylation7 = pro7, anti3 = anti3,
             copper_transport4 = cu_transport, mito_context_expanded = mito_ctx)

settests <- function(r, e, label) {
  idx <- ids2indices(sets, rownames(e))
  ro  <- roast(e, idx, design = r$des, contrast = ncol(r$des), nrot = 9999)
  ca  <- camera(e, idx, design = r$des, contrast = ncol(r$des), inter.gene.cor = NA)  # estimated correlation
  ca01<- camera(e, idx, design = r$des, contrast = ncol(r$des))                       # default 0.01 prior
  # background prevalence of DE (competitive reference)
  tt <- r$tt
  bg <- c(any = mean(tt$adj.P.Val < .05), strict = mean(tt$adj.P.Val < .05 & abs(tt$logFC) > 1))
  out <- do.call(rbind, lapply(names(sets), function(s) {
    g <- intersect(sets[[s]], rownames(e))
    data.frame(cohort = label, set = s, n_genes = length(g),
               n_FDR05 = sum(tt[g, "adj.P.Val"] < .05), prop_FDR05 = mean(tt[g, "adj.P.Val"] < .05),
               background_prop_FDR05 = bg["any"],
               fisher_p_vs_background = fisher.test(matrix(c(sum(tt[g, "adj.P.Val"] < .05), sum(tt[g, "adj.P.Val"] >= .05),
                   sum(tt$adj.P.Val < .05) - sum(tt[g, "adj.P.Val"] < .05), sum(tt$adj.P.Val >= .05) - sum(tt[g, "adj.P.Val"] >= .05)), 2))$p.value,
               n_strict = sum(tt[g, "adj.P.Val"] < .05 & abs(tt[g, "logFC"]) > 1),
               median_abs_logFC = median(abs(tt[g, "logFC"])),
               roast_PropUp = ro[s, "PropUp"], roast_PropDown = ro[s, "PropDown"],
               roast_Direction = ro[s, "Direction"], roast_p_directional = ro[s, "PValue"],
               roast_p_mixed = ro[s, "PValue.Mixed"],
               camera_Direction = ca[s, "Direction"], camera_p_estcorr = ca[s, "PValue"],
               camera_p_default = ca01[s, "PValue"])
  }))
  out
}
gs <- rbind(settests(r1, e1, "GSE23400"), settests(r2, e2, "GSE53625"))
gs$roast_FDR_mixed <- ave(gs$roast_p_mixed, gs$cohort, FUN = function(p) p.adjust(p, "BH"))
gs$camera_FDR <- ave(gs$camera_p_estcorr, gs$cohort, FUN = function(p) p.adjust(p, "BH"))
write.csv(gs, file.path(OUT, "cuproptosis_geneset_tests.csv"), row.names = FALSE)
print(gs[, c("cohort","set","n_genes","prop_FDR05","background_prop_FDR05","fisher_p_vs_background","roast_p_mixed","roast_Direction","roast_p_directional","camera_Direction","camera_p_estcorr")])

## per-gene table, both cohorts, with percentile of |t| among all genes and patient-level concordance
pergene <- function(r, e, m, label) {
  tt <- r$tt; g <- intersect(core21, rownames(e))
  pT <- m$sample %||% m$gsm
  d <- sapply(unique(m$patient), function(p) e[g, m$patient == p & m$group == "Tumor"] - e[g, m$patient == p & m$group == "Normal"])
  data.frame(cohort = label, gene = g, role = ifelse(g %in% pro7, "pro (lipoylation/PDH)", ifelse(g %in% anti3, "anti (resistance)", "regulator/transport")),
             logFC = tt[g, "logFC"], CI.L = tt[g, "CI.L"], CI.R = tt[g, "CI.R"], t = tt[g, "t"],
             FDR = tt[g, "adj.P.Val"], abs_t_percentile = sapply(g, function(x) mean(abs(tt$t) <= abs(tt[x, "t"]))),
             patient_concordance = rowMeans(sign(d) == sign(tt[g, "logFC"])))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
pg <- rbind(pergene(r1, e1, m1, "GSE23400"), pergene(r2, e2, m2, "GSE53625"))
w <- reshape(pg[, c("cohort","gene","logFC","FDR")], idvar = "gene", timevar = "cohort", direction = "wide")
w$replicated <- with(w, sign(logFC.GSE23400) == sign(logFC.GSE53625) & FDR.GSE23400 < .05 & FDR.GSE53625 < .05)
write.csv(pg, file.path(OUT, "cuproptosis_core_pergene.csv"), row.names = FALSE)
write.csv(w, file.path(OUT, "cuproptosis_core_replication.csv"), row.names = FALSE); print(w)

## ---------------------------------------------------------------- scores
zscore_ref <- function(e, genes, normal) { g <- intersect(genes, rownames(e)); z <- (e[g, ] - rowMeans(e[g, normal])) / apply(e[g, normal], 1, sd); colMeans(z) }
zscore_all <- function(e, genes) { g <- intersect(genes, rownames(e)); colMeans(t(scale(t(e[g, ])))) }
scoretab <- function(e, m, label) {
  nrm <- m$group == "Normal"
  S <- data.frame(core21_meanZ_original = zscore_all(e, core21),
                  pro7 = zscore_ref(e, pro7, nrm), anti3 = zscore_ref(e, anti3, nrm),
                  copper_transport4 = zscore_ref(e, cu_transport, nrm))
  S$balance_pro_minus_anti <- S$pro7 - S$anti3
  res <- do.call(rbind, lapply(names(S), function(s) {
    pts <- unique(m$patient)
    d <- sapply(pts, function(p) S[m$patient == p & m$group == "Tumor", s] - S[m$patient == p & m$group == "Normal", s])
    data.frame(cohort = label, score = s, median_paired_diff = median(d), mean_paired_diff = mean(d),
               cohens_dz = mean(d) / sd(d), prop_pairs_tumor_higher = mean(d > 0),
               wilcoxon_p = wilcox.test(d)$p.value, paired_t_p = t.test(d)$p.value)
  }))
  list(res = res, S = cbind(m[, c("patient", "group")], S))
}
sc1 <- scoretab(e1, m1, "GSE23400"); sc2 <- scoretab(e2, m2, "GSE53625")
sres <- rbind(sc1$res, sc2$res); write.csv(sres, file.path(OUT, "cuproptosis_scores_paired.csv"), row.names = FALSE); print(sres)
saveRDS(list(sc1 = sc1$S, sc2 = sc2$S), file.path(OUT, "scores.rds"))

## (co-expression coherence: see 02b_coherence.R)
saveRDS(list(r1tt = r1$tt, r2tt = r2$tt, m1 = m1, m2 = m2), file.path(OUT, "de_objects.rds"))
saveRDS(list(e2 = e2, m2 = m2), file.path(OUT, "GSE53625_symbol_expr.rds"))
