## Co-expression coherence of cuproptosis gene sets vs expression-matched random gene sets
D <- paste0(Sys.getenv("ECC_PROJECT", ".."), "/"); OUT <- "output"; set.seed(12345)
e1 <- as.matrix(read.csv(file.path(D, "data/processed_expr_gene.csv"), row.names = 1, check.names = FALSE))
g1 <- ifelse(grepl("T$", colnames(e1)), "Tumor", "Normal")
L <- readRDS(file.path(OUT, "GSE53625_symbol_expr.rds")); e2 <- L$e2; g2 <- L$m2$group
core21 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","DLST","MTF1","GLS","CDKN2A","SLC31A1","ATP7A","ATP7B","DBT","GCSH","HSPB1","HSPA9","NLRP3","NFE2L2","SLC31A2")
pro7 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB")
coh <- function(e, grp, genes, setname, label, B = 2000) {
  genes <- intersect(genes, rownames(e)); allg <- rownames(e)
  bins <- cut(rank(rowMeans(e)), 20, labels = FALSE); names(bins) <- allg
  res <- NULL
  for (gr in c("Normal", "Tumor")) {
    X <- t(e[, grp == gr]); cat(label, setname, gr, dim(X), "\n")
    mc <- function(gg) { bad <- setdiff(gg, colnames(X)); if (length(bad)) stop("bad: ", paste(head(bad), collapse=","), " | ", label, gr); C <- cor(X[, gg, drop = FALSE]); mean(C[upper.tri(C)]) }
    obs <- mc(genes)
    null <- numeric(B)
    for (b in seq_len(B)) {
      gg <- vapply(bins[genes], function(k) { pool <- allg[bins == k]; pool[sample.int(length(pool), 1)] }, "")
      null[b] <- mc(gg)
    }
    res <- rbind(res, data.frame(cohort = label, set = setname, group = gr, n = length(genes), mean_pairwise_r = obs,
             null_mean = mean(null), null_sd = sd(null), z = (obs - mean(null)) / sd(null), p_upper = (1 + sum(null >= obs)) / (B + 1)))
  }
  res
}
out <- rbind(coh(e1, g1, core21, "core21", "GSE23400"), coh(e1, g1, pro7, "pro7", "GSE23400"),
             coh(e2, g2, core21, "core21", "GSE53625"), coh(e2, g2, pro7, "pro7", "GSE53625"))
print(out); write.csv(out, file.path(OUT, "cuproptosis_coexpression_coherence.csv"), row.names = FALSE)
## pairwise correlation matrices for figure
saveRDS(list(C1T = cor(t(e1[core21, g1 == "Tumor"])), C1N = cor(t(e1[core21, g1 == "Normal"])),
             C2T = cor(t(e2[intersect(core21, rownames(e2)), g2 == "Tumor"])), C2N = cor(t(e2[intersect(core21, rownames(e2)), g2 == "Normal"]))),
        file.path(OUT, "core_cor_mats.rds"))
