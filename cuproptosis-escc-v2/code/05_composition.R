## Is the tumour-down shift of the lipoylation/PDH (pro-cuproptosis) axis explained by tissue
## composition (stromal/muscle 'red' module) or proliferation ('turquoise')? Paired-difference regression.
suppressMessages(library(WGCNA)); OUT <- "output"; D <- paste0(Sys.getenv("ECC_PROJECT", ".."), "/")
W <- readRDS(file.path(OUT, "wgcna_objects.rds")); S <- readRDS(file.path(OUT, "scores.rds"))
e1 <- as.matrix(read.csv(file.path(D, "data/processed_expr_gene.csv"), row.names = 1, check.names = FALSE))
L <- readRDS(file.path(OUT, "GSE53625_symbol_expr.rds")); e2 <- L$e2; m2 <- L$m2
mods <- W$mods
me_of <- function(e, mod) { g <- intersect(names(mods)[mods == mod], rownames(e)); moduleEigengenes(t(e[g, ]), rep(mod, length(g)))$eigengenes[[1]] }
pdiff <- function(x, pat, grp) sapply(unique(pat), function(p) x[pat == p & grp == "Tumor"] - x[pat == p & grp == "Normal"])
run <- function(e, pat, grp, sc, label) {
  red <- me_of(e, "red"); tq <- me_of(e, "turquoise"); bl <- me_of(e, "blue")
  dp <- pdiff(sc$pro7, pat, grp); dr <- pdiff(red, pat, grp); dt <- pdiff(tq, pat, grp); db <- pdiff(bl, pat, grp)
  f0 <- lm(dp ~ 1); f1 <- lm(dp ~ dr + dt + db)
  within <- sapply(c("Normal", "Tumor"), function(g) cor(sc$pro7[grp == g], red[grp == g]))
  data.frame(cohort = label, unadjusted_shift = coef(f0)[1], p_unadj = summary(f0)$coefficients[1, 4],
             adjusted_shift = coef(f1)[1], p_adj = summary(f1)$coefficients[1, 4], R2_composition = summary(f1)$r.squared,
             cor_pro7_red_normal = within["Normal"], cor_pro7_red_tumor = within["Tumor"],
             cor_pro7_prolif_tumor = cor(sc$pro7[grp == "Tumor"], tq[grp == "Tumor"]))
}
grp1 <- ifelse(grepl("T$", colnames(e1)), "Tumor", "Normal"); pat1 <- substr(colnames(e1), 1, 4)
r <- rbind(run(e1, pat1, grp1, S$sc1, "GSE23400"), run(e2, m2$patient, m2$group, S$sc2, "GSE53625"))
print(r, digits = 3); write.csv(r, file.path(OUT, "pro7_composition_adjustment.csv"), row.names = FALSE)

## pro7 vs other mitochondrial TCA/OXPHOS genes (is the drop specific?)
expd <- read.csv(file.path(D, "Cuproptosis genes.csv"))[[1]]
pro7 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB")
core21 <- c(pro7,"DLST","MTF1","GLS","CDKN2A","SLC31A1","ATP7A","ATP7B","DBT","GCSH","HSPB1","HSPA9","NLRP3","NFE2L2","SLC31A2")
mito <- setdiff(expd, core21)
for (f in c("DE_GSE23400_paired_limma.csv", "DE_GSE53625_paired_limma.csv")) {
  tt <- read.csv(file.path(OUT, f), row.names = 1)
  a <- tt[intersect(pro7, rownames(tt)), "t"]; b <- tt[intersect(mito, rownames(tt)), "t"]
  cat(f, ": median t pro7 =", round(median(a), 2), "; median t mito-context =", round(median(b), 2),
      "; Wilcoxon p =", signif(wilcox.test(a, b)$p.value, 3), "\n")
}
