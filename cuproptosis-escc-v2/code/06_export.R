OUT <- "output"; D <- paste0(Sys.getenv("ECC_PROJECT", ".."), "/")
e1 <- as.matrix(read.csv(file.path(D, "data/processed_expr_gene.csv"), row.names = 1, check.names = FALSE))
L <- readRDS(file.path(OUT, "GSE53625_symbol_expr.rds")); e2 <- L$e2; m2 <- L$m2
pc <- function(e) { v <- apply(e, 1, var); x <- t(e[order(-v)[1:2000], ]); p <- prcomp(x, scale. = TRUE); list(s = p$x[, 1:2], ve = summary(p)$importance[2, 1:2]) }
p1 <- pc(e1); p2 <- pc(e2)
write.csv(rbind(data.frame(cohort = "GSE23400", sample = colnames(e1), group = ifelse(grepl("T$", colnames(e1)), "Tumor", "Normal"), PC1 = p1$s[,1], PC2 = p1$s[,2], ve1 = p1$ve[1], ve2 = p1$ve[2]),
                data.frame(cohort = "GSE53625", sample = colnames(e2), group = m2$group, PC1 = p2$s[,1], PC2 = p2$s[,2], ve1 = p2$ve[1], ve2 = p2$ve[2])), file.path(OUT, "pca_scores.csv"), row.names = FALSE)
S <- readRDS(file.path(OUT, "scores.rds"))
write.csv(rbind(cbind(cohort = "GSE23400", S$sc1), cbind(cohort = "GSE53625", S$sc2)), file.path(OUT, "scores_per_sample.csv"), row.names = FALSE)
cl <- readRDS(file.path(OUT, "survival_clinical.rds")); write.csv(cl[, c("time","event","age","sex","stage","grade","pro7","anti3","balance","pro7_grp")], file.path(OUT, "survival_clinical.csv"), row.names = FALSE)
W <- readRDS(file.path(OUT, "wgcna_objects.rds")); write.csv(data.frame(group = W$grp, patient = W$pat, W$MEs), file.path(OUT, "wgcna_MEs.csv"), row.names = FALSE)
write.csv(data.frame(gene = rownames(e1), SD = apply(e1, 1, sd)), file.path(OUT, "gene_sd_23400.csv"), row.names = FALSE)
M <- readRDS(file.path(OUT, "core_cor_mats.rds")); for (n in names(M)) write.csv(M[[n]], file.path(OUT, paste0("corr_", n, ".csv")))
