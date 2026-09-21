# 01_assemble.R -- assemble tumor-only cohort, batch-correct across datasets
source("F:/independent projects/cancer/esophagul cancer/study_3_EC/scripts/utils.R")
base <- "F:/independent projects/cancer/esophagul cancer"
outdir <- file.path(base, "study_3_EC/outputs")
rdata <- file.path(outdir, "rdata")
figdir <- file.path(outdir, "figures")
tbl <- file.path(outdir, "tables")
dir.create(rdata, showWarnings = FALSE, recursive = TRUE)

# ---- 0. load per-dataset processed objects ----
load_ds <- function(g) {
  f <- file.path(base, "datasets/02_preprocessing", paste0(g, "_processed.rds"))
  o <- readRDS(f)
  list(expr = o$expr, symbol = o$symbol, group = o$group, samples = gsub('"', "", o$samples))
}
G <- list(GSE23400 = load_ds("GSE23400"),
          GSE77861 = load_ds("GSE77861"),
          GSE20347 = load_ds("GSE20347"))

# common gene universe (verified = 13039 in Step 0)
genes <- readRDS(file.path(base, "Study_2_Esophageal_Cancer/01_dataset_inspection/prepared_data.rds"))$genes
stopifnot(length(genes) == 13039)

# build combined matrix aligned to `genes`
expr_list <- list(); meta_list <- list()
for (g in names(G)) {
  sym <- G[[g]]$symbol
  idx <- match(genes, sym)               # all should be present
  stopifnot(all(!is.na(idx)))
  m <- G[[g]]$expr[idx, , drop = FALSE]
  rownames(m) <- genes
  colnames(m) <- gsub('"', "", colnames(m))
  expr_list[[g]] <- m
  meta_list[[g]] <- data.frame(
    sample = G[[g]]$samples,
    dataset = g,
    group = G[[g]]$group,
    stringsAsFactors = FALSE
  )
}
mat_raw <- do.call(cbind, expr_list)     # 13039 x 154
meta <- do.call(rbind, meta_list)
meta <- meta[match(colnames(mat_raw), meta$sample), ]
stopifnot(all(colnames(mat_raw) == meta$sample))
rownames(mat_raw) <- genes
cat("Combined matrix:", nrow(mat_raw), "genes x", ncol(mat_raw), "samples\n")
cat("Group counts:\n"); print(table(meta$group, meta$dataset))

# ---- 1. batch check BEFORE correction ----
batch <- meta$dataset
bc_before <- batch_pca_r2(mat_raw, batch)
cat(sprintf("BEFORE ComBat: PC1 R^2(batch)=%.3f, PC2 R^2=%.3f, PC1 var=%.3f\n",
            bc_before$r2_pc1, bc_before$r2_pc2, bc_before$ev[1]))

# ---- 2. ComBat batch correction (batch = dataset/platform) ----
mat_bc <- sva::ComBat(dat = mat_raw, batch = as.factor(meta$dataset), mod = NULL,
                      prior.plots = FALSE)
cat("ComBat done. range:", round(range(mat_bc), 2), "\n")

# ---- 3. batch check AFTER correction ----
bc_after <- batch_pca_r2(mat_bc, batch)
cat(sprintf("AFTER ComBat:  PC1 R^2(batch)=%.3f, PC2 R^2=%.3f, PC1 var=%.3f\n",
            bc_after$r2_pc1, bc_after$r2_pc2, bc_after$ev[1]))

# ---- PCA figures before/after ----
pca_raw <- prcomp(t(mat_raw[order(apply(mat_raw,1,mad),decreasing=TRUE)[1:500],]), scale.=TRUE)
pca_bc  <- prcomp(t(mat_bc[order(apply(mat_bc,1,mad),decreasing=TRUE)[1:500],]), scale.=TRUE)
pca_df <- data.frame(
  PC1 = c(pca_raw$x[,1], pca_bc$x[,1]),
  PC2 = c(pca_raw$x[,2], pca_bc$x[,2]),
  dataset = rep(meta$dataset, 2),
  group = rep(meta$group, 2),
  stage = rep(c("Before","After"), each = ncol(mat_raw))
)
p <- ggplot(pca_df, aes(PC1, PC2, color = dataset, shape = group)) +
  geom_point(size = 2.5, alpha = 0.8) + facet_wrap(~stage) +
  theme_bw() + labs(title = "PCA: batch correction (ComBat, batch=dataset)")
save_png(file.path(figdir, "S1_PCA_batch_check.png"), 9, 5); print(p); close_fig()

# batch R2 table
batch_tab <- data.frame(
  metric = c("PC1_R2_batch","PC2_R2_batch","PC1_var_explained"),
  before = c(bc_before$r2_pc1, bc_before$r2_pc2, bc_before$ev[1]),
  after  = c(bc_after$r2_pc1,  bc_after$r2_pc2,  bc_after$ev[1])
)
write.csv(batch_tab, file.path(tbl, "S1_batch_check.csv"), row.names = FALSE)

# ---- assemble tumor-only cohort + normal reference ----
tum_mask <- meta$group == "Tumor"
mat_tumor <- mat_bc[, tum_mask, drop = FALSE]
meta_tumor <- meta[tum_mask, , drop = FALSE]
mat_normal <- mat_bc[, !tum_mask, drop = FALSE]
meta_normal <- meta[!tum_mask, , drop = FALSE]
cat(sprintf("Tumor cohort: %d tumors; Normal reference: %d\n",
            ncol(mat_tumor), ncol(mat_normal)))

# save intermediates
saveRDS(list(mat_raw = mat_raw, mat_bc = mat_bc, meta = meta,
             mat_tumor = mat_tumor, meta_tumor = meta_tumor,
             mat_normal = mat_normal, meta_normal = meta_normal,
             genes = genes, batch_tab = batch_tab),
       file.path(rdata, "S1_assembled.rds"))
cat("Saved S1_assembled.rds\n")
