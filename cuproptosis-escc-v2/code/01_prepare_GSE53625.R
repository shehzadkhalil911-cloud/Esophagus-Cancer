## Parse GSE53625 (GPL18109), annotate probes by exact 60-mer matching (anno/), collapse to genes
suppressMessages(library(data.table))
f <- file.path(Sys.getenv("ECC_PROJECT", ".."), "data/GEO_cache/GSE53625_series_matrix.txt.gz")
hdr <- readLines(gzcon(file(f, "rb")), n = 120)
get <- function(key) { l <- hdr[startsWith(hdr, key)]; lapply(l, function(x) gsub('"', "", strsplit(x, "\t")[[1]][-1])) }
gsm  <- get("!Sample_geo_accession")[[1]]
title<- get("!Sample_title")[[1]]
ch   <- get("!Sample_characteristics_ch1")
ch   <- do.call(cbind, lapply(ch, function(v) v))
keys <- apply(ch, 2, function(v) sub(":.*", "", v[1]))
vals <- apply(ch, 2, function(v) trimws(sub("^[^:]*:", "", v)))
meta <- data.frame(gsm = gsm, title = title, vals, stringsAsFactors = FALSE); names(meta)[-(1:2)] <- make.names(keys)
meta$tissue_type <- ifelse(grepl("^cancer", meta$title), "Tumor", "Normal")
meta$patient <- meta$patient.id
x <- fread(cmd = paste("zcat", shQuote(f), "| grep -v '^!'"), header = TRUE)
ids <- x[[1]]; m <- as.matrix(x[, -1]); rownames(m) <- ids
cat("matrix", dim(m), " range", round(range(m, na.rm = TRUE), 2), " median", round(median(m, na.rm=TRUE), 2), "\n")
ann <- fread("annotation/GPL18109_probe2gene_hg19knownGene.csv")
ann <- ann[as.character(probe) %in% rownames(m)]
mm <- m[as.character(ann$probe), ]
# collapse: mean of uniquely-mapping probes per Entrez gene
g <- rowsum(mm, ann$entrez) / as.vector(table(ann$entrez)[as.character(sort(unique(ann$entrez)))])
cat("genes", nrow(g), "\n")
sym <- unique(ann[, .(entrez, symbol)])
saveRDS(list(expr = g, meta = meta, sym = sym), "output/GSE53625_gene.rds")
print(table(meta$tissue_type)); print(length(unique(meta$patient)))
print(head(meta[, c("gsm","title","patient","tissue_type","age","Sex","tnm.stage","death.at.fu","survival.time.months.")], 3))
