source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(SummarizedExperiment)
})

se <- readRDS(file.path(data_dir, "brca_se.rds"))
meta <- readRDS(file.path(data_dir, "meta.rds")) |> filter(!is.na(subtype))

meta$TP53 <- factor(meta$TP53, levels = c("wt", "mut"))
meta$subtype <- factor(meta$subtype)

se2 <- se[rowData(se)$gene_type == "protein_coding", meta$barcode]
counts <- assay(se2, "unstranded")

dds <- DESeqDataSetFromMatrix(counts, colData = meta,
  design = ~ subtype + TP53)
rowData(dds) <- rowData(se2)
dds <- dds[rowSums(counts(dds) >= 10) >= 50, ]

# Always the full dataset; later scripts subsample in DEBUG mode
saveRDS(dds, file.path(data_dir, "dds.rds"))
