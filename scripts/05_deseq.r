source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(DESeq2)
  library(BiocParallel)
})

dds <- readRDS(file.path(data_dir, "dds.rds")) |> subsample()
register(SnowParam(N_CORES))

# Model 1: unadjusted
dds1 <- dds; design(dds1) <- ~ TP53
dds1 <- DESeq(dds1, parallel = TRUE)
res1 <- results(dds1, contrast = c("TP53", "mut", "wt"), alpha = 0.05)

# Model 2: adjusted for subtype
dds2 <- dds; design(dds2) <- ~ subtype + TP53
dds2 <- DESeq(dds2, parallel = TRUE)
res2 <- results(dds2, contrast = c("TP53", "mut", "wt"), alpha = 0.05)

# LRT: does the TP53 effect differ between subtypes?
dds_int <- dds; design(dds_int) <- ~ subtype + TP53 + subtype:TP53
dds_int <- DESeq(dds_int, test = "LRT", reduced = ~ subtype + TP53, parallel = TRUE)
res_int <- results(dds_int, alpha = 0.05)

to_df <- function(res, dds) {
  df <- as.data.frame(res)
  df$id <- rownames(df)
  df$gene <- rowData(dds)[df$id, "gene_name"]
  df[, c("id", "gene", setdiff(names(df), c("id", "gene")))]
}

write.csv(to_df(res1, dds1), tagged(res_dir, "res1", "csv"), row.names = FALSE)
saveRDS(dds1, tagged(data_dir, "dds1", "rds"))

write.csv(to_df(res2, dds2), tagged(res_dir, "res2", "csv"), row.names = FALSE)
saveRDS(dds2, tagged(data_dir, "dds2", "rds"))

int_df <- to_df(res_int, dds_int)[, c("id", "gene", "baseMean", "stat", "pvalue", "padj")]
write.csv(int_df, tagged(res_dir, "res_interaction", "csv"), row.names = FALSE)
