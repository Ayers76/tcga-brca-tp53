source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(DESeq2)
  library(BiocParallel)
})

dds <- readRDS(file.path(data_dir, "dds.rds")) |> subsample()
register(SnowParam(N_CORES))

# Same fit as subtype * TP53, but each within-subtype effect is a simple contrast
dds$group <- factor(paste(dds$subtype, dds$TP53, sep = "_"))
design(dds) <- ~ group
dds <- DESeq(dds, parallel = TRUE)

tab <- do.call(rbind, lapply(levels(dds$subtype), function(s) {
  res <- results(dds, contrast = c("group", paste0(s, "_mut"), paste0(s, "_wt")), alpha = 0.05)
  data.frame(subtype = s,
             n_mut = sum(dds$group == paste0(s, "_mut")),
             n_wt  = sum(dds$group == paste0(s, "_wt")),
             id = rownames(res), gene = rowData(dds)$gene_name,
             as.data.frame(res), row.names = NULL)
}))
write.csv(tab, tagged(res_dir, "res_by_subtype", "csv"), row.names = FALSE)
