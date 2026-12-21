scripts <- c(
  "03_build_dds.r", "04_pca.r", "05_deseq.r", "06_compare.r",
  "07_enrichment.r", "08_survival_data.r", "09_survival.r", "10_gene_survival.r",
  "11_time_split.r", "12_subtype_effects.r", "13_subtype_compare.r",
  "14_metabric_data.r", "15_metabric_validation.r"
)

for (s in scripts) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  status <- system2("Rscript", file.path("scripts", s))
  if (status != 0) stop(s, " failed (exit code ", status, ")")
  message("---- ", s, " done in ", format(round(Sys.time() - t0, 1)))
}
message("\nAll steps finished.")

pkgs <- c("DESeq2", "SummarizedExperiment", "BiocParallel", "TCGAbiolinks",
          "dplyr", "ggplot2", "fgsea", "msigdbr", "clusterProfiler", "org.Hs.eg.db",
          "survival", "survminer", "broom", "readxl")
suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))
message("Package versions saved to results/sessionInfo.txt")
