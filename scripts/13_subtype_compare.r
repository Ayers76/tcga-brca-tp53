source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(fgsea); library(msigdbr)
})

tab <- read.csv(tagged(res_dir, "res_by_subtype", "csv"))

lab <- tab |>
  distinct(subtype, n_mut, n_wt) |>
  arrange(desc(subtype)) |>
  mutate(label = sprintf("%s (%d mut / %d wt)", subtype, n_mut, n_wt))
tab$label <- factor(lab$label[match(tab$subtype, lab$subtype)], levels = lab$label)

cat("Mode:", mode_tag, "\n")
tab |>
  group_by(subtype, n_mut, n_wt) |>
  summarise(median_SE = median(lfcSE, na.rm = TRUE),
            up   = sum(padj < 0.05 & log2FoldChange >  1, na.rm = TRUE),
            down = sum(padj < 0.05 & log2FoldChange < -1, na.rm = TRUE), .groups = "drop") |>
  print()

genes <- c("MDM2", "CDKN1A", "EDA2R", "DDB2", "MKI67", "ESR1")
p_genes <- tab |>
  filter(gene %in% genes) |>
  mutate(gene = factor(gene, levels = genes)) |>
  ggplot(aes(log2FoldChange, label)) +
  geom_vline(xintercept = 0, color = "#898781", linewidth = 0.4) +
  geom_linerange(aes(xmin = log2FoldChange - 1.96 * lfcSE, xmax = log2FoldChange + 1.96 * lfcSE),
                 color = "#2a78d6", linewidth = 0.7) +
  geom_point(color = "#2a78d6", size = 2.4) +
  facet_wrap(~gene, ncol = 3) +
  labs(title = "TP53 effect within each subtype",
       x = "log2 fold change, mut vs wt (95% CI)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.spacing.x = unit(1.2, "lines"), plot.title.position = "plot",
        strip.text = element_text(face = "bold"), plot.background = element_rect(fill = "white", color = NA))
ggsave(tagged(fig_dir, "subtype_genes", "png"), p_genes, width = 9, height = 5, dpi = 200)

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathways <- split(hallmark$gene_symbol, hallmark$gs_name)

gsea <- bind_rows(lapply(unique(tab$subtype), function(s) {
  r <- tab |>
    filter(subtype == s, !is.na(stat), !is.na(gene), gene != "") |>
    group_by(gene) |>
    slice_max(abs(stat), n = 1, with_ties = FALSE) |>
    ungroup()
  set.seed(SEED)
  fgsea(pathways, setNames(r$stat, r$gene), minSize = 15, maxSize = 500) |>
    as.data.frame() |>
    transmute(subtype = s, pathway, NES, pval, padj, size)
}))
write.csv(gsea, tagged(res_dir, "gsea_by_subtype", "csv"), row.names = FALSE)

# Sets significant in at least 3 of the 5 subtypes, plus the p53 pathway
keep <- gsea |> group_by(pathway) |> summarise(k = sum(padj < 0.05, na.rm = TRUE)) |>
  filter(k >= 3 | pathway == "HALLMARK_P53_PATHWAY") |> pull(pathway)
p_gsea <- gsea |>
  filter(pathway %in% keep) |>
  mutate(pathway = gsub("_", " ", sub("HALLMARK_", "", pathway)),
         text = sprintf("%.1f%s", NES, ifelse(padj < 0.05, "*", ""))) |>
  ggplot(aes(subtype, reorder(pathway, NES), fill = NES)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = text), size = 3.2, color = "#0b0b0b") +
  scale_fill_gradient2(low = "#2a78d6", mid = "#efefef", high = "#e34948", midpoint = 0) +
  labs(title = "Hallmark pathways within each subtype",
       subtitle = "Positive = higher in TP53-mutant tumors; * FDR < 0.05", x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), plot.title.position = "plot",
        plot.background = element_rect(fill = "white", color = NA))
ggsave(tagged(fig_dir, "subtype_gsea", "png"), p_gsea,
       width = 8, height = 1.6 + 0.32 * length(keep), dpi = 200)
