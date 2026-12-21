source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)
})

q_maf <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  access = "open"
)

maf_dir <- file.path(data_dir, "TCGA-BRCA", "Simple_Nucleotide_Variation")
if (!dir.exists(maf_dir)) {
  GDCdownload(q_maf, method = "api", directory = data_dir, files.per.chunk = 10)
} else {
  message("Mutation data already exists. Skipping download.")
}

maf <- GDCprepare(q_maf, directory = data_dir)

maf <- maf |> mutate(patient = substr(Tumor_Sample_Barcode, 1, 12))

silent <- c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA")

tp53_mut <- maf |>
  filter(Hugo_Symbol == "TP53", !Variant_Classification %in% silent) |>
  distinct(patient) |>
  pull(patient)

sequenced <- unique(maf$patient)

se <- readRDS(file.path(data_dir, "brca_se.rds"))

# Patients absent from the MAF are excluded, not treated as wild-type
meta <- as.data.frame(colData(se)) |>
  mutate(patient = substr(barcode, 1, 12)) |>
  filter(patient %in% sequenced) |>
  distinct(patient, .keep_all = TRUE) |>
  mutate(TP53 = ifelse(patient %in% tp53_mut, "mut", "wt"),
         subtype = paper_BRCA_Subtype_PAM50)

print(table(meta$TP53, meta$subtype, useNA = "ifany"))

saveRDS(meta, file.path(data_dir, "meta.rds"))
