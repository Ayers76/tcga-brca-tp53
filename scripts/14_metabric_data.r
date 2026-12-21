source("scripts/00_config.r")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

api <- "https://www.cbioportal.org/api"
raw_dir <- file.path(data_dir, "metabric")
dir.create(raw_dir, showWarnings = FALSE)
options(timeout = max(600, getOption("timeout")))

# Download once; later runs use the cached file
get_json <- function(name, path) {
  f <- file.path(raw_dir, paste0(name, ".json"))
  if (!file.exists(f)) {
    tmp <- paste0(f, ".part")
    if (download.file(paste0(api, path), tmp, mode = "wb", quiet = TRUE) != 0) stop("Download failed: ", name)
    file.rename(tmp, f)
  }
  jsonlite::fromJSON(f, flatten = TRUE)
}

genes <- c(EDA2R = 60401, MDM2 = 4193, CDKN1A = 1026, MKI67 = 4288)
expr <- bind_rows(lapply(names(genes), function(g) {
  get_json(paste0("mrna_", g),
           paste0("/molecular-profiles/brca_metabric_mrna/molecular-data",
                  "?sampleListId=brca_metabric_mrna&entrezGeneId=", genes[[g]])) |>
    transmute(patient = patientId, gene = g, value = as.numeric(value))
})) |>
  pivot_wider(names_from = gene, values_from = value)

clinical <- function(type) {
  get_json(paste0("clinical_", tolower(type)),
           paste0("/studies/brca_metabric/clinical-data?clinicalDataType=", type, "&pageSize=1000000")) |>
    select(patient = patientId, attr = clinicalAttributeId, value) |>
    pivot_wider(names_from = attr, values_from = value)
}
clin <- inner_join(clinical("PATIENT"), clinical("SAMPLE"), by = "patient",
                   relationship = "one-to-one")

sequenced <- get_json("sequenced", "/sample-lists/brca_metabric_sequenced")$sampleIds
tp53_mut <- get_json("mut_TP53", paste0("/molecular-profiles/brca_metabric_mutations/mutations",
                                        "?sampleListId=brca_metabric_sequenced&entrezGeneId=7157")) |>
  filter(mutationType != "Silent") |>
  pull(patientId) |> unique()

metabric <- expr |>
  inner_join(clin, by = "patient", relationship = "one-to-one") |>
  transmute(patient, EDA2R, MDM2, CDKN1A, MKI67,
    TP53    = factor(case_when(patient %in% tp53_mut ~ "mut", patient %in% sequenced ~ "wt"),
                     levels = c("wt", "mut")),
    subtype = factor(na_if(CLAUDIN_SUBTYPE, "NC")),
    age     = as.numeric(AGE_AT_DIAGNOSIS),
    stage   = factor(recode(TUMOR_STAGE, `1` = "I", `2` = "II", `3` = "III", `4` = "IV"),
                     levels = c("I", "II", "III", "IV")),
    size    = as.numeric(TUMOR_SIZE),
    nodes   = as.numeric(LYMPH_NODES_EXAMINED_POSITIVE),
    cohort  = factor(COHORT),
    time    = as.numeric(OS_MONTHS) / 12,
    OS      = as.integer(substr(OS_STATUS, 1, 1)),
    vital   = VITAL_STATUS
  ) |>
  filter(!is.na(time), time > 0, !is.na(OS))

saveRDS(metabric, file.path(data_dir, "metabric.rds"))
cat("METABRIC | Patients:", nrow(metabric), "| Deaths:", sum(metabric$OS), "\n")
