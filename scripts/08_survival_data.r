source("scripts/00_config.r")
suppressPackageStartupMessages({ library(dplyr) })

meta <- readRDS(file.path(data_dir, "meta.rds"))

collapse_stage <- function(s) {
  s <- sub("^Stage ", "", s)
  s <- sub("[ABC]$", "", s)
  ifelse(s %in% c("I", "II", "III", "IV"), s, NA)
}

cdr_file <- file.path(data_dir, "TCGA-CDR-SupplementalTableS1.xlsx")
if (!file.exists(cdr_file)) stop("File not found: ", cdr_file, ". See README for the download link")
cdr <- readxl::read_excel(cdr_file, sheet = "TCGA-CDR", guess_max = 12000) |>
  filter(type == "BRCA") |>
  transmute(patient   = bcr_patient_barcode,
            stage_cdr = collapse_stage(ajcc_pathologic_tumor_stage),
            PFI       = as.integer(PFI),
            PFI.time  = as.numeric(PFI.time))

# Use the GDC stage; fall back to TCGA-CDR when GDC has no usable stage (I-IV)
surv <- meta |>
  mutate(stage_gdc = collapse_stage(ajcc_pathologic_stage)) |>
  left_join(cdr, by = "patient", relationship = "one-to-one") |>
  transmute(patient,
    TP53    = factor(TP53, levels = c("wt", "mut")),
    subtype = relevel(factor(subtype), ref = "LumA"),
    age     = age_at_index,
    stage   = factor(coalesce(stage_gdc, stage_cdr), levels = c("I", "II", "III", "IV")),
    OS      = as.integer(vital_status == "Dead"),
    OS.time = ifelse(OS == 1, days_to_death, days_to_last_follow_up),
    PFI, PFI.time
  )

surv <- surv |>
  mutate(time  = .data[[paste0(ENDPOINT, ".time")]] / 365.25,
         event = .data[[ENDPOINT]]) |>
  filter(!is.na(time), time > 0, !is.na(event))

saveRDS(surv, file.path(data_dir, paste0("surv_", ENDPOINT, ".rds")))

cat(ENDPOINT, "| Patients:", nrow(surv), "| Events:", sum(surv$event), "\n")
print(table(surv$TP53, surv$event, dnn = c("TP53", "event")))
