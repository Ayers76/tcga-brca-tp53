source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(dplyr); library(survival)
})

CUTS <- c(5, 3)  # years; 5 is the main analysis, 3 is a sensitivity check

d <- readRDS(file.path(data_dir, paste0("surv_", ENDPOINT, ".rds"))) |>
  filter(!is.na(age), !is.na(stage), !is.na(subtype)) |>
  mutate(mut = as.integer(TP53 == "mut"))

# Split follow-up at `cut` and estimate one TP53 HR per period
fit_split <- function(cut) {
  s <- survSplit(Surv(time, event) ~ ., data = d, cut = cut, episode = "period") |>
    mutate(mut_early = mut * (period == 1), mut_late = mut * (period == 2))

  fit  <- coxph(Surv(tstart, time, event) ~ mut_early + mut_late + age + stage + strata(subtype), data = s)
  null <- coxph(Surv(tstart, time, event) ~ mut + age + stage + strata(subtype), data = s)
  p_diff <- anova(null, fit)[2, "Pr(>|Chi|)"]
  zph <- cox.zph(fit)$table

  terms <- c("mut_early", "mut_late")
  est <- summary(fit)
  data.frame(
    cut_years = cut,
    period    = paste0(c("<=", ">"), cut, "y"),
    n_at_risk = as.integer(table(s$period)),
    events_wt  = sapply(1:2, \(p) sum(s$event[s$period == p & s$mut == 0])),
    events_mut = sapply(1:2, \(p) sum(s$event[s$period == p & s$mut == 1])),
    HR        = est$conf.int[terms, "exp(coef)"],
    conf.low  = est$conf.int[terms, "lower .95"],
    conf.high = est$conf.int[terms, "upper .95"],
    p.value   = est$coefficients[terms, "Pr(>|z|)"],
    p_early_vs_late = p_diff,
    ph_p      = zph[terms, "p"],
    ph_global = zph["GLOBAL", "p"],
    row.names = NULL
  )
}

tab <- bind_rows(lapply(CUTS, fit_split))
write.csv(tab, file.path(res_dir, paste0("cox_timesplit_", ENDPOINT, ".csv")), row.names = FALSE)
cat(ENDPOINT, "| Patients:", nrow(d), "| Events:", sum(d$event), "\n")
print(tab, digits = 3)
