source("scripts/00_config.r")
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(survival); library(broom)
})

# SD units over all patients, as in 10_gene_survival.r
d <- readRDS(file.path(data_dir, "metabric.rds")) |>
  mutate(z = as.numeric(scale(EDA2R)),
         log_nodes = log1p(nodes))

# Platform check: p53 targets should be lower and MKI67 higher in TP53-mutant tumors
check <- bind_rows(lapply(c("EDA2R", "MDM2", "CDKN1A", "MKI67"), function(g) {
  tidy(lm(as.numeric(scale(d[[g]])) ~ TP53 + subtype, data = d), conf.int = TRUE) |>
    filter(term == "TP53mut") |>
    transmute(gene = g, diff_sd = estimate, conf.low, conf.high, p.value)
}))
write.csv(check, file.path(res_dir, "metabric_tp53_check.csv"), row.names = FALSE)
print(check)

dss <- d |> filter(!is.na(vital)) |> mutate(OS = as.integer(vital == "Died of Disease"))
cut5 <- d |> mutate(OS = ifelse(time > 5, 0L, OS), time = pmin(time, 5))

base  <- Surv(time, OS) ~ z + TP53 + age + stage + strata(subtype)
nodal <- Surv(time, OS) ~ z + TP53 + age + size + log_nodes + strata(subtype)
runs <- list(
  "Primary: same model as TCGA"         = list(base, d),
  "Size + nodes instead of stage"       = list(nodal, d),
  "Size + nodes, stratified by cohort"  = list(update(nodal, . ~ . + strata(cohort)), d),
  "Breast cancer deaths only"           = list(base, dss),
  "Follow-up cut at 5 years"            = list(base, cut5),
  "Without claudin-low"                 = list(base, filter(d, subtype != "claudin-low"))
)
fits <- lapply(runs, function(r) coxph(r[[1]], data = r[[2]]))
print(cox.zph(coxph(base, data = d)))

res <- bind_rows(lapply(names(fits), function(k) {
  tidy(fits[[k]], exponentiate = TRUE, conf.int = TRUE) |>
    filter(term == "z") |>
    transmute(analysis = k, n = fits[[k]]$n, events = fits[[k]]$nevent,
              HR = estimate, conf.low, conf.high, p.value)
}))
write.csv(res, file.path(res_dir, "metabric_eda2r_cox.csv"), row.names = FALSE)
print(res)

primary <- tidy(fits[[1]], exponentiate = TRUE, conf.int = TRUE)
write.csv(primary, file.path(res_dir, "metabric_primary_cox.csv"), row.names = FALSE)
print(primary |> select(term, estimate, conf.low, conf.high, p.value))

tcga <- read.csv(file.path(res_dir, "gene_cox_OS_FULL.csv")) |>
  filter(gene == "EDA2R") |>
  transmute(label = "TCGA (discovery)", set = "TCGA", HR = estimate, conf.low, conf.high)
plot_df <- bind_rows(tcga, res |>
  transmute(label = sprintf("%s\n(%s patients, %s deaths)", analysis,
                            format(n, big.mark = ",", trim = TRUE),
                            format(events, big.mark = ",", trim = TRUE)),
            set = "METABRIC", HR, conf.low, conf.high)) |>
  mutate(label = factor(label, levels = rev(label)))
p <- ggplot(plot_df, aes(HR, label, color = set)) +
  geom_vline(xintercept = 1, color = "grey60") +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0, linewidth = 0.8, orientation = "y") +
  geom_point(size = 3) +
  geom_text(aes(x = 2.3, label = sprintf("%.2f (%.2f–%.2f)", HR, conf.low, conf.high)),
            hjust = 0, size = 3.3, color = "grey20") +
  scale_x_log10(breaks = c(1, 1.25, 1.5, 2), limits = c(0.88, 2.85)) +
  scale_color_manual(values = c(TCGA = "#eb6834", METABRIC = "#2a78d6"), guide = "none") +
  labs(x = "Overall survival HR per SD of EDA2R (95% CI, log scale)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
ggsave(file.path(fig_dir, "metabric_eda2r.png"), p, width = 8, height = 5, dpi = 200, bg = "white")
