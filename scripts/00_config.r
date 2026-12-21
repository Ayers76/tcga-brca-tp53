DEBUG <- FALSE  # TRUE: random subset of N_DEBUG samples
N_DEBUG <- 200
SEED <- 76
mode_tag <- if (DEBUG) "DEBUG" else "FULL"

N_CORES <- 8

ENDPOINT <- "OS"  # "OS" or "PFI"

data_dir <- "data"
res_dir <- file.path("results", "summaries")
fig_dir <- file.path("results", "figures")
for (d in c(data_dir, res_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

tagged <- function(dir, name, ext) file.path(dir, paste0(name, "_", mode_tag, ".", ext))

subsample <- function(dds) {
  if (!DEBUG) return(dds)
  set.seed(SEED)
  dds[, sample(ncol(dds), N_DEBUG)]
}
