args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(prefix, default) {
  hit <- args[startsWith(args, paste0("--", prefix, "="))]
  if (!length(hit)) return(default)
  sub(paste0("^--", prefix, "="), "", hit[1])
}
script_arg <- commandArgs(trailingOnly = FALSE)
file_hit <- script_arg[startsWith(script_arg, "--file=")]
project_root <- if (length(file_hit)) dirname(normalizePath(sub("^--file=", "", file_hit[1]), winslash = "/")) else getwd()
setwd(project_root)
options(stringsAsFactors = FALSE, warn = 1)

source(file.path("R", "common.R"))
source(file.path("R", "05_parameter_estimation.R"))
source(file.path("R", "06_coarse_states.R"))
source(file.path("R", "07_clean_issa.R"))
source(file.path("R", "08_estimation_provenance.R"))

output_registry <- list()
estimation_seed <- as.integer(arg_value("seed", "20260815"))
set.seed(estimation_seed)
dir.create("outputs/estimation", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/models", recursive = TRUE, showWarnings = FALSE)

estimation_table <- read.csv("config/estimation_parameters.csv", check.names = FALSE)
estimation_config <- setNames(as.numeric(estimation_table$value), estimation_table$parameter)
steps <- readRDS("data/processed/bobcat_steps.rds")
daily <- read.csv("outputs/tables/daily_movement_observed.csv")

cat("Cadence-specific parameter estimation\n")
movement <- estimate_movement_parameters(steps, daily, estimation_config, estimation_seed)
states <- estimate_coarse_states(steps, estimation_config, estimation_seed + 1L)
issa <- fit_clean_bobcat_issa(steps, estimation_config, estimation_seed + 2L)
write_parameter_evidence_catalog(movement, states, issa)
write_estimation_provenance(estimation_seed)
cat("Estimation complete. See outputs/estimation and outputs/provenance.\n")

