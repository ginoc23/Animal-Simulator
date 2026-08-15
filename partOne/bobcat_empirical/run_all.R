args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(prefix, default) {
  hit <- args[startsWith(args, paste0("--", prefix, "="))]
  if (length(hit) == 0L) return(default)
  sub(paste0("^--", prefix, "="), "", hit[[1]])
}

script_arg <- commandArgs(trailingOnly = FALSE)
file_hit <- script_arg[startsWith(script_arg, "--file=")]
project_root <- if (length(file_hit)) dirname(normalizePath(sub("^--file=", "", file_hit[1]), winslash = "/")) else getwd()
setwd(project_root)
options(stringsAsFactors = FALSE, warn = 1)

pipeline_seed <- as.integer(arg_value("seed", "20260814"))
input_root <- arg_value("input-root", file.path(project_root, "data", "raw_snapshot"))

source(file.path("R", "common.R"))
source(file.path("R", "01_import_filter_qc.R"))
source(file.path("R", "02_sampling_and_steps.R"))
source(file.path("R", "03_movement_summaries.R"))
source(file.path("R", "04_provenance.R"))

set.seed(pipeline_seed)
ensure_directories()
config <- load_pipeline_config(project_root)
cat("Bobcat empirical pipeline\nProject:", project_root, "\nInput:",
    normalizePath(input_root, winslash = "/", mustWork = TRUE), "\nSeed:", pipeline_seed, "\n\n")

locations <- import_and_filter_locations(input_root, config)
movement <- characterize_sampling_and_build_steps(locations$accepted, config)
build_movement_summaries(movement$locations, movement$steps, config)
write_provenance(input_root, pipeline_seed, config)
cat("\nPipeline complete. See outputs/provenance/output_provenance.csv\n")

