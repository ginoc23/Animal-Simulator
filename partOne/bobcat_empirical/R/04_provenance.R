write_provenance <- function(input_root, pipeline_seed, config) {
  raw_files <- list.files(input_root, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  input_norm <- normalizePath(input_root, winslash = "/")
  raw_norm <- normalizePath(raw_files, winslash = "/")
  input_manifest <- data.frame(
    input_path = raw_norm,
    relative_input_path = substring(raw_norm, nchar(input_norm) + 2L),
    bytes = file.info(raw_files)$size,
    sha256 = vapply(raw_files, file_sha256, character(1)),
    source_project = "C:/Users/ginoc/Desktop/Lynx_rufMove",
    copy_policy = "read-only snapshot; source unchanged", stringsAsFactors = FALSE)
  write_csv_output(input_manifest, "outputs/provenance/input_manifest.csv",
    "SHA-256 manifest of raw telemetry and deployment inputs",
    "R/04_provenance.R", classification = "empirical", inputs = "data/raw_snapshot")

  source_scripts <- list.files("R", pattern = "\\.R$", full.names = TRUE)
  source_manifest <- data.frame(file = c("run_all.R", source_scripts,
    "config/studies.csv", "config/qc_parameters.csv"), stringsAsFactors = FALSE)
  source_manifest$sha256 <- vapply(source_manifest$file, file_sha256, character(1))
  source_manifest$role <- c("pipeline runner", rep("analysis source", length(source_scripts)),
                            "study/time-zone configuration", "assumed QC thresholds")
  write_csv_output(source_manifest, "outputs/provenance/pipeline_manifest.csv",
    "Hashes of executable analyses and configuration", "R/04_provenance.R",
    classification = "derived", inputs = "run_all.R; R/*.R; config/*.csv")

  lineage_files <- list.files("provenance/source_analyses", pattern = "\\.R$", full.names = TRUE)
  lineage_manifest <- data.frame(
    copied_analysis = gsub("\\\\", "/", lineage_files),
    original_source_path = paste0("C:/Users/ginoc/Desktop/Lynx_rufMove/", basename(lineage_files)),
    sha256 = vapply(lineage_files, file_sha256, character(1)),
    relationship = "unaltered reference copy; adapted pipeline code is under R/",
    stringsAsFactors = FALSE)
  write_csv_output(lineage_manifest, "outputs/provenance/source_analysis_manifest.csv",
    "Hashes and original paths for copied source analyses", "R/04_provenance.R",
    classification = "derived", inputs = "provenance/source_analyses/*.R")

  session_path <- "outputs/provenance/session_info.txt"
  capture.output(sessionInfo(), file = session_path)
  register_output(session_path, "R version, platform, locale, and loaded packages",
                  "R/04_provenance.R", "derived", "R runtime")

  registry <- do.call(rbind, output_registry)
  registry$generated_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  registry$exists <- file.exists(registry$output_path)
  registry$bytes <- file.info(registry$output_path)$size
  registry$sha256 <- vapply(registry$output_path, function(p)
    if (file.exists(p)) file_sha256(p) else NA_character_, character(1))
  registry$pipeline_seed <- pipeline_seed
  registry$qc_config_sha256 <- file_sha256("config/qc_parameters.csv")
  provenance_path <- "outputs/provenance/output_provenance.csv"
  self_row <- data.frame(output_path = provenance_path,
    description = "Output provenance table (self-record; hash intentionally omitted)",
    source_analysis = "R/04_provenance.R", classification = "derived",
    inputs = "output registry; input_manifest.csv; pipeline_manifest.csv",
    notes = "A file cannot contain its own stable cryptographic hash",
    generated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), exists = TRUE,
    bytes = NA_real_, sha256 = NA_character_, pipeline_seed = pipeline_seed,
    qc_config_sha256 = file_sha256("config/qc_parameters.csv"), stringsAsFactors = FALSE)
  write.csv(rbind(registry, self_row), provenance_path, row.names = FALSE, na = "")
}

