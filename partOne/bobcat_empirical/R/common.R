suppressPackageStartupMessages({
  if (!requireNamespace("sf", quietly = TRUE)) stop("Required package 'sf' is not installed.")
  if (!requireNamespace("bit64", quietly = TRUE)) stop("Required package 'bit64' is not installed.")
  if (!requireNamespace("digest", quietly = TRUE)) stop("Required package 'digest' is not installed.")
  library(bit64)
})

output_registry <- list()

ensure_directories <- function() {
  dirs <- c("data/processed", "outputs/tables", "outputs/qc", "outputs/provenance")
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
}

load_pipeline_config <- function(root) {
  studies <- read.csv(file.path(root, "config", "studies.csv"), check.names = FALSE)
  studies$study_id <- as.character(studies$study_id)
  qc_table <- read.csv(file.path(root, "config", "qc_parameters.csv"), check.names = FALSE)
  qc <- setNames(as.numeric(qc_table$value), qc_table$parameter)
  list(studies = studies, qc_table = qc_table, qc = qc)
}

register_output <- function(path, description, source_analysis, classification,
                            inputs, notes = "") {
  output_registry[[length(output_registry) + 1L]] <<- data.frame(
    output_path = gsub("\\\\", "/", path), description = description,
    source_analysis = source_analysis, classification = classification,
    inputs = inputs, notes = notes, stringsAsFactors = FALSE)
}

write_csv_output <- function(x, path, description, source_analysis,
                             classification = "empirical", inputs = "", notes = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, na = "")
  register_output(path, description, source_analysis, classification, inputs, notes)
  invisible(x)
}

write_rds_output <- function(x, path, description, source_analysis,
                             classification = "empirical", inputs = "", notes = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, path, compress = "xz")
  register_output(path, description, source_analysis, classification, inputs, notes)
  invisible(x)
}

col_or <- function(x, name, default = NA) {
  if (name %in% names(x)) x[[name]] else rep(default, nrow(x))
}

logical_or_false <- function(x) {
  y <- suppressWarnings(as.logical(x))
  !is.na(y) & y
}

append_reason <- function(reason, condition, label) {
  condition[is.na(condition)] <- FALSE
  reason[condition] <- ifelse(reason[condition] == "", label,
                              paste(reason[condition], label, sep = ";"))
  reason
}

haversine_m <- function(lon1, lat1, lon2, lat2) {
  radius <- 6371008.8
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  dp <- (lat2 - lat1) * pi / 180; dl <- (lon2 - lon1) * pi / 180
  a <- sin(dp / 2)^2 + cos(p1) * cos(p2) * sin(dl / 2)^2
  2 * radius * atan2(sqrt(a), sqrt(pmax(0, 1 - a)))
}

bearing_deg <- function(lon1, lat1, lon2, lat2) {
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180; dl <- (lon2 - lon1) * pi / 180
  y <- sin(dl) * cos(p2)
  x <- cos(p1) * sin(p2) - sin(p1) * cos(p2) * cos(dl)
  (atan2(y, x) * 180 / pi + 360) %% 360
}

wrap_turn_deg <- function(x) ((x + 180) %% 360) - 180

rounded_interval <- function(seconds) {
  ifelse(seconds <= 600, round(seconds),
         ifelse(seconds <= 21600, round(seconds / 60) * 60,
                round(seconds / 600) * 600))
}

dominant_interval <- function(seconds) {
  x <- rounded_interval(seconds[is.finite(seconds) & seconds > 0])
  if (length(x) == 0L) return(NA_real_)
  tab <- table(x)
  as.numeric(names(tab)[which.max(tab)])
}

qvalue <- function(x, probability) {
  if (!any(is.finite(x))) return(NA_real_)
  as.numeric(quantile(x[is.finite(x)], probability, na.rm = TRUE,
                      names = FALSE, type = 8))
}

summarize_numeric <- function(x, prefix) {
  out <- c(n = sum(is.finite(x)), mean = mean(x, na.rm = TRUE),
           sd = sd(x, na.rm = TRUE), p05 = qvalue(x, .05),
           p25 = qvalue(x, .25), median = qvalue(x, .5),
           p75 = qvalue(x, .75), p95 = qvalue(x, .95),
           p99 = qvalue(x, .99),
           max = if (any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_)
  names(out) <- paste0(prefix, "_", names(out)); out
}

split_apply <- function(data, keys, fun) {
  if (nrow(data) == 0L) return(data.frame())
  groups <- interaction(data[keys], drop = TRUE, lex.order = TRUE)
  rows <- lapply(split(data, groups, drop = TRUE), fun)
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

file_sha256 <- function(path) digest::digest(file = path, algo = "sha256")

