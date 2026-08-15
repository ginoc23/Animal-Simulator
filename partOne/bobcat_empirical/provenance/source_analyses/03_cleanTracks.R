###############################################################
#
# Script: 03_cleanTracks.R
#
# Purpose:
#   Clean and standardize raw Movebank telemetry data across all
#   downloaded bobcat studies.
#
# Outputs:
#   data/processed/bobcat_tracks_clean.rds
#   data/processed/bobcat_tracks_clean.csv
#   outputs/qc/cleaning_summary.csv
#
###############################################################

rm(list = ls())
cat("\014")

options(stringsAsFactors = FALSE)
options(scipen = 999)

start_time <- Sys.time()

###############################################################
# Packages
###############################################################

required_packages <- c(
  "dplyr",
  "purrr",
  "readr",
  "tibble",
  "stringr",
  "janitor",
  "lubridate",
  "sf"
)

invisible(lapply(required_packages, library, character.only = TRUE))

###############################################################
# INPUT: RAW DATA DIRECTORY
###############################################################

raw_dir <- "data/raw"

if (!dir.exists(raw_dir)) {
  stop("Raw data directory not found. Run Script 02 first.", call. = FALSE)
}

study_dirs <- list.dirs(raw_dir, full.names = TRUE, recursive = FALSE)

if (length(study_dirs) == 0) {
  stop("No raw studies found. Run Script 02 first.", call. = FALSE)
}

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/qc", showWarnings = FALSE, recursive = TRUE)

###############################################################
# Helpers
###############################################################

first_existing <- function(df, candidates) {
  found <- candidates[candidates %in% names(df)]
  if (length(found) == 0) {
    return(rep(NA_character_, nrow(df)))
  }

  as.character(df[[found[1]]])
}

parse_timestamp <- function(x) {
  if (inherits(x, "POSIXct")) {
    return(x)
  }

  lubridate::parse_date_time(
    x,
    orders = c(
      "ymd HMS z",
      "ymd HMS",
      "ymd HM z",
      "ymd HM",
      "ymd",
      "mdy HMS z",
      "mdy HMS",
      "mdy HM",
      "mdy"
    ),
    tz = "UTC",
    quiet = TRUE
  )
}

extract_geometry_coords <- function(df) {
  if (!"geometry" %in% names(df)) {
    return(NULL)
  }

  geom <- df$geometry

  if (inherits(geom, "sfc")) {
    coords <- sf::st_coordinates(geom)
    return(tibble(location_long = coords[, 1], location_lat = coords[, 2]))
  }

  geom_text <- as.character(geom)
  geom_text <- stringr::str_replace_all(geom_text, "^c\\(|\\)$", "")
  geom_text <- stringr::str_replace_all(geom_text, "[()]", "")
  pieces <- stringr::str_split_fixed(geom_text, ",\\s*", 2)

  suppressWarnings(
    tibble(
      location_long = as.numeric(pieces[, 1]),
      location_lat = as.numeric(pieces[, 2])
    )
  )
}

add_coordinates <- function(df) {
  if (all(c("location_long", "location_lat") %in% names(df))) {
    return(
      df |>
        mutate(
          location_long = as.numeric(location_long),
          location_lat = as.numeric(location_lat)
        )
    )
  }

  coords <- extract_geometry_coords(df)

  if (is.null(coords)) {
    return(df)
  }

  df |>
    mutate(
      location_long = coords$location_long,
      location_lat = coords$location_lat
    )
}

deployment_lookup <- function(study_path) {
  deployment_file <- file.path(study_path, "deployment.rds")

  if (!file.exists(deployment_file)) {
    return(tibble())
  }

  deployment <- readRDS(deployment_file) |>
    as.data.frame() |>
    janitor::clean_names()

  if (!"deployment_id" %in% names(deployment)) {
    return(tibble())
  }

  deployment |>
    transmute(
      deployment_id = as.character(deployment_id),
      deployment_local_identifier = first_existing(
        deployment,
        c("deployment_local_identifier")
      ),
      individual_id_deployment = first_existing(
        deployment,
        c("individual_local_identifier", "individual_id", "nick_name")
      ),
      sex = first_existing(deployment, c("sex")),
      taxon_canonical_name = first_existing(deployment, c("taxon_canonical_name"))
    ) |>
    distinct(deployment_id, .keep_all = TRUE)
}

###############################################################
# FUNCTION: STANDARDIZE ONE STUDY
###############################################################

clean_one_study <- function(study_path) {
  study_id <- stringr::str_remove(basename(study_path), "^study_")
  events_file <- file.path(study_path, "gps_events.rds")

  if (!file.exists(events_file)) {
    return(
      list(
        data = NULL,
        qc = tibble(
          study_id = study_id,
          status = "skipped",
          raw_records = 0,
          clean_records = 0,
          individuals = 0,
          message = "gps_events.rds not found"
        )
      )
    )
  }

  raw_df <- readRDS(events_file)
  raw_records <- nrow(raw_df)

  df <- raw_df |>
    as.data.frame() |>
    janitor::clean_names() |>
    add_coordinates()

  required_cols <- c("timestamp", "location_long", "location_lat")
  missing_cols <- setdiff(required_cols, names(df))

  if (length(missing_cols) > 0) {
    return(
      list(
        data = NULL,
        qc = tibble(
          study_id = study_id,
          status = "skipped",
          raw_records = raw_records,
          clean_records = 0,
          individuals = 0,
          message = paste("Missing columns:", paste(missing_cols, collapse = ", "))
        )
      )
    )
  }

  if ("deployment_id" %in% names(df)) {
    df <- df |>
      mutate(deployment_id = as.character(deployment_id)) |>
      left_join(deployment_lookup(study_path), by = "deployment_id")
  }

  df <- df |>
    mutate(
      study_id = study_id,
      timestamp = parse_timestamp(timestamp),
      individual_id_event = first_existing(
        df,
        c("individual_local_identifier", "individual_id", "tag_local_identifier")
      ),
      individual_id = dplyr::coalesce(
        individual_id_event,
        if ("individual_id_deployment" %in% names(df)) individual_id_deployment else NA_character_,
        if ("deployment_id" %in% names(df)) paste0("deployment_", deployment_id) else NA_character_,
        "unknown"
      ),
      location_long = as.numeric(location_long),
      location_lat = as.numeric(location_lat),
      visible = if ("visible" %in% names(df)) as.logical(visible) else TRUE,
      manually_marked_outlier = if ("manually_marked_outlier" %in% names(df)) {
        as.logical(manually_marked_outlier)
      } else {
        FALSE
      }
    ) |>
    filter(
      !is.na(timestamp),
      !is.na(location_long),
      !is.na(location_lat),
      location_lat >= -90,
      location_lat <= 90,
      location_long >= -180,
      location_long <= 180,
      is.na(visible) | visible,
      is.na(manually_marked_outlier) | !manually_marked_outlier
    ) |>
    distinct(study_id, individual_id, timestamp, location_lat, location_long, .keep_all = TRUE) |>
    arrange(study_id, individual_id, timestamp)

  clean_records <- nrow(df)
  individuals <- dplyr::n_distinct(df$individual_id)

  if (clean_records == 0) {
    return(
      list(
        data = NULL,
        qc = tibble(
          study_id = study_id,
          status = "empty_after_cleaning",
          raw_records = raw_records,
          clean_records = 0,
          individuals = 0,
          message = "All records removed by cleaning filters"
        )
      )
    )
  }

  keep_cols <- c(
    "study_id",
    "individual_id",
    "timestamp",
    "location_long",
    "location_lat",
    "deployment_id",
    "deployment_local_identifier",
    "sex",
    "taxon_canonical_name",
    "event_id",
    "sensor_type_id",
    "gps_dop",
    "ground_speed",
    "heading",
    "visible",
    "manually_marked_outlier"
  )

  df <- df |>
    select(any_of(keep_cols), everything()) |>
    sf::st_as_sf(
      coords = c("location_long", "location_lat"),
      crs = 4326,
      remove = FALSE
    )

  list(
    data = df,
    qc = tibble(
      study_id = study_id,
      status = "success",
      raw_records = raw_records,
      clean_records = clean_records,
      individuals = individuals,
      message = ""
    )
  )
}

###############################################################
# APPLY CLEANING ACROSS STUDIES
###############################################################

results <- purrr::map(study_dirs, clean_one_study)
cleaned_list <- purrr::compact(purrr::map(results, "data"))
qc_table <- purrr::map_dfr(results, "qc")

write_csv(qc_table, "outputs/qc/cleaning_summary.csv")

if (length(cleaned_list) == 0) {
  stop(
    "No usable GPS records were cleaned. See outputs/qc/cleaning_summary.csv.",
    call. = FALSE
  )
}

all_tracks <- dplyr::bind_rows(cleaned_list) |>
  arrange(study_id, individual_id, timestamp)

if (nrow(all_tracks) == 0) {
  stop(
    "Cleaned track object has zero rows. See outputs/qc/cleaning_summary.csv.",
    call. = FALSE
  )
}

###############################################################
# SAVE OUTPUTS
###############################################################

saveRDS(all_tracks, "data/processed/bobcat_tracks_clean.rds")

write_csv(
  sf::st_drop_geometry(all_tracks),
  "data/processed/bobcat_tracks_clean.csv"
)

###############################################################
# FINAL VALIDATION
###############################################################

cat("\n=====================================\n")
cat("CLEANING SUMMARY\n")
cat("=====================================\n\n")

print(qc_table)

cat("\nStudies cleaned:", length(cleaned_list), "\n")
cat("Total records:", nrow(all_tracks), "\n")
cat("Individuals:", dplyr::n_distinct(all_tracks$individual_id), "\n")
cat("Output: data/processed/bobcat_tracks_clean.rds\n")
cat("QC: outputs/qc/cleaning_summary.csv\n")

###############################################################
# RUNTIME
###############################################################

runtime <- round(difftime(Sys.time(), start_time, units = "secs"), 2)

cat("\nRuntime:", runtime, "seconds\n")
cat("Done.\n")
