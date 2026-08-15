###############################################################
#
# Script: 05_trackSummary.R
#
# Purpose:
#   Generate movement metrics (step length, speed, turn angle)
#   from cleaned bobcat telemetry data.
#
# Inputs:
#   data/processed/bobcat_tracks_clean.rds
#
# Outputs:
#   data/processed/bobcat_movement_summary.csv
#   data/processed/bobcat_step_data.rds
#   data/processed/bobcat_step_data.csv
#   outputs/qc/track_summary_qc.csv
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
  "sf",
  "readr",
  "lubridate",
  "geosphere",
  "purrr",
  "tibble"
)

invisible(lapply(required_packages, library, character.only = TRUE))

###############################################################
# INPUT
###############################################################

clean_path <- "data/processed/bobcat_tracks_clean.rds"

if (!file.exists(clean_path)) {
  stop("Clean dataset not found. Run Script 03 first.", call. = FALSE)
}

tracks <- readRDS(clean_path)

if (!inherits(tracks, "sf")) {
  stop("Input must be an sf object.", call. = FALSE)
}

required_cols <- c("study_id", "individual_id", "timestamp", "location_long", "location_lat")
missing_cols <- setdiff(required_cols, names(tracks))

if (length(missing_cols) > 0) {
  stop(
    "Clean data is missing required columns: ",
    paste(missing_cols, collapse = ", "),
    call. = FALSE
  )
}

if (nrow(tracks) == 0) {
  stop("Clean data has zero rows. Re-run Script 03.", call. = FALSE)
}

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/qc", showWarnings = FALSE, recursive = TRUE)

###############################################################
# PREP
###############################################################

tracks_df <- tracks |>
  sf::st_drop_geometry() |>
  mutate(
    timestamp = as.POSIXct(timestamp, tz = "UTC"),
    location_long = as.numeric(location_long),
    location_lat = as.numeric(location_lat)
  ) |>
  filter(
    !is.na(study_id),
    !is.na(individual_id),
    !is.na(timestamp),
    !is.na(location_long),
    !is.na(location_lat)
  ) |>
  arrange(study_id, individual_id, timestamp) |>
  distinct(study_id, individual_id, timestamp, location_long, location_lat, .keep_all = TRUE)

###############################################################
# STEP CALCULATION FUNCTION
###############################################################

normalize_angle <- function(x) {
  ((x + 180) %% 360) - 180
}

calc_steps <- function(df) {
  df <- df |>
    arrange(timestamp) |>
    mutate(
      from_timestamp = lag(timestamp),
      from_long = lag(location_long),
      from_lat = lag(location_lat),
      to_timestamp = timestamp,
      to_long = location_long,
      to_lat = location_lat,
      dt_hours = as.numeric(difftime(to_timestamp, from_timestamp, units = "hours"))
    )

  if (nrow(df) < 2) {
    return(tibble())
  }

  valid_step <- !is.na(df$from_long) &
    !is.na(df$from_lat) &
    !is.na(df$to_long) &
    !is.na(df$to_lat) &
    !is.na(df$dt_hours) &
    df$dt_hours > 0

  df$step_m <- NA_real_
  df$step_m[valid_step] <- geosphere::distHaversine(
    cbind(df$from_long[valid_step], df$from_lat[valid_step]),
    cbind(df$to_long[valid_step], df$to_lat[valid_step])
  )

  df$speed_m_hr <- ifelse(
    valid_step,
    df$step_m / df$dt_hours,
    NA_real_
  )

  df$bearing_deg <- NA_real_
  df$bearing_deg[valid_step] <- geosphere::bearing(
    cbind(df$from_long[valid_step], df$from_lat[valid_step]),
    cbind(df$to_long[valid_step], df$to_lat[valid_step])
  )

  df$turn_angle <- normalize_angle(df$bearing_deg - lag(df$bearing_deg))

  df |>
    mutate(step_number = row_number() - 1L) |>
    filter(valid_step) |>
    select(
      study_id,
      individual_id,
      step_number,
      from_timestamp,
      to_timestamp,
      from_long,
      from_lat,
      to_long,
      to_lat,
      dt_hours,
      step_m,
      speed_m_hr,
      bearing_deg,
      turn_angle,
      everything()
    )
}

###############################################################
# APPLY BY STUDY AND INDIVIDUAL
###############################################################

step_data <- tracks_df |>
  group_by(study_id, individual_id) |>
  group_split() |>
  purrr::map_dfr(calc_steps)

if (nrow(step_data) == 0) {
  stop("No valid movement steps were calculated.", call. = FALSE)
}

step_data <- step_data |>
  mutate(
    speed_m_s = speed_m_hr / 3600,
    step_km = step_m / 1000
  )

###############################################################
# INDIVIDUAL SUMMARY METRICS
###############################################################

summary_table <- step_data |>
  group_by(study_id, individual_id) |>
  summarise(
    n_fixes = n() + 1L,
    n_steps = sum(!is.na(step_m)),
    start_time = min(from_timestamp, na.rm = TRUE),
    end_time = max(to_timestamp, na.rm = TRUE),
    duration_days = as.numeric(difftime(end_time, start_time, units = "days")),
    total_distance_m = sum(step_m, na.rm = TRUE),
    total_distance_km = total_distance_m / 1000,
    mean_step_m = mean(step_m, na.rm = TRUE),
    median_step_m = median(step_m, na.rm = TRUE),
    max_step_m = max(step_m, na.rm = TRUE),
    mean_dt_hours = mean(dt_hours, na.rm = TRUE),
    median_dt_hours = median(dt_hours, na.rm = TRUE),
    mean_speed_m_hr = mean(speed_m_hr, na.rm = TRUE),
    median_speed_m_hr = median(speed_m_hr, na.rm = TRUE),
    max_speed_m_hr = max(speed_m_hr, na.rm = TRUE),
    sd_speed_m_hr = sd(speed_m_hr, na.rm = TRUE),
    mean_abs_turn_angle = mean(abs(turn_angle), na.rm = TRUE),
    .groups = "drop"
  ) |>
  arrange(study_id, individual_id)

###############################################################
# QC TABLE
###############################################################

qc_table <- step_data |>
  group_by(study_id, individual_id) |>
  summarise(
    n_steps = n(),
    zero_time_steps = sum(dt_hours <= 0, na.rm = TRUE),
    missing_step_m = sum(is.na(step_m)),
    missing_speed = sum(is.na(speed_m_hr)),
    max_speed_m_hr = max(speed_m_hr, na.rm = TRUE),
    p99_speed_m_hr = quantile(speed_m_hr, probs = 0.99, na.rm = TRUE),
    .groups = "drop"
  ) |>
  arrange(desc(max_speed_m_hr))

###############################################################
# SAVE OUTPUTS
###############################################################

write_csv(
  summary_table,
  "data/processed/bobcat_movement_summary.csv"
)

saveRDS(
  step_data,
  "data/processed/bobcat_step_data.rds"
)

write_csv(
  step_data,
  "data/processed/bobcat_step_data.csv"
)

write_csv(
  qc_table,
  "outputs/qc/track_summary_qc.csv"
)

###############################################################
# REPORT
###############################################################

cat("\n=====================================\n")
cat("MOVEMENT SUMMARY COMPLETE\n")
cat("=====================================\n\n")

cat("Studies:", n_distinct(summary_table$study_id), "\n")
cat("Individuals:", n_distinct(summary_table$individual_id), "\n")
cat("Total steps:", nrow(step_data), "\n")
cat("Summary: data/processed/bobcat_movement_summary.csv\n")
cat("Steps: data/processed/bobcat_step_data.rds\n")
cat("QC: outputs/qc/track_summary_qc.csv\n")

runtime <- round(difftime(Sys.time(), start_time, units = "secs"), 2)

cat("\nRuntime:", runtime, "seconds\n")
cat("Done.\n")
