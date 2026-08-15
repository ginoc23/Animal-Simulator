###############################################################
#
# Script: 06_behavior_analysis.R
#
# Purpose:
#   Identify behavioral structure in bobcat movement:
#   - diel activity patterns
#   - active/inactive classification
#   - population comparisons
#
# Inputs:
#   data/processed/bobcat_step_data.rds
#   data/processed/bobcat_movement_summary.csv
#
# Outputs:
#   outputs/tables/diel_activity_summary.csv
#   outputs/tables/behavior_classification.rds
#   outputs/maps/activity_by_hour.png
#
###############################################################

rm(list = ls())
cat("\014")

start_time <- Sys.time()

###############################################################
# Packages
###############################################################

required_packages <- c(
  "dplyr",
  "ggplot2",
  "lubridate",
  "readr",
  "sf",
  "tibble"
)

invisible(lapply(required_packages, library, character.only = TRUE))

###############################################################
# INPUT
###############################################################

step_path <- "data/processed/bobcat_step_data.rds"

if (!file.exists(step_path)) {
  stop("Step data not found. Run Script 05 first.")
}

steps <- readRDS(step_path)

###############################################################
# PREP
###############################################################

steps <- steps |>
  mutate(
    hour = lubridate::hour(timestamp)
  )

###############################################################
# ACTIVE / INACTIVE CLASSIFICATION
###############################################################

# simple ecological threshold (will be refined later)
movement_threshold <- median(steps$step_m, na.rm = TRUE)

steps <- steps |>
  mutate(
    activity_state = case_when(
      step_m > movement_threshold ~ "active",
      step_m <= movement_threshold ~ "inactive",
      TRUE ~ NA_character_
    )
  )

###############################################################
# DIEL ACTIVITY PATTERNS
###############################################################

diel_summary <- steps |>
  group_by(hour, study_id) |>
  summarise(
    mean_step = mean(step_m, na.rm = TRUE),
    mean_speed = mean(speed_m_hr, na.rm = TRUE),
    active_ratio = mean(activity_state == "active", na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

###############################################################
# SAVE TABLES
###############################################################

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

write_csv(
  diel_summary,
  "outputs/tables/diel_activity_summary.csv"
)

saveRDS(
  steps,
  "outputs/tables/behavior_classification.rds"
)

###############################################################
# PLOT: ACTIVITY BY HOUR
###############################################################

p <- ggplot(diel_summary, aes(x = hour, y = mean_speed, color = study_id)) +
  geom_line() +
  theme_minimal() +
  labs(
    title = "Bobcat Diel Movement Activity",
    x = "Hour of Day",
    y = "Mean Speed (m/hr)"
  )

ggsave(
  "outputs/maps/activity_by_hour.png",
  p,
  width = 10,
  height = 6,
  dpi = 300
)

###############################################################
# SUMMARY
###############################################################

cat("\n=====================================\n")
cat("BEHAVIOR ANALYSIS COMPLETE\n")
cat("=====================================\n\n")

cat("Hours analyzed:", n_distinct(steps$hour), "\n")
cat("Records:", nrow(steps), "\n")

runtime <- round(difftime(Sys.time(), start_time, units = "secs"), 2)

cat("\nRuntime:", runtime, "seconds\n")
cat("Done.\n")