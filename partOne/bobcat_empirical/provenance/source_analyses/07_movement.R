###############################################################
#
# Script: 07_movement_models.R
#
# Purpose:
#   Build movement kernels and prepare data for iSSA-style
#   movement modeling.
#
# Inputs:
#   data/processed/bobcat_step_data.rds
#
# Outputs:
#   data/processed/movement_kernels.rds
#   data/processed/issa_ready_steps.rds
#   outputs/diagnostics/movement_distributions.png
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
  "sf",
  "readr",
  "purrr",
  "lubridate",
  "geosphere",
  "tidyr",
  "gridExtra"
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
  dplyr::arrange(study_id, individual_id, timestamp)

steps_model <- steps |>
  dplyr::mutate(
    stratum_id = paste(study_id, individual_id, step_number, sep = "_")
  ) |>
  dplyr::filter(
    !is.na(from_long),
    !is.na(from_lat),
    !is.na(to_long),
    !is.na(to_lat),
    !is.na(bearing_deg),
    is.finite(step_m),
    step_m > 0
  )

###############################################################
# MOVEMENT KERNEL ESTIMATION
###############################################################

movement_kernel <- steps |>
  dplyr::group_by(study_id, individual_id) |>
  dplyr::summarise(
    mean_step = mean(step_m, na.rm = TRUE),
    sd_step = sd(step_m, na.rm = TRUE),
    median_step = median(step_m, na.rm = TRUE),
    mean_turn = mean(abs(turn_angle), na.rm = TRUE),
    sd_turn = sd(turn_angle, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

###############################################################
# SIMPLE STEP AVAILABILITY GENERATION
###############################################################

generate_available_steps <- function(df, n_samples = 5) {
  
  df <- df |>
    dplyr::arrange(timestamp)
  
  n_steps <- nrow(df)
  
  if (n_steps == 0) {
    return(tibble::tibble())
  }
  
  n_available <- n_steps * n_samples
  mean_step <- mean(df$step_m, na.rm = TRUE)
  
  if (!is.finite(mean_step) || mean_step <= 0) {
    mean_step <- median(steps$step_m, na.rm = TRUE)
  }
  
  avail_angle <- stats::runif(n_available, -180, 180)
  start_xy <- cbind(
    rep(df$from_long, each = n_samples),
    rep(df$from_lat, each = n_samples)
  )
  start_bearing <- rep(df$bearing_deg, each = n_samples)
  avail_bearing <- (start_bearing + avail_angle + 360) %% 360
  avail_step <- stats::rlnorm(
    n_available,
    meanlog = log(mean_step),
    sdlog = 1
  )
  end_xy <- geosphere::destPoint(
    p = start_xy,
    b = avail_bearing,
    d = avail_step
  )
  
  tibble::tibble(
    study_id = rep(df$study_id, each = n_samples),
    individual_id = rep(df$individual_id, each = n_samples),
    timestamp = rep(df$timestamp, each = n_samples),
    step_number = rep(df$step_number, each = n_samples),
    stratum_id = rep(df$stratum_id, each = n_samples),
    sample_id = rep(seq_len(n_samples), times = n_steps),
    used = 0L,
    from_long = start_xy[, 1],
    from_lat = start_xy[, 2],
    end_long = end_xy[, 1],
    end_lat = end_xy[, 2],
    avail_step = avail_step,
    avail_angle = avail_angle,
    avail_bearing = avail_bearing
  )
}

###############################################################
# BUILD ISSA STRUCTURE
###############################################################

steps_used <- steps_model |>
  dplyr::mutate(
    sample_id = 0L,
    used = 1L,
    end_long = to_long,
    end_lat = to_lat,
    avail_step = step_m,
    avail_angle = turn_angle,
    avail_bearing = bearing_deg
  ) |>
  dplyr::select(
    study_id,
    individual_id,
    timestamp,
    step_number,
    stratum_id,
    sample_id,
    used,
    from_long,
    from_lat,
    end_long,
    end_lat,
    avail_step,
    avail_angle,
    avail_bearing
  )

cat("Generating available steps (this may take time)...\n")

steps_avail <- steps_model |>
  dplyr::group_by(study_id, individual_id) |>
  dplyr::group_split() |>
  purrr::map_dfr(generate_available_steps)

issa_ready <- dplyr::bind_rows(steps_used, steps_avail)

###############################################################
# SAVE OUTPUTS
###############################################################

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/diagnostics", recursive = TRUE, showWarnings = FALSE)

saveRDS(movement_kernel, "data/processed/movement_kernels.rds")
saveRDS(issa_ready, "data/processed/issa_ready_steps.rds")

###############################################################
# DIAGNOSTIC PLOT
###############################################################

p1 <- ggplot(steps, aes(x = step_m)) +
  geom_histogram(bins = 50) +
  theme_minimal() +
  labs(title = "Observed Step Length Distribution")

p2 <- ggplot(steps, aes(x = abs(turn_angle))) +
  geom_histogram(bins = 50) +
  theme_minimal() +
  labs(title = "Turn Angle Distribution")

ggsave(
  "outputs/diagnostics/movement_distributions.png",
  gridExtra::grid.arrange(p1, p2, ncol = 2),
  width = 12,
  height = 6,
  dpi = 300
)

###############################################################
# SUMMARY
###############################################################

cat("\n=====================================\n")
cat("MOVEMENT MODEL PREP COMPLETE\n")
cat("=====================================\n\n")

cat("Individuals:", n_distinct(steps$individual_id), "\n")
cat("Used + Available rows:", nrow(issa_ready), "\n")

runtime <- round(difftime(Sys.time(), start_time, units = "secs"), 2)

cat("\nRuntime:", runtime, "seconds\n")
cat("Done.\n")
