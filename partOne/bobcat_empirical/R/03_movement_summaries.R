build_movement_summaries <- function(locations, steps, config) {
  valid <- steps[steps$valid_distribution_step, ]
  if (!nrow(valid)) stop("No cadence-controlled valid steps remain after QC.")

  movement_individual <- split_apply(valid, c("study_id", "individual_id"), function(x) {
    sx <- x$sex[which(!is.na(x$sex) & x$sex != "")[1]]
    data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
      sex = if (length(sx)) sx else NA_character_,
      dominant_interval_s = x$dominant_interval_s[1],
      as.list(c(summarize_numeric(x$distance_m, "step_m"),
                summarize_numeric(x$speed_m_s, "speed_m_s"))),
      stringsAsFactors = FALSE, check.names = FALSE)
  })
  movement_study <- split_apply(movement_individual,
    c("study_id", "dominant_interval_s"), function(x) data.frame(
      study_id = x$study_id[1], dominant_interval_s = x$dominant_interval_s[1],
      individuals = nrow(x),
      median_individual_median_step_m = qvalue(x$step_m_median, .5),
      p25_individual_median_step_m = qvalue(x$step_m_median, .25),
      p75_individual_median_step_m = qvalue(x$step_m_median, .75),
      median_individual_p95_step_m = qvalue(x$step_m_p95, .5),
      median_individual_median_speed_m_s = qvalue(x$speed_m_s_median, .5),
      p25_individual_median_speed_m_s = qvalue(x$speed_m_s_median, .25),
      p75_individual_median_speed_m_s = qvalue(x$speed_m_s_median, .75),
      stringsAsFactors = FALSE))

  turns <- valid[is.finite(valid$turn_angle_deg), ]
  turning_individual <- split_apply(turns, c("study_id", "individual_id"), function(x)
    data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
      dominant_interval_s = x$dominant_interval_s[1], turns = nrow(x),
      mean_cos_turn = mean(x$directional_persistence),
      mean_abs_turn_deg = mean(x$abs_turn_angle_deg),
      median_abs_turn_deg = qvalue(x$abs_turn_angle_deg, .5),
      p25_abs_turn_deg = qvalue(x$abs_turn_angle_deg, .25),
      p75_abs_turn_deg = qvalue(x$abs_turn_angle_deg, .75),
      p95_abs_turn_deg = qvalue(x$abs_turn_angle_deg, .95), stringsAsFactors = FALSE))
  turning_study <- split_apply(turning_individual,
    c("study_id", "dominant_interval_s"), function(x) data.frame(
      study_id = x$study_id[1], dominant_interval_s = x$dominant_interval_s[1],
      individuals = nrow(x),
      median_individual_mean_cos_turn = qvalue(x$mean_cos_turn, .5),
      p25_individual_mean_cos_turn = qvalue(x$mean_cos_turn, .25),
      p75_individual_mean_cos_turn = qvalue(x$mean_cos_turn, .75),
      median_individual_median_abs_turn_deg = qvalue(x$median_abs_turn_deg, .5),
      p25_individual_median_abs_turn_deg = qvalue(x$median_abs_turn_deg, .25),
      p75_individual_median_abs_turn_deg = qvalue(x$median_abs_turn_deg, .75),
      stringsAsFactors = FALSE))

  timezones <- setNames(config$studies$timezone, config$studies$study_id)
  # Format once per study/time zone; per-row formatting is prohibitively slow.
  valid$local_date <- as.Date(rep(NA_character_, nrow(valid)))
  valid$local_hour <- rep(NA_integer_, nrow(valid))
  for (sid in unique(valid$study_id)) {
    idx <- which(valid$study_id == sid)
    zone <- unname(timezones[as.character(sid)])
    if (length(zone) == 0L || is.na(zone)) zone <- "UTC"
    valid$local_date[idx] <- as.Date(format(valid$midpoint_utc[idx], tz = zone, format = "%Y-%m-%d"))
    valid$local_hour[idx] <- as.integer(format(valid$midpoint_utc[idx], tz = zone, format = "%H"))
  }
  utc_hour_decimal <- as.numeric(format(valid$midpoint_utc, tz = "UTC", format = "%H")) +
    as.numeric(format(valid$midpoint_utc, tz = "UTC", format = "%M")) / 60 +
    as.numeric(format(valid$midpoint_utc, tz = "UTC", format = "%S")) / 3600
  midpoint_lon <- (valid$from_longitude + valid$to_longitude) / 2
  valid$solar_hour <- floor((utc_hour_decimal + midpoint_lon / 15) %% 24)

  daily <- split_apply(valid, c("study_id", "individual_id", "local_date"), function(x) {
    x <- x[order(x$from_timestamp), ]
    span_h <- as.numeric(difftime(max(x$to_timestamp), min(x$from_timestamp), units = "hours"))
    expected_steps <- if (is.finite(span_h) && x$dominant_interval_s[1] > 0)
      span_h * 3600 / x$dominant_interval_s[1] else NA_real_
    coverage <- if (is.finite(expected_steps) && expected_steps > 0)
      min(1, nrow(x) / expected_steps) else NA_real_
    net <- haversine_m(x$from_longitude[1], x$from_latitude[1],
                       tail(x$to_longitude, 1), tail(x$to_latitude, 1))
    data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
      local_date = as.character(x$local_date[1]),
      dominant_interval_s = x$dominant_interval_s[1], valid_steps = nrow(x),
      observed_span_h = span_h, scheduled_step_coverage = coverage,
      observed_distance_m = sum(x$distance_m), net_displacement_m = net,
      mean_speed_m_s = mean(x$speed_m_s),
      full_day_eligible = span_h >= config$qc[["full_day_min_span_h"]] &&
        coverage >= config$qc[["full_day_min_coverage"]], stringsAsFactors = FALSE)
  })
  daily_individual <- split_apply(daily, c("study_id", "individual_id"), function(x)
    data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
      days_observed = nrow(x), eligible_full_days = sum(x$full_day_eligible),
      median_observed_distance_m = qvalue(x$observed_distance_m, .5),
      p25_observed_distance_m = qvalue(x$observed_distance_m, .25),
      p75_observed_distance_m = qvalue(x$observed_distance_m, .75),
      median_net_displacement_m = qvalue(x$net_displacement_m, .5),
      median_eligible_distance_m = if (any(x$full_day_eligible))
        qvalue(x$observed_distance_m[x$full_day_eligible], .5) else NA_real_,
      stringsAsFactors = FALSE))
  daily_study <- split_apply(daily_individual, c("study_id"), function(x)
    data.frame(study_id = x$study_id[1], individuals = nrow(x),
      individuals_with_eligible_days = sum(x$eligible_full_days > 0),
      total_eligible_days = sum(x$eligible_full_days),
      median_individual_observed_daily_distance_m = qvalue(x$median_observed_distance_m, .5),
      p25_individual_observed_daily_distance_m = qvalue(x$median_observed_distance_m, .25),
      p75_individual_observed_daily_distance_m = qvalue(x$median_observed_distance_m, .75),
      median_individual_daily_net_displacement_m = qvalue(x$median_net_displacement_m, .5),
      stringsAsFactors = FALSE))

  diel_individual <- split_apply(valid,
    c("study_id", "individual_id", "dominant_interval_s", "solar_hour"), function(x)
      data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
        dominant_interval_s = x$dominant_interval_s[1], solar_hour = x$solar_hour[1], steps = nrow(x), mean_step_m = mean(x$distance_m),
        median_step_m = qvalue(x$distance_m, .5), mean_speed_m_s = mean(x$speed_m_s),
        median_speed_m_s = qvalue(x$speed_m_s, .5), stringsAsFactors = FALSE))
  diel_study <- split_apply(diel_individual, c("study_id", "dominant_interval_s", "solar_hour"), function(x)
    data.frame(study_id = x$study_id[1], dominant_interval_s = x$dominant_interval_s[1], solar_hour = x$solar_hour[1],
      individuals = nrow(x), steps = sum(x$steps),
      mean_of_individual_mean_step_m = mean(x$mean_step_m),
      median_of_individual_median_step_m = qvalue(x$median_step_m, .5),
      mean_of_individual_mean_speed_m_s = mean(x$mean_speed_m_s), stringsAsFactors = FALSE))
  civil_diel <- split_apply(valid,
    c("study_id", "individual_id", "dominant_interval_s", "local_hour"), function(x)
      data.frame(study_id = x$study_id[1], individual_id = x$individual_id[1],
        dominant_interval_s = x$dominant_interval_s[1], local_hour = x$local_hour[1], steps = nrow(x), mean_step_m = mean(x$distance_m),
        mean_speed_m_s = mean(x$speed_m_s), stringsAsFactors = FALSE))

  write_csv_output(movement_individual, "outputs/tables/step_speed_distribution_by_individual.csv",
    "Cadence-controlled empirical step-length and speed distributions by bobcat",
    "R/03_movement_summaries.R adapted from Lynx_rufMove/05_trackSummary.R", inputs = "bobcat_steps.rds")
  write_csv_output(movement_study, "outputs/tables/step_speed_distribution_by_study.csv",
    "Individual-weighted step and speed summaries by study and interval",
    "R/03_movement_summaries.R", inputs = "step_speed_distribution_by_individual.csv")
  write_csv_output(turning_individual, "outputs/tables/turning_distribution_by_individual.csv",
    "Turning-angle and directional-persistence summaries by bobcat",
    "R/03_movement_summaries.R", inputs = "bobcat_steps.rds")
  write_csv_output(turning_study, "outputs/tables/turning_distribution_by_study.csv",
    "Individual-weighted turning summaries by study and interval",
    "R/03_movement_summaries.R", inputs = "turning_distribution_by_individual.csv")
  write_csv_output(daily, "outputs/tables/daily_movement_observed.csv",
    "Observed daily path-distance lower bounds, net displacement, and coverage",
    "R/03_movement_summaries.R", inputs = "bobcat_steps.rds",
    notes = "No interpolation across gaps; observed_distance_m is a lower bound")
  write_csv_output(daily_individual, "outputs/tables/daily_movement_by_individual.csv",
    "Per-bobcat daily movement summaries with eligible-day counts",
    "R/03_movement_summaries.R", inputs = "daily_movement_observed.csv")
  write_csv_output(daily_study, "outputs/tables/daily_movement_by_study.csv",
    "Individual-weighted study daily movement summaries",
    "R/03_movement_summaries.R", inputs = "daily_movement_by_individual.csv")
  write_csv_output(diel_individual, "outputs/tables/diel_movement_solar_by_individual.csv",
    "Per-bobcat movement by longitude-derived solar hour",
    "R/03_movement_summaries.R replacing Lynx_rufMove/06_behavior.R", inputs = "bobcat_steps.rds")
  write_csv_output(diel_study, "outputs/tables/diel_movement_solar_by_study.csv",
    "Individual-weighted study movement by solar hour",
    "R/03_movement_summaries.R", inputs = "diel_movement_solar_by_individual.csv")
  write_csv_output(civil_diel, "outputs/tables/diel_movement_local_clock_by_individual.csv",
    "Per-bobcat movement by local civil-clock hour",
    "R/03_movement_summaries.R", inputs = "bobcat_steps.rds; studies.csv")
}


