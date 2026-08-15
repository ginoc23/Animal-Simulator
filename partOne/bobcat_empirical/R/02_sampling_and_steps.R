characterize_sampling_and_build_steps <- function(locations, config) {
  groups <- split(locations, interaction(locations$study_id,
                                          locations$individual_id, drop = TRUE))
  interval_rows <- list(); frequency_rows <- list()
  spike_rows <- list(); retained_groups <- list()

  for (name in names(groups)) {
    x <- groups[[name]][order(groups[[name]]$timestamp), ]
    dt <- c(NA_real_, diff(as.numeric(x$timestamp)))
    positive <- dt[is.finite(dt) & dt > 0]
    dom <- dominant_interval(positive)
    rounded <- rounded_interval(positive)
    tab <- sort(table(rounded), decreasing = TRUE)
    top_share <- if (length(tab)) as.numeric(tab[1]) / sum(tab) else NA_real_
    gap_threshold <- max(config$qc[["gap_multiplier"]] * dom,
                         config$qc[["minimum_gap_threshold_s"]], na.rm = TRUE)

    interval_rows[[name]] <- data.frame(
      study_id = x$study_id[1], individual_id = x$individual_id[1],
      n_locations = nrow(x), n_intervals = length(positive),
      dominant_interval_s = dom, median_interval_s = qvalue(positive, .5),
      p05_interval_s = qvalue(positive, .05),
      p95_interval_s = qvalue(positive, .95),
      max_interval_s = if (length(positive)) max(positive) else NA_real_,
      dominant_interval_share = top_share,
      schedule_class = ifelse(top_share >= .8, "predominantly_regular",
        ifelse(top_share >= .5, "mixed_schedule", "burst_or_complex_duty_cycle")),
      gap_threshold_s = gap_threshold, stringsAsFactors = FALSE)
    if (length(tab)) {
      frequency_rows[[name]] <- data.frame(
        study_id = x$study_id[1], individual_id = x$individual_id[1],
        rounded_interval_s = as.numeric(names(tab)), count = as.integer(tab),
        proportion = as.numeric(tab) / sum(tab), rank = seq_along(tab),
        stringsAsFactors = FALSE)
    }

    dprev <- c(NA_real_, haversine_m(head(x$longitude, -1), head(x$latitude, -1),
      tail(x$longitude, -1), tail(x$latitude, -1)))
    inbound_speed <- dprev / dt
    outbound_speed <- c(inbound_speed[-1], NA_real_)
    skip_distance <- rep(NA_real_, nrow(x)); span_seconds <- rep(NA_real_, nrow(x))
    if (nrow(x) >= 3L) {
      middle <- 2:(nrow(x) - 1L)
      skip_distance[middle] <- haversine_m(x$longitude[middle - 1L],
        x$latitude[middle - 1L], x$longitude[middle + 1L], x$latitude[middle + 1L])
      span_seconds[middle] <- as.numeric(x$timestamp[middle + 1L]) -
        as.numeric(x$timestamp[middle - 1L])
    }
    two_leg <- dprev + c(dprev[-1], NA_real_)
    detour_ratio <- skip_distance / two_leg
    spike <- is.finite(inbound_speed) & is.finite(outbound_speed) &
      inbound_speed > config$qc[["spike_speed_m_s"]] &
      outbound_speed > config$qc[["spike_speed_m_s"]] &
      is.finite(detour_ratio) & detour_ratio < config$qc[["spike_detour_ratio"]] &
      is.finite(span_seconds) & span_seconds <= 2 * gap_threshold
    spike[is.na(spike)] <- FALSE
    if (any(spike)) {
      spike_rows[[name]] <- data.frame(
        study_id = x$study_id[spike], individual_id = x$individual_id[spike],
        event_id = x$event_id[spike], timestamp = x$timestamp[spike],
        inbound_speed_m_s = inbound_speed[spike],
        outbound_speed_m_s = outbound_speed[spike],
        detour_ratio = detour_ratio[spike], stringsAsFactors = FALSE)
    }
    x$isolated_relocation_spike <- spike
    retained_groups[[name]] <- x[!spike, ]
  }

  sampling <- do.call(rbind, interval_rows); rownames(sampling) <- NULL
  frequencies <- do.call(rbind, frequency_rows); rownames(frequencies) <- NULL
  spikes <- if (length(spike_rows)) do.call(rbind, spike_rows) else data.frame(
    study_id = character(), individual_id = character(), event_id = character(),
    timestamp = as.POSIXct(character()), inbound_speed_m_s = numeric(),
    outbound_speed_m_s = numeric(), detour_ratio = numeric())
  final_locations <- do.call(rbind, retained_groups)
  final_locations <- final_locations[order(final_locations$study_id,
    final_locations$individual_id, final_locations$timestamp), ]
  rownames(final_locations) <- NULL

  final_groups <- split(final_locations, interaction(final_locations$study_id,
    final_locations$individual_id, drop = TRUE))
  step_rows <- vector("list", length(final_groups)); names(step_rows) <- names(final_groups)
  for (name in names(final_groups)) {
    x <- final_groups[[name]][order(final_groups[[name]]$timestamp), ]
    if (nrow(x) < 2L) next
    s <- sampling[sampling$study_id == x$study_id[1] &
                    sampling$individual_id == x$individual_id[1], ]
    dt <- diff(as.numeric(x$timestamp))
    distance <- haversine_m(head(x$longitude, -1), head(x$latitude, -1),
                            tail(x$longitude, -1), tail(x$latitude, -1))
    bearing <- bearing_deg(head(x$longitude, -1), head(x$latitude, -1),
                           tail(x$longitude, -1), tail(x$latitude, -1))
    speed <- distance / dt
    tolerance <- max(config$qc[["regular_interval_min_tolerance_s"]],
      config$qc[["regular_interval_tolerance"]] * s$dominant_interval_s)
    regular <- is.finite(dt) & dt > 0 & abs(dt - s$dominant_interval_s) <= tolerance
    gap <- is.finite(dt) & dt > s$gap_threshold_s
    unrealistic <- !is.finite(speed) | speed > config$qc[["max_speed_m_s"]]
    valid <- regular & !gap & !unrealistic
    reason <- rep("", length(dt))
    reason <- append_reason(reason, !is.finite(dt) | dt <= 0, "nonpositive_interval")
    reason <- append_reason(reason, gap, "gap")
    reason <- append_reason(reason, !regular & !gap, "off_schedule_interval")
    reason <- append_reason(reason, unrealistic, "unrealistic_speed")
    turn <- rep(NA_real_, length(dt))
    if (length(dt) >= 2L) {
      ok <- valid[-1] & valid[-length(valid)]
      idx <- which(ok) + 1L
      turn[idx] <- wrap_turn_deg(bearing[idx] - bearing[idx - 1L])
    }
    midpoint <- as.POSIXct((as.numeric(head(x$timestamp, -1)) +
      as.numeric(tail(x$timestamp, -1))) / 2, origin = "1970-01-01", tz = "UTC")
    step_rows[[name]] <- data.frame(
      study_id = x$study_id[1], individual_id = x$individual_id[1],
      sex = tail(x$sex, -1), from_event_id = head(x$event_id, -1),
      to_event_id = tail(x$event_id, -1), from_timestamp = head(x$timestamp, -1),
      to_timestamp = tail(x$timestamp, -1), midpoint_utc = midpoint,
      from_longitude = head(x$longitude, -1), from_latitude = head(x$latitude, -1),
      to_longitude = tail(x$longitude, -1), to_latitude = tail(x$latitude, -1),
      dt_s = dt, dominant_interval_s = s$dominant_interval_s,
      distance_m = distance, speed_m_s = speed, bearing_deg = bearing,
      turn_angle_deg = turn, abs_turn_angle_deg = abs(turn),
      directional_persistence = cos(turn * pi / 180), gap = gap,
      regular_interval = regular, unrealistic_speed = unrealistic,
      valid_distribution_step = valid, step_qc_reason = reason,
      stringsAsFactors = FALSE)
  }
  step_rows <- step_rows[!vapply(step_rows, is.null, logical(1))]
  steps <- do.call(rbind, step_rows); rownames(steps) <- NULL

  interval_bins <- cut(steps$dt_s,
    breaks = c(-Inf, 30, 90, 600, 5400, 10800, 21600, 86400, Inf),
    labels = c("<30s", "30-90s", "90s-10m", "10-90m", "90m-3h",
               "3-6h", "6-24h", ">24h"), right = FALSE)
  interval_hist <- as.data.frame(table(study_id = steps$study_id,
    interval_bin = interval_bins), stringsAsFactors = FALSE)
  interval_hist <- interval_hist[interval_hist$Freq > 0, ]
  step_qc <- split_apply(steps, c("study_id"), function(x) data.frame(
    study_id = x$study_id[1], steps_total = nrow(x),
    valid_distribution_steps = sum(x$valid_distribution_step),
    gap_steps = sum(x$gap), off_schedule_steps = sum(!x$regular_interval & !x$gap),
    unrealistic_speed_steps = sum(x$unrealistic_speed),
    max_retained_speed_m_s = if (any(x$valid_distribution_step))
      max(x$speed_m_s[x$valid_distribution_step]) else NA_real_))

  write_csv_output(sampling, "outputs/qc/sampling_by_individual.csv",
    "Per-animal sampling interval and duty-cycle characterization",
    "R/02_sampling_and_steps.R", inputs = "bobcat_locations_initial_qc.rds")
  write_csv_output(frequencies, "outputs/qc/interval_frequency.csv",
    "Complete rounded sampling-interval frequency table per animal",
    "R/02_sampling_and_steps.R", inputs = "bobcat_locations_initial_qc.rds")
  write_csv_output(interval_hist, "outputs/qc/interval_histogram_by_study.csv",
    "Study-level counts in interpretable sampling interval bins",
    "R/02_sampling_and_steps.R", inputs = "bobcat_steps.rds")
  write_csv_output(spikes, "outputs/qc/isolated_relocation_spikes.csv",
    "Locations removed by the configurable isolated GPS-spike rule",
    "R/02_sampling_and_steps.R", classification = "derived",
    inputs = "bobcat_locations_initial_qc.rds; qc_parameters.csv")
  write_csv_output(step_qc, "outputs/qc/step_qc_summary.csv",
    "Counts of gaps, off-schedule intervals, and unrealistic-speed steps",
    "R/02_sampling_and_steps.R", classification = "derived",
    inputs = "bobcat_steps.rds")
  write_rds_output(final_locations, "data/processed/bobcat_locations_qc.rds",
    "Verified bobcat locations after isolated relocation-spike screening",
    "R/02_sampling_and_steps.R", inputs = "bobcat_locations_initial_qc.rds; qc_parameters.csv")
  write_rds_output(steps, "data/processed/bobcat_steps.rds",
    "All bobcat steps with cadence, gap, speed, turn, and validity fields",
    "R/02_sampling_and_steps.R adapted from Lynx_rufMove/05_trackSummary.R",
    inputs = "bobcat_locations_qc.rds; sampling_by_individual.csv; qc_parameters.csv",
    notes = "Use valid_distribution_step for empirical distributions")
  list(locations = final_locations, steps = steps, sampling = sampling)
}

