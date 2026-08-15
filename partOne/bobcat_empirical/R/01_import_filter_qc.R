import_and_filter_locations <- function(input_root, config) {
  study_dirs <- list.dirs(input_root, recursive = FALSE, full.names = TRUE)
  study_dirs <- study_dirs[file.exists(file.path(study_dirs, "gps_events.rds")) &
                             file.exists(file.path(study_dirs, "deployment.rds"))]
  if (!length(study_dirs)) stop("No study directories with GPS and deployment RDS files in ", input_root)

  all_locations <- list(); deployment_audit <- list(); event_audit <- list()
  for (study_dir in study_dirs) {
    study_id <- sub("^study_", "", basename(study_dir))
    events <- readRDS(file.path(study_dir, "gps_events.rds"))
    deployments <- readRDS(file.path(study_dir, "deployment.rds"))

    deployments$deployment_id_chr <- if ("deployment_id" %in% names(deployments)) as.character(deployments$deployment_id) else NA_character_
    deployments$individual_id_chr <- if ("individual_id" %in% names(deployments)) as.character(deployments$individual_id) else NA_character_
    deployments$individual_local_identifier_chr <- as.character(col_or(deployments, "individual_local_identifier", NA_character_))
    deployments$taxon_canonical_name_chr <- trimws(as.character(col_or(deployments, "taxon_canonical_name", NA_character_)))
    deployments$verified_bobcat <- tolower(deployments$taxon_canonical_name_chr) == "lynx rufus"

    deployment_audit[[study_id]] <- data.frame(
      study_id = study_id, deployment_id = deployments$deployment_id_chr,
      individual_id = deployments$individual_id_chr,
      individual_local_identifier = deployments$individual_local_identifier_chr,
      taxon_canonical_name = deployments$taxon_canonical_name_chr,
      sex = as.character(col_or(deployments, "sex", NA_character_)),
      deploy_on_timestamp = as.character(col_or(deployments, "deploy_on_timestamp", NA_character_)),
      deploy_off_timestamp = as.character(col_or(deployments, "deploy_off_timestamp", NA_character_)),
      verified_bobcat = deployments$verified_bobcat,
      verification_method = "deployment taxon_canonical_name equals Lynx rufus",
      stringsAsFactors = FALSE)

    coordinates <- sf::st_coordinates(events[["geometry"]])
    if (nrow(coordinates) != nrow(events)) stop("Geometry row mismatch in study ", study_id)
    event_deployment <- if ("deployment_id" %in% names(events)) as.character(events$deployment_id) else rep(NA_character_, nrow(events))
    event_local_id <- as.character(col_or(events, "individual_local_identifier", NA_character_))
    dep_match <- match(event_deployment, deployments$deployment_id_chr)
    local_match <- match(event_local_id, deployments$individual_local_identifier_chr)
    chosen_match <- ifelse(!is.na(dep_match), dep_match, local_match)
    taxon <- deployments$taxon_canonical_name_chr[chosen_match]
    individual <- deployments$individual_local_identifier_chr[chosen_match]
    missing_individual <- is.na(individual) | individual == ""
    individual[missing_individual] <- event_local_id[missing_individual]
    sex <- as.character(col_or(deployments, "sex", NA_character_))[chosen_match]
    verified <- !is.na(chosen_match) & tolower(taxon) == "lynx rufus"

    visible <- as.logical(col_or(events, "visible", TRUE))
    source_marked <- logical_or_false(col_or(events, "manually_marked_outlier", FALSE)) |
      logical_or_false(col_or(events, "import_marked_outlier", FALSE))
    hdop <- suppressWarnings(as.numeric(as.character(col_or(events, "gps_hdop", NA_real_))))
    accuracy_fields <- c("location_error_numerical", "eobs_horizontal_accuracy_estimate")
    accuracy_values <- lapply(accuracy_fields, function(nm)
      suppressWarnings(as.numeric(as.character(col_or(events, nm, NA_real_)))))
    accuracy <- do.call(pmax, c(accuracy_values, list(na.rm = TRUE)))
    accuracy[!is.finite(accuracy)] <- NA_real_

    out <- data.frame(
      study_id = study_id,
      event_id = if ("event_id" %in% names(events)) as.character(events$event_id) else as.character(seq_len(nrow(events))),
      deployment_id = event_deployment, individual_id = individual,
      taxon_canonical_name = taxon, sex = sex,
      timestamp = as.POSIXct(events$timestamp, tz = "UTC"),
      longitude = coordinates[, 1], latitude = coordinates[, 2],
      verified_bobcat = verified, gps_hdop = hdop,
      reported_accuracy_m = accuracy, visible = visible,
      source_marked_outlier = source_marked, stringsAsFactors = FALSE)

    reason <- rep("", nrow(out))
    reason <- append_reason(reason, !out$verified_bobcat, "not_verified_lynx_rufus")
    reason <- append_reason(reason, is.na(out$individual_id) | out$individual_id == "", "unmatched_deployment")
    reason <- append_reason(reason, is.na(out$timestamp), "missing_timestamp")
    reason <- append_reason(reason, !is.finite(out$longitude) | !is.finite(out$latitude) |
      out$longitude < -180 | out$longitude > 180 | out$latitude < -90 | out$latitude > 90,
      "invalid_coordinate")
    reason <- append_reason(reason, !is.na(out$visible) & !out$visible, "not_visible")
    reason <- append_reason(reason, out$source_marked_outlier, "source_marked_outlier")
    reason <- append_reason(reason, is.finite(out$gps_hdop) &
      out$gps_hdop > config$qc[["max_hdop"]], "hdop_above_threshold")
    reason <- append_reason(reason, is.finite(out$reported_accuracy_m) &
      out$reported_accuracy_m > config$qc[["max_reported_accuracy_m"]],
      "reported_accuracy_above_threshold")
    out$location_qc_reason <- reason

    quality_score <- (out$location_qc_reason != "") * 1000 +
      ifelse(is.finite(out$reported_accuracy_m), out$reported_accuracy_m, 0) +
      ifelse(is.finite(out$gps_hdop), out$gps_hdop, 0)
    ord <- order(out$study_id, out$individual_id, out$timestamp,
                 quality_score, out$event_id, na.last = TRUE)
    out <- out[ord, ]
    duplicate_key <- paste(out$study_id, out$individual_id,
      format(out$timestamp, "%Y-%m-%dT%H:%M:%OS6", tz = "UTC"), sep = "|")
    out$duplicate_timestamp <- duplicated(duplicate_key)
    out$location_qc_reason <- append_reason(out$location_qc_reason,
      out$duplicate_timestamp, "duplicate_timestamp")
    out$accepted_location <- out$verified_bobcat & out$location_qc_reason == ""

    event_audit[[study_id]] <- data.frame(
      study_id = study_id, events_total = nrow(out),
      events_verified_bobcat = sum(out$verified_bobcat),
      events_accepted_initial_qc = sum(out$accepted_location),
      events_rejected = sum(!out$accepted_location),
      unmatched_deployment = sum(grepl("unmatched_deployment", out$location_qc_reason, fixed = TRUE)),
      duplicate_timestamps = sum(out$duplicate_timestamp),
      source_marked_outliers = sum(out$source_marked_outlier),
      invalid_coordinates = sum(grepl("invalid_coordinate", out$location_qc_reason, fixed = TRUE)),
      stringsAsFactors = FALSE)
    all_locations[[study_id]] <- out
  }

  locations <- do.call(rbind, all_locations); rownames(locations) <- NULL
  accepted <- locations[locations$accepted_location, ]
  accepted <- accepted[order(accepted$study_id, accepted$individual_id, accepted$timestamp), ]
  rownames(accepted) <- NULL

  write_csv_output(do.call(rbind, deployment_audit), "outputs/qc/species_audit.csv",
    "Deployment-level species verification and inclusion decision",
    "R/01_import_filter_qc.R adapted from Lynx_rufMove/03_cleanTracks.R",
    inputs = "data/raw_snapshot/*/deployment.rds")
  write_csv_output(do.call(rbind, event_audit), "outputs/qc/event_import_qc.csv",
    "Study-level event import, species matching, and initial location QC counts",
    "R/01_import_filter_qc.R", inputs = "gps_events.rds; deployment.rds")
  write_rds_output(locations, "data/processed/location_qc_records.rds",
    "All source GPS events with species and location-QC decisions",
    "R/01_import_filter_qc.R", inputs = "gps_events.rds; deployment.rds",
    notes = "Includes non-bobcat and rejected records for auditability")
  write_rds_output(accepted, "data/processed/bobcat_locations_initial_qc.rds",
    "Verified bobcat locations passing initial location-level QC",
    "R/01_import_filter_qc.R", inputs = "location_qc_records.rds")
  list(all = locations, accepted = accepted)
}

