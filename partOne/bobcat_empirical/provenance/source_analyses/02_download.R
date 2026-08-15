###############################################################
#
# Comparative Movement Ecology Pipeline (CMEP)
#
# Script:
#   02_download_movebank_data.R
#
# Purpose:
#   Download raw bobcat telemetry data from Movebank based on
#   the study catalog created in Script 01.
#
# Outputs:
#
# data/raw/<study_id>/
#   - gps_events.rds
#   - deployment.rds
#   - study_metadata.rds
#
# logs/
#   - download_log.csv
#
###############################################################

rm(list = ls())
cat("\014")

start_time <- Sys.time()

###############################################################
# Packages
###############################################################

required_packages <- c(
  "move2",
  "dplyr",
  "readr",
  "tibble",
  "janitor",
  "purrr",
  "stringr",
  "glue"
)

invisible(lapply(required_packages, library, character.only = TRUE))

###############################################################
# INPUT: Study Catalog
###############################################################

catalog_path <- "data/metadata/bobcat_study_catalog.csv"

if (!file.exists(catalog_path)) {
  stop("Study catalog not found. Run Script 01 first.")
}

study_catalog <- read_csv(catalog_path, show_col_types = FALSE)

# move2 requires numeric study IDs; character IDs fail with
# "study_id currently does not match any study"
study_catalog <- study_catalog |>
  mutate(id = as.numeric(id))
###############################################################
# Create output directories
###############################################################

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

###############################################################
# Initialize Download Log
###############################################################

download_log <- tibble(
  study_id = character(),
  study_name = character(),
  status = character(),
  n_records = integer(),
  n_individuals = integer(),
  start_date = as.Date(character()),
  end_date = as.Date(character()),
  error_message = character()
)

tryCatch(
  movebank_handle(),
  error = function(e) {
    stop(
      "Movebank credentials not found. Run 01_Discover.R first ",
      "(or call movebank_store_credentials() once to save them in keyring).",
      call. = FALSE
    )
  }
)

movebank_download_with_license <- function(fn, study_id, ...) {
  args <- list(study_id = study_id, ...)
  tryCatch(
    do.call(fn, args),
    error = function(e) {
      msg <- conditionMessage(e)
      if (!grepl("license-md5", msg, fixed = TRUE)) {
        stop(e)
      }
      license_md5 <- sub(".*'license-md5'='([^']+)'.*", "\\1", msg)
      args[["license-md5"]] <- license_md5
      do.call(fn, args)
    }
  )
}

###############################################################
# Filter studies to download
###############################################################

studies_to_download <- study_catalog %>%
  filter(is.na(selected) | selected == TRUE)

# If none selected, default to downloadable studies only
if (nrow(studies_to_download) == 0) {
  if ("i_have_download_access" %in% names(study_catalog)) {
    studies_to_download <- study_catalog %>%
      filter(i_have_download_access == TRUE)
    cat(
      "No studies marked selected=TRUE. Downloading",
      nrow(studies_to_download),
      "studies with download access.\n"
    )
  } else {
    studies_to_download <- study_catalog
  }
}

###############################################################
# LOOP OVER STUDIES
###############################################################

for (i in seq_len(nrow(studies_to_download))) {
  
  study_id <- studies_to_download$id[i]
  study_name <- studies_to_download$name[i]
  
  cat("\n=====================================\n")
  cat("Downloading study:", study_name, "\n")
  cat("ID:", study_id, "\n")
  cat("=====================================\n")
  
  out_dir <- file.path("data/raw", paste0("study_", study_id))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  result <- tryCatch({
    
    ###########################################################
    # Deployment data
    ###########################################################
    
    deployment <- movebank_download_with_license(
      movebank_download_deployment,
      study_id = study_id
    )
    
    ###########################################################
    # Event (tracking) data
    ###########################################################
    
    events <- movebank_download_with_license(
      movebank_download_study,
      study_id = study_id,
      sensor_type_id = "gps"
    )
    
    ###########################################################
    # Convert to data frames (robust storage format)
    ###########################################################
    
    deployment_df <- as.data.frame(deployment)
    events_df <- as.data.frame(events)
    
    ###########################################################
    # Basic summaries
    ###########################################################
    
    n_records <- nrow(events_df)
    
    n_individuals <- length(unique(events_df$individual_id))
    
    start_date <- min(events_df$timestamp, na.rm = TRUE)
    end_date <- max(events_df$timestamp, na.rm = TRUE)
    
    ###########################################################
    # Save raw outputs
    ###########################################################
    
    saveRDS(deployment_df,
            file.path(out_dir, "deployment.rds"))
    
    saveRDS(events_df,
            file.path(out_dir, "gps_events.rds"))
    
    saveRDS(
      list(
        study_id = study_id,
        study_name = study_name,
        download_time = Sys.time()
      ),
      file.path(out_dir, "study_metadata.rds")
    )
    
    ###########################################################
    # Return success
    ###########################################################
    
    list(
      status = "success",
      n_records = n_records,
      n_individuals = n_individuals,
      start_date = start_date,
      end_date = end_date,
      error_message = NA_character_
    )
    
  }, error = function(e) {
    
    list(
      status = "failed",
      n_records = NA_integer_,
      n_individuals = NA_integer_,
      start_date = NA,
      end_date = NA,
      error_message = e$message
    )
    
  })
  
  ###########################################################
  # Append to log
  ###########################################################
  
  download_log <- bind_rows(
    download_log,
    tibble(
      study_id = as.character(study_id),
      study_name = study_name,
      status = result$status,
      n_records = result$n_records,
      n_individuals = result$n_individuals,
      start_date = result$start_date,
      end_date = result$end_date,
      error_message = result$error_message
    )
  )
  
  cat("\nStatus:", result$status, "\n")
  
  if (!is.na(result$n_records)) {
    cat("Records:", result$n_records, "\n")
  }
  
}

###############################################################
# SAVE LOG
###############################################################

write_csv(
  download_log,
  "logs/download_log.csv"
)

###############################################################
# SUMMARY
###############################################################

cat("\n=====================================\n")
cat("DOWNLOAD COMPLETE\n")
cat("=====================================\n\n")

cat("Studies processed:", nrow(download_log), "\n")
cat("Successful:", sum(download_log$status == "success"), "\n")
cat("Failed:", sum(download_log$status == "failed"), "\n")

cat("\nLog saved to logs/download_log.csv\n")

###############################################################
# RUNTIME
###############################################################

runtime <- round(difftime(Sys.time(), start_time, units = "secs"), 2)

cat("\nRuntime:", runtime, "seconds\n")