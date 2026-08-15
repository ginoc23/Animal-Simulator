write_parameter_evidence_catalog <- function(movement,states,issa) {
  rows<-list();counter<-0L
  if(nrow(movement$population))for(i in seq_len(nrow(movement$population))){x<-movement$population[i,];counter<-counter+1L
    rows[[counter]]<-data.frame(parameter_family="movement_distribution",study_id=x$study_id,cadence=x$cadence,
      component=NA_character_,parameter=x$parameter,estimate=x$median,uncertainty_low=x$bootstrap_median_lcl,
      uncertainty_high=x$bootstrap_median_ucl,n_animals=x$n_animals,classification="empirical",
      simulator_role="calibration target or coarse decision-scale distribution",
      direct_50hz_parameter=FALSE,notes="Animal-level estimates summarized without pooling cadence",stringsAsFactors=FALSE)}
  if(nrow(movement$diel))for(i in seq_len(nrow(movement$diel))){x<-movement$diel[i,];counter<-counter+1L
    rows[[counter]]<-data.frame(parameter_family="diel_activity",study_id=x$study_id,cadence=x$cadence,
      component=paste0("solar_hour_",x$solar_hour),parameter="relative_activity",estimate=x$relative_activity_median,
      uncertainty_low=x$relative_activity_lcl,uncertainty_high=x$relative_activity_ucl,n_animals=x$animals,
      classification="derived",simulator_role="hour-specific behavioral activity multiplier",
      direct_50hz_parameter=FALSE,notes="Speed relative to each animal's cadence-specific mean",stringsAsFactors=FALSE)}
  if(nrow(movement$daily))for(i in seq_len(nrow(movement$daily))){x<-movement$daily[i,];counter<-counter+1L
    rows[[counter]]<-data.frame(parameter_family="daily_movement",study_id=x$study_id,cadence=x$cadence,
      component=NA_character_,parameter="median_daily_distance_m",estimate=x$daily_distance_median,
      uncertainty_low=x$daily_distance_lcl,uncertainty_high=x$daily_distance_ucl,n_animals=x$animals,
      classification="empirical",simulator_role="whole-track validation target",direct_50hz_parameter=FALSE,
      notes=paste("Coverage-supported days:",x$eligible_days),stringsAsFactors=FALSE)}
  if(nrow(states$population))for(i in seq_len(nrow(states$population))){x<-states$population[i,];counter<-counter+1L
    rows[[counter]]<-data.frame(parameter_family="coarse_state",study_id=x$study_id,cadence=x$cadence,
      component=x$coarse_state,parameter="median_speed_m_s",estimate=x$median_speed_m_s,
      uncertainty_low=x$speed_lcl,uncertainty_high=x$speed_ucl,n_animals=x$animals,
      classification="derived",simulator_role="coarse state calibration evidence",direct_50hz_parameter=FALSE,
      notes=x$interpretation,stringsAsFactors=FALSE)}
  if(nrow(issa$study))for(i in seq_len(nrow(issa$study))){x<-issa$study[i,];counter<-counter+1L
    role<-if(x$term%in%c("log_step_m","step_m_km","cos_turn"))"movement-kernel correction / persistence evidence" else "terrain route-choice evidence"
    rows[[counter]]<-data.frame(parameter_family="issa",study_id=x$study_id,cadence=x$cadence,
      component=NA_character_,parameter=x$term,estimate=x$estimate,uncertainty_low=x$conf_low,
      uncertainty_high=x$conf_high,n_animals=issa$status$animals[match(paste(x$study_id,x$cadence),paste(issa$status$study_id,issa$status$cadence))],
      classification="empirical",simulator_role=role,direct_50hz_parameter=FALSE,
      notes="Conditional-logistic coefficient; scaling is encoded in term name",stringsAsFactors=FALSE)}
  catalog<-do.call(rbind,rows);rownames(catalog)<-NULL
  catalog$support_status<-ifelse(catalog$n_animals>=5,"supported","exploratory_low_animal_count")
  state_rows<-which(catalog$parameter_family=="coarse_state")
  if(length(state_rows))for(i in state_rows){
    hit<-states$status[states$status$study_id==catalog$study_id[i]&states$status$cadence==catalog$cadence[i],]
    if(nrow(hit)&&!isTRUE(hit$converged[1]))catalog$support_status[i]<-"unsupported_nonconverged_state_model"
  }
  catalog$notes<-paste(catalog$notes,"Support:",catalog$support_status)
  write_csv_output(catalog,"outputs/estimation/simulator_parameter_evidence.csv",
    "Traceable evidence catalog for future bobcat simulator parameter adaptation",
    "R/08_estimation_provenance.R",classification="derived",
    inputs="movement; diel; daily; coarse-state; iSSA estimation outputs",
    notes="No entry is a direct 50 Hz locomotion parameter")
  invisible(catalog)
}

write_estimation_provenance <- function(seed) {
  source_files<-c("run_estimation.R",list.files("R",pattern="^(05|06|07|08).*\\.R$",full.names=TRUE),
                  "R/common.R","config/estimation_parameters.csv","config/terrain_sources.csv",
                  "data/processed/bobcat_steps.rds","outputs/tables/daily_movement_observed.csv")
  manifest<-data.frame(file=gsub("\\\\","/",source_files),bytes=file.info(source_files)$size,
    sha256=vapply(source_files,file_sha256,character(1)),stringsAsFactors=FALSE)
  write_csv_output(manifest,"outputs/provenance/estimation_input_manifest.csv",
    "Hashes of estimation code, configuration, and cleaned upstream inputs",
    "R/08_estimation_provenance.R",classification="derived",inputs="estimation source and upstream outputs")
  session_path<-"outputs/provenance/estimation_session_info.txt"
  capture.output(sessionInfo(),file=session_path)
  register_output(session_path,"R runtime and package record for parameter estimation",
    "R/08_estimation_provenance.R","derived","R runtime")
  registry<-do.call(rbind,output_registry)
  registry$generated_utc<-format(Sys.time(),tz="UTC",usetz=TRUE)
  registry$exists<-file.exists(registry$output_path)
  registry$bytes<-file.info(registry$output_path)$size
  registry$sha256<-vapply(registry$output_path,function(p)if(file.exists(p))file_sha256(p)else NA_character_,character(1))
  registry$estimation_seed<-seed
  registry$config_sha256<-file_sha256("config/estimation_parameters.csv")
  path<-"outputs/provenance/estimation_output_provenance.csv"
  self<-data.frame(output_path=path,description="Estimation output provenance table; self-hash omitted",
    source_analysis="R/08_estimation_provenance.R",classification="derived",inputs="estimation output registry",
    notes="A file cannot contain its own stable hash",generated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
    exists=TRUE,bytes=NA_real_,sha256=NA_character_,estimation_seed=seed,
    config_sha256=file_sha256("config/estimation_parameters.csv"),stringsAsFactors=FALSE)
  write.csv(rbind(registry,self),path,row.names=FALSE,na="")
}

