cadence_label <- function(seconds) {
  ifelse(seconds >= 0.5 & seconds <= 1.5, "1_s",
    ifelse(seconds >= 45 & seconds <= 75, "1_min",
      ifelse(seconds >= 270 & seconds <= 330, "5_min",
        ifelse(seconds >= 3240 & seconds <= 3960, "1_h",
          ifelse(seconds >= 9720 & seconds <= 11880, "3_h",
            ifelse(seconds >= 12960 & seconds <= 15840, "4_h",
              paste0(round(seconds), "_s")))))))
}

kappa_from_resultant <- function(r) {
  r <- pmin(pmax(r, 0), 0.999999)
  ifelse(r < 0.53, 2*r + r^3 + 5*r^5/6,
    ifelse(r < 0.85, -0.4 + 1.39*r + 0.43/(1-r),
      1/(r^3 - 4*r^2 + 3*r)))
}

animal_bootstrap <- function(x, replicates, seed) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(n_animals=0, mean=NA, median=NA, between_animal_sd=NA,
                            bootstrap_median_lcl=NA, bootstrap_median_ucl=NA))
  set.seed(seed)
  boot <- replicate(replicates, median(sample(x, length(x), replace=TRUE)))
  c(n_animals=length(x), mean=mean(x), median=median(x), between_animal_sd=sd(x),
    bootstrap_median_lcl=qvalue(boot,.025), bootstrap_median_ucl=qvalue(boot,.975))
}

estimate_movement_parameters <- function(steps, daily, config, seed) {
  valid <- steps[steps$valid_distribution_step, ]
  valid$cadence <- cadence_label(valid$dominant_interval_s)
  minimum_steps <- config[["minimum_steps_distribution"]]
  minimum_turns <- config[["minimum_turns_distribution"]]

  individual <- split_apply(valid, c("study_id","individual_id","cadence"), function(x) {
    positive <- x$distance_m[is.finite(x$distance_m) & x$distance_m > 0]
    speed_positive <- x$speed_m_s[is.finite(x$speed_m_s) & x$speed_m_s > 0]
    turn <- x$turn_angle_deg[is.finite(x$turn_angle_deg)] * pi/180
    step_mean <- mean(positive); step_var <- var(positive)
    gamma_shape <- if(is.finite(step_var) && step_var > 0) step_mean^2/step_var else NA_real_
    gamma_scale <- if(is.finite(step_var) && step_mean > 0) step_var/step_mean else NA_real_
    rbar <- if(length(turn)) sqrt(mean(cos(turn))^2 + mean(sin(turn))^2) else NA_real_
    mean_direction <- if(length(turn)) atan2(mean(sin(turn)),mean(cos(turn)))*180/pi else NA_real_
    data.frame(study_id=x$study_id[1],individual_id=x$individual_id[1],cadence=x$cadence[1],
      dominant_interval_s=x$dominant_interval_s[1],n_steps=nrow(x),n_positive_steps=length(positive),
      zero_step_proportion=mean(x$distance_m==0),step_median_m=qvalue(x$distance_m,.5),
      step_p25_m=qvalue(x$distance_m,.25),step_p75_m=qvalue(x$distance_m,.75),
      step_p95_m=qvalue(x$distance_m,.95),speed_median_m_s=qvalue(x$speed_m_s,.5),
      speed_p95_m_s=qvalue(x$speed_m_s,.95),gamma_shape_mom=gamma_shape,
      gamma_scale_m_mom=gamma_scale,lognormal_meanlog=if(length(positive))mean(log(positive))else NA_real_,
      lognormal_sdlog=if(length(positive)>1)sd(log(positive))else NA_real_,n_turns=length(turn),
      mean_turn_direction_deg=mean_direction,mean_cos_turn=if(length(turn))mean(cos(turn))else NA_real_,
      resultant_length=rbar,von_mises_kappa=if(is.finite(rbar))kappa_from_resultant(rbar)else NA_real_,
      median_abs_turn_deg=if(length(turn))qvalue(abs(turn*180/pi),.5)else NA_real_,
      supported_distribution=nrow(x)>=minimum_steps,supported_turning=length(turn)>=minimum_turns,
      stringsAsFactors=FALSE)
  })

  parameter_names <- c("zero_step_proportion","step_median_m","step_p95_m","speed_median_m_s",
    "speed_p95_m_s","gamma_shape_mom","gamma_scale_m_mom","lognormal_meanlog","lognormal_sdlog",
    "mean_cos_turn","resultant_length","von_mises_kappa","median_abs_turn_deg")
  summary_rows <- list(); counter <- 0L
  strata <- split(individual,interaction(individual$study_id,individual$cadence,drop=TRUE))
  for(s in names(strata)) for(parameter in parameter_names) {
    counter <- counter+1L; x<-strata[[s]]
    eligible <- if(parameter %in% c("mean_cos_turn","resultant_length","von_mises_kappa","median_abs_turn_deg"))
      x$supported_turning else x$supported_distribution
    stats <- animal_bootstrap(x[[parameter]][eligible],config[["bootstrap_replicates"]],seed+counter)
    summary_rows[[counter]] <- data.frame(study_id=x$study_id[1],cadence=x$cadence[1],
      parameter=parameter,t(stats),stringsAsFactors=FALSE,check.names=FALSE)
  }
  population <- do.call(rbind,summary_rows); rownames(population)<-NULL

  # Diel movement is calculated at the animal level and then animal-resampled.
  utc_hour <- as.numeric(format(valid$midpoint_utc,tz="UTC",format="%H"))+
    as.numeric(format(valid$midpoint_utc,tz="UTC",format="%M"))/60
  valid$solar_hour <- floor((utc_hour+((valid$from_longitude+valid$to_longitude)/2)/15)%%24)
  animal_overall <- aggregate(speed_m_s~study_id+individual_id+cadence,valid,mean)
  names(animal_overall)[4] <- "overall_speed_m_s"
  diel_animal <- aggregate(cbind(speed_m_s,distance_m)~study_id+individual_id+cadence+solar_hour,
                           valid,mean)
  names(diel_animal)[5:6] <- c("hour_mean_speed_m_s","hour_mean_step_m")
  diel_animal <- merge(diel_animal,animal_overall,by=c("study_id","individual_id","cadence"))
  diel_animal$relative_activity <- diel_animal$hour_mean_speed_m_s/diel_animal$overall_speed_m_s
  diel_rows<-list(); counter<-0L
  diel_split<-split(diel_animal,interaction(diel_animal$study_id,diel_animal$cadence,diel_animal$solar_hour,drop=TRUE))
  for(s in names(diel_split)){
    counter<-counter+1L;x<-diel_split[[s]]
    rel<-animal_bootstrap(x$relative_activity,config[["bootstrap_replicates"]],seed+10000L+counter)
    spd<-animal_bootstrap(x$hour_mean_speed_m_s,config[["bootstrap_replicates"]],seed+20000L+counter)
    diel_rows[[counter]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],solar_hour=x$solar_hour[1],
      animals=rel[["n_animals"]],relative_activity_median=rel[["median"]],
      relative_activity_lcl=rel[["bootstrap_median_lcl"]],relative_activity_ucl=rel[["bootstrap_median_ucl"]],
      speed_median_m_s=spd[["median"]],speed_lcl_m_s=spd[["bootstrap_median_lcl"]],
      speed_ucl_m_s=spd[["bootstrap_median_ucl"]],stringsAsFactors=FALSE)
  }
  diel_population<-do.call(rbind,diel_rows);rownames(diel_population)<-NULL

  # Only days satisfying the predeclared coverage rule inform daily parameters.
  daily$cadence<-cadence_label(daily$dominant_interval_s)
  eligible_daily<-daily[daily$full_day_eligible %in% TRUE,]
  daily_animal<-if(nrow(eligible_daily)) split_apply(eligible_daily,c("study_id","individual_id","cadence"),function(x)
    data.frame(study_id=x$study_id[1],individual_id=x$individual_id[1],cadence=x$cadence[1],
      eligible_days=nrow(x),median_daily_distance_m=median(x$observed_distance_m),
      p25_daily_distance_m=qvalue(x$observed_distance_m,.25),p75_daily_distance_m=qvalue(x$observed_distance_m,.75),
      median_daily_net_displacement_m=median(x$net_displacement_m),stringsAsFactors=FALSE)) else data.frame()
  daily_rows<-list();counter<-0L
  if(nrow(daily_animal)) for(s in names(split(daily_animal,interaction(daily_animal$study_id,daily_animal$cadence,drop=TRUE)))){
    counter<-counter+1L;x<-split(daily_animal,interaction(daily_animal$study_id,daily_animal$cadence,drop=TRUE))[[s]]
    dist_stats<-animal_bootstrap(x$median_daily_distance_m,config[["bootstrap_replicates"]],seed+30000L+counter)
    net_stats<-animal_bootstrap(x$median_daily_net_displacement_m,config[["bootstrap_replicates"]],seed+40000L+counter)
    daily_rows[[counter]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],animals=nrow(x),
      eligible_days=sum(x$eligible_days),daily_distance_median=dist_stats[["median"]],
      daily_distance_lcl=dist_stats[["bootstrap_median_lcl"]],daily_distance_ucl=dist_stats[["bootstrap_median_ucl"]],
      daily_net_displacement_median=net_stats[["median"]],daily_net_lcl=net_stats[["bootstrap_median_lcl"]],
      daily_net_ucl=net_stats[["bootstrap_median_ucl"]],stringsAsFactors=FALSE)
  }
  daily_population<-if(length(daily_rows))do.call(rbind,daily_rows)else data.frame()

  cadence_audit<-aggregate(individual_id~study_id+cadence+dominant_interval_s,individual,length)
  names(cadence_audit)[4]<-"animals"
  write_csv_output(cadence_audit,"outputs/estimation/cadence_strata.csv",
    "Observed dominant GPS interval strata retained for estimation","R/05_parameter_estimation.R",
    inputs="bobcat_steps.rds")
  write_csv_output(individual,"outputs/estimation/movement_parameters_by_animal.csv",
    "Animal-specific cadence-controlled empirical and fitted movement parameters","R/05_parameter_estimation.R",
    inputs="bobcat_steps.rds")
  write_csv_output(population,"outputs/estimation/movement_parameters_by_study_cadence.csv",
    "Study/cadence parameter summaries with animal-resampling uncertainty","R/05_parameter_estimation.R",
    inputs="movement_parameters_by_animal.csv; estimation_parameters.csv")
  write_csv_output(diel_animal,"outputs/estimation/diel_activity_by_animal.csv",
    "Animal-level solar-hour movement and relative activity","R/05_parameter_estimation.R",inputs="bobcat_steps.rds")
  write_csv_output(diel_population,"outputs/estimation/diel_activity_by_study_cadence.csv",
    "Study/cadence solar-hour activity with animal-resampling uncertainty","R/05_parameter_estimation.R",
    inputs="diel_activity_by_animal.csv")
  write_csv_output(daily_animal,"outputs/estimation/daily_movement_supported_by_animal.csv",
    "Animal daily movement using only coverage-eligible days","R/05_parameter_estimation.R",
    inputs="daily_movement_observed.csv")
  write_csv_output(daily_population,"outputs/estimation/daily_movement_supported_by_study_cadence.csv",
    "Study/cadence daily movement with animal-resampling uncertainty","R/05_parameter_estimation.R",
    inputs="daily_movement_supported_by_animal.csv")
  list(individual=individual,population=population,diel=diel_population,daily=daily_population)
}

