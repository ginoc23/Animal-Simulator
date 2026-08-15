destination_point <- function(lon,lat,bearing_deg,distance_m) {
  radius<-6371008.8;delta<-distance_m/radius;theta<-bearing_deg*pi/180
  phi1<-lat*pi/180;lambda1<-lon*pi/180
  phi2<-asin(sin(phi1)*cos(delta)+cos(phi1)*sin(delta)*cos(theta))
  lambda2<-lambda1+atan2(sin(theta)*sin(delta)*cos(phi1),cos(delta)-sin(phi1)*sin(phi2))
  data.frame(longitude=((lambda2*180/pi+540)%%360)-180,latitude=phi2*180/pi)
}

fit_clogit_safe <- function(data,clustered=TRUE) {
  candidates<-c("log_step_m","step_m_km","cos_turn","elevation_100m","slope_10deg",
                "ruggedness_10m","northness","eastness")
  usable<-candidates[vapply(data[candidates],function(x)sd(x,na.rm=TRUE)>1e-8,logical(1))]
  if(!length(usable))return(list(model=NULL,error="no varying predictors",terms=character()))
  rhs<-paste(usable,collapse=" + ")
  formula<-as.formula(paste("used ~",rhs,"+ survival::strata(stratum_id)"))
  result<-tryCatch({
    if(clustered && length(unique(data$individual_id))>1)
      survival::clogit(formula,data=data,method="efron",cluster=data$individual_id,robust=TRUE)
    else survival::clogit(formula,data=data,method="efron")
  },error=function(e)e)
  if(inherits(result,"error"))list(model=NULL,error=conditionMessage(result),terms=usable)
  else list(model=result,error="",terms=usable)
}

coefficient_table <- function(model,study_id,cadence,level,individual_id=NA_character_) {
  if(is.null(model))return(data.frame())
  estimates<-coef(model);se<-sqrt(diag(vcov(model)))
  keep<-!grepl("cluster\\(",names(estimates))
  data.frame(study_id=study_id,cadence=cadence,level=level,individual_id=individual_id,
    term=names(estimates)[keep],estimate=as.numeric(estimates[keep]),std_error=as.numeric(se[keep]),
    conf_low=as.numeric(estimates[keep]-1.96*se[keep]),conf_high=as.numeric(estimates[keep]+1.96*se[keep]),
    odds_ratio=exp(as.numeric(estimates[keep])),stringsAsFactors=FALSE)
}

fit_clean_bobcat_issa <- function(steps,config,seed) {
  if(!requireNamespace("terra",quietly=TRUE)||!requireNamespace("survival",quietly=TRUE)||
     !requireNamespace("circular",quietly=TRUE))stop("iSSA requires terra, survival, and circular")
  suppressPackageStartupMessages(library(survival))
  terrain<-read.csv("config/terrain_sources.csv",check.names=FALSE)
  terrain$study_id<-as.character(terrain$study_id)
  raster_paths<-unique(unlist(terrain[c("elevation","slope","aspect","ruggedness")]))
  missing<-raster_paths[!file.exists(raster_paths)]
  if(length(missing))stop("Missing configured terrain rasters: ",paste(missing,collapse=", "))

  steps$cadence<-cadence_label(steps$dominant_interval_s)
  eligible<-steps[steps$valid_distribution_step & is.finite(steps$turn_angle_deg) &
    is.finite(steps$distance_m) & steps$distance_m>0 &
    steps$dominant_interval_s>=config[["issa_min_interval_s"]],]
  eligible$row_id<-seq_len(nrow(eligible))
  groups<-split(eligible,interaction(eligible$study_id,eligible$individual_id,eligible$cadence,drop=TRUE))
  candidate_rows<-list();kernel_rows<-list();audit_rows<-list();counter<-0L
  for(name in names(groups)){
    x_all<-groups[[name]]
    if(nrow(x_all)<config[["issa_min_used_per_animal"]])next
    positive<-x_all$distance_m[x_all$distance_m>0];m<-mean(positive);v<-var(positive)
    shape<-m^2/v;scale<-v/m
    angle<-x_all$turn_angle_deg*pi/180;rbar<-sqrt(mean(cos(angle))^2+mean(sin(angle))^2)
    kappa<-kappa_from_resultant(rbar);mu<-atan2(mean(sin(angle)),mean(cos(angle)))
    if(!is.finite(shape)||!is.finite(scale)||shape<=0||scale<=0)next
    set.seed(seed+counter)
    selected<-if(nrow(x_all)>config[["issa_max_used_per_animal"]])
      sort(sample(seq_len(nrow(x_all)),config[["issa_max_used_per_animal"]])) else seq_len(nrow(x_all))
    x<-x_all[selected,];n_available<-as.integer(config[["issa_available_per_used"]]);n_controls<-nrow(x)*n_available
    stratum<-paste(x$study_id,x$cadence,x$individual_id,x$row_id,sep="|")
    previous_bearing<-(x$bearing_deg-x$turn_angle_deg+360)%%360
    used<-data.frame(study_id=x$study_id,individual_id=x$individual_id,cadence=x$cadence,
      stratum_id=stratum,used=1L,from_longitude=x$from_longitude,from_latitude=x$from_latitude,
      endpoint_longitude=x$to_longitude,endpoint_latitude=x$to_latitude,step_length_m=x$distance_m,
      turn_angle_deg=x$turn_angle_deg,stringsAsFactors=FALSE)
    control_turn_rad<-as.numeric(circular::rvonmises(n_controls,circular::circular(mu),kappa))
    control_turn_deg<-control_turn_rad*180/pi
    control_step<-rgamma(n_controls,shape=shape,scale=scale)
    control_bearing<-(rep(previous_bearing,each=n_available)+control_turn_deg+360)%%360
    endpoints<-destination_point(rep(x$from_longitude,each=n_available),rep(x$from_latitude,each=n_available),
                                 control_bearing,control_step)
    controls<-data.frame(study_id=rep(x$study_id,each=n_available),individual_id=rep(x$individual_id,each=n_available),
      cadence=rep(x$cadence,each=n_available),stratum_id=rep(stratum,each=n_available),used=0L,
      from_longitude=rep(x$from_longitude,each=n_available),from_latitude=rep(x$from_latitude,each=n_available),
      endpoint_longitude=endpoints$longitude,endpoint_latitude=endpoints$latitude,
      step_length_m=control_step,turn_angle_deg=control_turn_deg,stringsAsFactors=FALSE)
    counter<-counter+1L;candidate_rows[[counter]]<-rbind(used,controls)
    kernel_rows[[counter]]<-data.frame(study_id=x$study_id[1],individual_id=x$individual_id[1],cadence=x$cadence[1],
      empirical_steps=nrow(x_all),sampled_used_steps=nrow(x),gamma_shape=shape,gamma_scale_m=scale,
      turn_mean_direction_deg=mu*180/pi,resultant_length=rbar,von_mises_kappa=kappa,stringsAsFactors=FALSE)
    audit_rows[[counter]]<-data.frame(study_id=x$study_id[1],individual_id=x$individual_id[1],cadence=x$cadence[1],
      eligible_used=nrow(x_all),sampled_used=nrow(x),sampling_fraction=nrow(x)/nrow(x_all),available_per_used=n_available,
      stringsAsFactors=FALSE)
  }
  if(!length(candidate_rows))stop("No animals met cleaned iSSA inclusion criteria")
  candidates<-do.call(rbind,candidate_rows);rownames(candidates)<-NULL
  kernels<-do.call(rbind,kernel_rows);audit<-do.call(rbind,audit_rows)
  candidates$log_step_m<-log(candidates$step_length_m)
  candidates$step_m_km<-candidates$step_length_m/1000
  candidates$cos_turn<-cos(candidates$turn_angle_deg*pi/180)

  extracted_rows<-list();terrain_qc<-list();ec<-0L
  for(study in unique(candidates$study_id)){
    ec<-ec+1L;idx<-which(candidates$study_id==study);cfg<-terrain[terrain$study_id==as.character(study),]
    paths<-c(cfg$elevation,cfg$slope,cfg$aspect,cfg$ruggedness)
    value_names<-c("elevation_m","slope_degrees","aspect_degrees","terrain_ruggedness")
    source_points<-terra::vect(candidates[idx,c("endpoint_longitude","endpoint_latitude")],
                        geom=c("endpoint_longitude","endpoint_latitude"),crs="EPSG:4326")
    extracted<-lapply(paths,function(path){
      raster<-terra::rast(path)
      projected_points<-terra::project(source_points,terra::crs(raster))
      terra::extract(raster,projected_points,ID=FALSE)[[1]]
    })
    values<-as.data.frame(extracted);names(values)<-value_names
    part<-cbind(candidates[idx,],values);extracted_rows[[ec]]<-part
    terrain_qc[[ec]]<-data.frame(study_id=study,candidates=nrow(part),
      complete_terrain=sum(complete.cases(values)),missing_terrain=sum(!complete.cases(values)),
      resolution_m=cfg$resolution_m,stringsAsFactors=FALSE)
  }
  model_data<-do.call(rbind,extracted_rows);rownames(model_data)<-NULL
  model_data$elevation_100m<-model_data$elevation_m/100
  model_data$slope_10deg<-model_data$slope_degrees/10
  model_data$ruggedness_10m<-model_data$terrain_ruggedness/10
  model_data$northness<-cos(model_data$aspect_degrees*pi/180)
  model_data$eastness<-sin(model_data$aspect_degrees*pi/180)
  required<-c("log_step_m","step_m_km","cos_turn","elevation_100m","slope_10deg","ruggedness_10m","northness","eastness")
  model_data<-model_data[complete.cases(model_data[,required]),]
  model_data$controls_complete<-ave(model_data$used==0,model_data$stratum_id,FUN=sum)
  model_data$used_complete<-ave(model_data$used,model_data$stratum_id,FUN=sum)
  model_data<-model_data[model_data$controls_complete>=config[["issa_min_controls_per_stratum"]]&model_data$used_complete==1,]

  study_models<-list();study_coefs<-list();individual_coefs<-list();status_rows<-list();sc<-0L;ic<-0L
  strata<-split(model_data,interaction(model_data$study_id,model_data$cadence,drop=TRUE))
  for(name in names(strata)){
    x<-strata[[name]];sc<-sc+1L;fit<-fit_clogit_safe(x,clustered=TRUE)
    status_rows[[sc]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],rows=nrow(x),
      used_strata=length(unique(x$stratum_id[x$used==1])),animals=length(unique(x$individual_id)),
      converged=!is.null(fit$model),error=fit$error,terms=paste(fit$terms,collapse=";"),stringsAsFactors=FALSE)
    if(!is.null(fit$model)){
      study_models[[name]]<-fit$model
      study_coefs[[name]]<-coefficient_table(fit$model,x$study_id[1],x$cadence[1],"study_cadence")
    }
    for(animal in unique(x$individual_id)){
      y<-x[x$individual_id==animal,]
      if(length(unique(y$stratum_id[y$used==1]))<config[["issa_min_used_per_animal"]])next
      afit<-fit_clogit_safe(y,clustered=FALSE)
      if(!is.null(afit$model)){ic<-ic+1L;individual_coefs[[ic]]<-coefficient_table(afit$model,y$study_id[1],y$cadence[1],"animal",animal)}
    }
  }
  status<-do.call(rbind,status_rows)
  study_coef<-if(length(study_coefs))do.call(rbind,study_coefs)else data.frame()
  animal_coef<-if(length(individual_coefs))do.call(rbind,individual_coefs)else data.frame()
  between<-if(nrow(animal_coef))split_apply(animal_coef,c("study_id","cadence","term"),function(x){
    b<-animal_bootstrap(x$estimate,1000,seed+50000L+sum(utf8ToInt(paste(x$study_id[1],x$cadence[1],x$term[1]))))
    data.frame(study_id=x$study_id[1],cadence=x$cadence[1],term=x$term[1],animals=nrow(x),
      animal_estimate_median=b[["median"]],between_animal_sd=b[["between_animal_sd"]],
      bootstrap_median_lcl=b[["bootstrap_median_lcl"]],bootstrap_median_ucl=b[["bootstrap_median_ucl"]],stringsAsFactors=FALSE)
  })else data.frame()

  raster_manifest<-data.frame(path=raster_paths,bytes=file.info(raster_paths)$size,
    sha256=vapply(raster_paths,file_sha256,character(1)),resolution_m=90,
    role=rep(c("elevation","slope","aspect","ruggedness"),each=nrow(terrain)),stringsAsFactors=FALSE)
  write_csv_output(kernels,"outputs/estimation/issa_proposal_kernels_by_animal.csv","Cleaned empirical proposal kernels for available steps",
    "R/07_clean_issa.R",inputs="bobcat_steps.rds")
  write_csv_output(audit,"outputs/estimation/issa_sampling_audit.csv","Per-animal reproducible iSSA subsampling audit",
    "R/07_clean_issa.R",classification="derived",inputs="bobcat_steps.rds; estimation_parameters.csv")
  write_csv_output(do.call(rbind,terrain_qc),"outputs/estimation/issa_terrain_qc.csv","Terrain extraction completeness by study",
    "R/07_clean_issa.R",classification="derived",inputs="terrain_sources.csv")
  write_csv_output(raster_manifest,"outputs/provenance/terrain_raster_manifest.csv","Terrain source paths and SHA-256 hashes",
    "R/07_clean_issa.R",classification="empirical",inputs="terrain_sources.csv")
  write_rds_output(model_data,"data/processed/clean_bobcat_issa_data.rds","Cleaned matched used/available terrain iSSA data",
    "R/07_clean_issa.R",classification="derived",inputs="bobcat_steps.rds; terrain rasters; estimation_parameters.csv")
  write_csv_output(status,"outputs/estimation/issa_model_status.csv","Stratified cleaned iSSA fit status",
    "R/07_clean_issa.R",classification="derived",inputs="clean_bobcat_issa_data.rds")
  write_csv_output(study_coef,"outputs/estimation/issa_coefficients_by_study_cadence.csv","Study/cadence iSSA coefficients with clustered uncertainty",
    "R/07_clean_issa.R",inputs="clean_bobcat_issa_data.rds")
  write_csv_output(animal_coef,"outputs/estimation/issa_coefficients_by_animal.csv","Animal-specific iSSA coefficients and uncertainty",
    "R/07_clean_issa.R",inputs="clean_bobcat_issa_data.rds")
  write_csv_output(between,"outputs/estimation/issa_between_animal_variation.csv","Between-animal iSSA coefficient variation and bootstrap intervals",
    "R/07_clean_issa.R",inputs="issa_coefficients_by_animal.csv")
  write_rds_output(study_models,"outputs/models/issa_models_by_study_cadence.rds","Stratified clustered conditional-logistic iSSA models",
    "R/07_clean_issa.R",classification="empirical",inputs="clean_bobcat_issa_data.rds")
  list(status=status,study=study_coef,animal=animal_coef,between=between,kernels=kernels)
}

