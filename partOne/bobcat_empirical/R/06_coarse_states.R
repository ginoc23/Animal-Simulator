emission_density <- function(z, means, variances) {
  k <- nrow(means); out <- matrix(1,nrow(z),k)
  for(j in seq_len(k)) for(d in seq_len(ncol(z)))
    out[,j] <- out[,j] * dnorm(z[,d],means[j,d],sqrt(variances[j,d]))
  pmax(out,1e-300)
}

forward_backward_sequences <- function(z, sequence_id, pi0, transition, means, variances) {
  k<-length(pi0); gamma<-matrix(0,nrow(z),k); xi_total<-matrix(0,k,k); loglik<-0
  for(seq_name in unique(sequence_id)){
    idx<-which(sequence_id==seq_name); obs<-z[idx,,drop=FALSE]; b<-emission_density(obs,means,variances)
    n<-nrow(obs); alpha<-matrix(0,n,k); scales<-numeric(n)
    alpha[1,]<-pi0*b[1,];scales[1]<-sum(alpha[1,]);alpha[1,]<-alpha[1,]/scales[1]
    if(n>1)for(t in 2:n){alpha[t,]<-(alpha[t-1,]%*%transition)*b[t,];scales[t]<-sum(alpha[t,]);alpha[t,]<-alpha[t,]/scales[t]}
    beta<-matrix(1,n,k)
    if(n>1)for(t in (n-1):1)beta[t,]<-(transition%*%(b[t+1,]*beta[t+1,]))/scales[t+1]
    g<-alpha*beta;g<-g/rowSums(g);gamma[idx,]<-g
    if(n>1)for(t in 1:(n-1)){
      numer<-transition*tcrossprod(as.numeric(alpha[t,]),as.numeric(b[t+1,]*beta[t+1,]));xi_total<-xi_total+numer/sum(numer)
    }
    loglik<-loglik+sum(log(scales))
  }
  list(gamma=gamma,xi=xi_total,loglik=loglik)
}

fit_gaussian_hmm <- function(z, sequence_id, k, max_iterations, tolerance) {
  speed_order<-order(z[,1]);groups<-cut(seq_along(speed_order),breaks=k,labels=FALSE)
  membership<-integer(nrow(z));membership[speed_order]<-groups
  means<-do.call(rbind,lapply(seq_len(k),function(j)colMeans(z[membership==j,,drop=FALSE])))
  base_var<-apply(z,2,var);variances<-matrix(rep(pmax(base_var,.05),each=k),k,ncol(z))
  transition<-matrix((1-.85)/(k-1),k,k);diag(transition)<-.85;pi0<-rep(1/k,k)
  previous<- -Inf;converged<-FALSE
  for(iter in seq_len(max_iterations)){
    fb<-forward_backward_sequences(z,sequence_id,pi0,transition,means,variances)
    gamma<-fb$gamma;weights<-colSums(gamma)
    pi0<-colMeans(gamma[!duplicated(sequence_id),,drop=FALSE]);pi0<-pi0/sum(pi0)
    transition<-fb$xi/rowSums(fb$xi);transition[!is.finite(transition)]<-1/k
    for(j in seq_len(k)){
      means[j,]<-colSums(z*gamma[,j])/weights[j]
      centered<-sweep(z,2,means[j,],"-")
      variances[j,]<-pmax(colSums(centered^2*gamma[,j])/weights[j],.01)
    }
    if(is.finite(previous) && abs(fb$loglik-previous)/(abs(previous)+1)<tolerance){converged<-TRUE;break}
    previous<-fb$loglik
  }
  fb<-forward_backward_sequences(z,sequence_id,pi0,transition,means,variances)
  list(pi=pi0,transition=transition,means=means,variances=variances,
       posterior=fb$gamma,loglik=fb$loglik,iterations=iter,converged=converged)
}

estimate_coarse_states <- function(steps, config, seed) {
  steps<-steps[order(steps$study_id,steps$individual_id,steps$from_timestamp),]
  steps$cadence<-cadence_label(steps$dominant_interval_s)
  usable<-steps$valid_distribution_step & is.finite(steps$turn_angle_deg) & is.finite(steps$speed_m_s)
  state_input<-steps[usable,]
  prior_key<-paste(head(steps$study_id,-1),head(steps$individual_id,-1),head(steps$to_event_id,-1),sep="|")
  current_key<-paste(tail(steps$study_id,-1),tail(steps$individual_id,-1),tail(steps$from_event_id,-1),sep="|")
  contiguous<-c(FALSE,current_key==prior_key)
  steps$sequence_start<-!contiguous | !c(FALSE,head(usable,-1)) | !usable
  state_input$sequence_id<-cumsum(steps$sequence_start)[usable]

  strata<-split(state_input,interaction(state_input$study_id,state_input$cadence,drop=TRUE))
  models<-list();assignments<-list();status_rows<-list();state_counter<-0L
  for(stratum_name in names(strata)){
    x<-strata[[stratum_name]]
    if(nrow(x)<config[["minimum_state_observations"]]){
      state_counter<-state_counter+1L
      status_rows[[state_counter]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],observations=nrow(x),
        animals=length(unique(x$individual_id)),states=NA,converged=FALSE,status="insufficient_observations",stringsAsFactors=FALSE)
      next
    }
    k<-if(median(x$dominant_interval_s)<=300)config[["short_cadence_state_count"]] else config[["long_cadence_state_count"]]
    z_raw<-cbind(log_speed=log(x$speed_m_s+0.001),cos_turn=cos(x$turn_angle_deg*pi/180))
    center<-colMeans(z_raw);scale<-apply(z_raw,2,sd);scale[!is.finite(scale)|scale==0]<-1
    z<-sweep(sweep(z_raw,2,center,"-"),2,scale,"/")
    set.seed(seed+state_counter)
    max_training<-as.integer(config[["hmm_max_training_observations"]])
    train_idx<-seq_len(nrow(x))
    if(nrow(x)>max_training){
      animal_groups<-split(seq_len(nrow(x)),x$individual_id)
      quota<-max(100L,floor(max_training/length(animal_groups)))
      train_idx<-sort(unlist(lapply(animal_groups,function(idx){
        if(length(idx)<=quota)return(idx)
        start<-sample.int(length(idx)-quota+1L,1L)
        idx[start:(start+quota-1L)]
      })))
    }
    training_sequence<-cumsum(c(TRUE,diff(train_idx)!=1|diff(x$sequence_id[train_idx])!=0))
    model<-fit_gaussian_hmm(z[train_idx,,drop=FALSE],training_sequence,k,
      config[["hmm_max_iterations"]],config[["hmm_convergence_tolerance"]])
    full_fb<-forward_backward_sequences(z,x$sequence_id,model$pi,model$transition,model$means,model$variances)
    model$posterior<-full_fb$gamma
    model$full_loglik<-full_fb$loglik
    model$training_observations<-length(train_idx)
    raw_speed_means<-exp(model$means[,1]*scale[1]+center[1])-0.001
    order_state<-order(raw_speed_means)
    labels<-if(k==2)c("low_activity","high_movement") else c("low_activity","intermediate_movement","high_movement")
    state_map<-setNames(labels,order_state)
    decoded<-max.col(model$posterior,ties.method="first")
    x$coarse_state<-unname(state_map[as.character(decoded)])
    x$state_probability<-apply(model$posterior,1,max)
    x$model_states<-k
    assignments[[stratum_name]]<-x
    model$center<-center;model$scale<-scale;model$state_map<-state_map
    models[[stratum_name]]<-model
    state_counter<-state_counter+1L
    status_rows[[state_counter]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],observations=nrow(x),
      animals=length(unique(x$individual_id)),states=k,converged=model$converged,status=ifelse(model$converged,"fit","fit_nonconverged"),training_observations=model$training_observations,log_likelihood=model$full_loglik,
      iterations=model$iterations,stringsAsFactors=FALSE)
  }
  assigned<-if(length(assignments))do.call(rbind,assignments)else data.frame()
  status<-do.call(rbind,status_rows);rownames(status)<-NULL

  state_animal<-if(nrow(assigned))split_apply(assigned,c("study_id","cadence","individual_id","coarse_state"),function(x)
    data.frame(study_id=x$study_id[1],cadence=x$cadence[1],individual_id=x$individual_id[1],coarse_state=x$coarse_state[1],
      observations=nrow(x),median_speed_m_s=median(x$speed_m_s),p95_speed_m_s=qvalue(x$speed_m_s,.95),
      median_step_m=median(x$distance_m),mean_cos_turn=mean(cos(x$turn_angle_deg*pi/180)),
      median_abs_turn_deg=median(abs(x$turn_angle_deg)),mean_assignment_probability=mean(x$state_probability),
      occupancy_proportion=nrow(x)/sum(assigned$study_id==x$study_id[1]&assigned$cadence==x$cadence[1]&assigned$individual_id==x$individual_id[1]),
      stringsAsFactors=FALSE))else data.frame()
  state_pop_rows<-list();counter<-0L
  if(nrow(state_animal))for(s in names(split(state_animal,interaction(state_animal$study_id,state_animal$cadence,state_animal$coarse_state,drop=TRUE)))){
    counter<-counter+1L;x<-split(state_animal,interaction(state_animal$study_id,state_animal$cadence,state_animal$coarse_state,drop=TRUE))[[s]]
    spd<-animal_bootstrap(x$median_speed_m_s,config[["bootstrap_replicates"]],seed+10000L+counter)
    per<-animal_bootstrap(x$mean_cos_turn,config[["bootstrap_replicates"]],seed+20000L+counter)
    occ<-animal_bootstrap(x$occupancy_proportion,config[["bootstrap_replicates"]],seed+30000L+counter)
    state_pop_rows[[counter]]<-data.frame(study_id=x$study_id[1],cadence=x$cadence[1],coarse_state=x$coarse_state[1],
      animals=nrow(x),median_speed_m_s=spd[["median"]],speed_lcl=spd[["bootstrap_median_lcl"]],speed_ucl=spd[["bootstrap_median_ucl"]],
      mean_cos_turn_median=per[["median"]],persistence_lcl=per[["bootstrap_median_lcl"]],persistence_ucl=per[["bootstrap_median_ucl"]],
      occupancy_median=occ[["median"]],occupancy_lcl=occ[["bootstrap_median_lcl"]],occupancy_ucl=occ[["bootstrap_median_ucl"]],
      interpretation="telemetry-scale latent state; not a direct 50 Hz locomotion state",stringsAsFactors=FALSE)
  }
  state_population<-if(length(state_pop_rows))do.call(rbind,state_pop_rows)else data.frame()

  transition_rows<-list();duration_rows<-list();tc<-0L;dc<-0L
  if(nrow(assigned))for(key in unique(paste(assigned$study_id,assigned$cadence,assigned$individual_id,sep="|"))){
    ids<-strsplit(key,"|",fixed=TRUE)[[1]];x<-assigned[assigned$study_id==ids[1]&assigned$cadence==ids[2]&assigned$individual_id==ids[3],]
    x<-x[order(x$from_timestamp),];same_seq<-c(FALSE,diff(x$sequence_id)==0)
    if(nrow(x)>1)for(i in 2:nrow(x))if(same_seq[i]){
      tc<-tc+1L;transition_rows[[tc]]<-data.frame(study_id=ids[1],cadence=ids[2],individual_id=ids[3],
        from_state=x$coarse_state[i-1],to_state=x$coarse_state[i],stringsAsFactors=FALSE)
    }
    run_group<-cumsum(c(TRUE,diff(x$sequence_id)!=0|x$coarse_state[-1]!=x$coarse_state[-nrow(x)]))
    for(g in unique(run_group)){y<-x[run_group==g,];dc<-dc+1L;duration_rows[[dc]]<-data.frame(study_id=ids[1],cadence=ids[2],individual_id=ids[3],
      coarse_state=y$coarse_state[1],observations=nrow(y),duration_s=nrow(y)*median(y$dominant_interval_s),stringsAsFactors=FALSE)}
  }
  transitions<-if(length(transition_rows))do.call(rbind,transition_rows)else data.frame()
  transition_summary<-if(nrow(transitions)){
    counts<-aggregate(individual_id~study_id+cadence+from_state+to_state,transitions,length);names(counts)[5]<-"count"
    totals<-aggregate(count~study_id+cadence+from_state,counts,sum);names(totals)[4]<-"from_total"
    counts<-merge(counts,totals,by=c("study_id","cadence","from_state"));counts$probability<-counts$count/counts$from_total;counts
  }else data.frame()
  durations<-if(length(duration_rows))do.call(rbind,duration_rows)else data.frame()
  duration_summary<-if(nrow(durations))split_apply(durations,c("study_id","cadence","coarse_state"),function(x)data.frame(
    study_id=x$study_id[1],cadence=x$cadence[1],coarse_state=x$coarse_state[1],runs=nrow(x),animals=length(unique(x$individual_id)),
    median_duration_s=median(x$duration_s),p25_duration_s=qvalue(x$duration_s,.25),p75_duration_s=qvalue(x$duration_s,.75),
    p95_duration_s=qvalue(x$duration_s,.95),stringsAsFactors=FALSE))else data.frame()

  write_csv_output(status,"outputs/estimation/coarse_state_model_status.csv","Coarse HMM fit status by study and cadence",
    "R/06_coarse_states.R",classification="derived",inputs="bobcat_steps.rds; estimation_parameters.csv")
  write_rds_output(models,"outputs/models/coarse_state_models.rds","Fitted Gaussian-emission telemetry-scale HMM objects",
    "R/06_coarse_states.R",classification="derived",inputs="bobcat_steps.rds")
  write_rds_output(assigned,"data/processed/coarse_state_assignments.rds","Step-level posterior coarse-state assignments",
    "R/06_coarse_states.R",classification="derived",inputs="bobcat_steps.rds")
  write_csv_output(state_animal,"outputs/estimation/coarse_states_by_animal.csv","Animal-level state movement and occupancy estimates",
    "R/06_coarse_states.R",classification="derived",inputs="coarse_state_assignments.rds")
  write_csv_output(state_population,"outputs/estimation/coarse_states_by_study_cadence.csv","Coarse-state estimates with animal-resampling uncertainty",
    "R/06_coarse_states.R",classification="derived",inputs="coarse_states_by_animal.csv")
  write_csv_output(transition_summary,"outputs/estimation/coarse_state_transitions.csv","Decoded state transition frequencies by study and cadence",
    "R/06_coarse_states.R",classification="derived",inputs="coarse_state_assignments.rds")
  write_csv_output(duration_summary,"outputs/estimation/coarse_state_durations.csv","Decoded telemetry-scale state run durations",
    "R/06_coarse_states.R",classification="derived",inputs="coarse_state_assignments.rds")
  list(status=status,animal=state_animal,population=state_population,transitions=transition_summary,durations=duration_summary)
}

