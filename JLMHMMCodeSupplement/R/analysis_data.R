
SummarizeSEWeights <- function(sweights_vec){
  list(
    n = length(sweights_vec),
    sum = sum(sweights_vec),
    mean = mean(sweights_vec),
    min = min(sweights_vec),
    max = max(sweights_vec)
  )
}

ValidateSEAnalysisData <- function(analysis_data,fit_mix_num = NULL){
  required_fields <- c("act","light","vcovar_mat","nu_covar_mat",
                       "surv_time","surv_event","surv_covar",
                       "combined_covar_mat","sweights_vec",
                       "lod_act","lod_light","data_source")
  missing_fields <- setdiff(required_fields,names(analysis_data))
  if (length(missing_fields) > 0){
    stop("SE analysis data are missing fields: ",
         paste(missing_fields,collapse = ", "))
  }

  act <- as.matrix(analysis_data$act)
  light <- as.matrix(analysis_data$light)
  n <- ncol(act)
  if (!all(dim(light) == dim(act))){
    stop("SE analysis activity and light matrices must have equal dimensions")
  }
  if (!all(dim(analysis_data$vcovar_mat) == dim(act))){
    stop("SE analysis vcovar_mat dimensions must match activity")
  }
  if (nrow(as.matrix(analysis_data$nu_covar_mat)) != n){
    stop("SE analysis nu_covar_mat must have one row per participant")
  }
  if (length(analysis_data$surv_time) != n ||
      length(analysis_data$surv_event) != n){
    stop("SE analysis survival vectors must have one value per participant")
  }

  sweights_vec <- as.numeric(analysis_data$sweights_vec)
  if (length(sweights_vec) != n){
    stop("SE analysis weights must contain one value per participant")
  }
  if (any(!is.finite(sweights_vec))){
    stop("SE analysis weights contain nonfinite values")
  }
  if (any(sweights_vec <= 0)){
    stop("SE analysis weights must be strictly positive")
  }

  if (!is.null(fit_mix_num) && !is.null(analysis_data$re_prob)){
    validate_re_prob(analysis_data$re_prob,n,fit_mix_num)
  }

  invisible(analysis_data)
}

MakeSimulationSEAnalysisData <- function(simulated_hmm){
  act <- simulated_hmm$act
  surv_covar_sim <- simulated_hmm$surv_covar_sim
  combined_covar_mat <- matrix(surv_covar_sim - 1,nrow = ncol(act))
  combined_covar_mat <- as.factor(combined_covar_mat)

  analysis_data <- list(
    act = act,
    light = simulated_hmm$light,
    vcovar_mat = simulated_hmm$vcovar_mat,
    nu_covar_mat = simulated_hmm$nu_covar_mat,
    surv_time = simulated_hmm$survival$time,
    surv_event = simulated_hmm$survival$event,
    surv_covar = list(simulated_hmm$age_vec,Vec2Mat(surv_covar_sim)),
    combined_covar_mat = combined_covar_mat,
    sweights_vec = rep(1,ncol(act)),
    lod_act = -5.809153,
    lod_light = -1.560658,
    subject_id = seq_len(ncol(act)),
    data_source = DATA_SOURCE[["simulation"]]
  )
  ValidateSEAnalysisData(analysis_data)
  analysis_data
}
