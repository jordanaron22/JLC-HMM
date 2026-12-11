# Simulation fitting and diagnostics adapted from Scripting/JMHMM.R.
# Settings and the two simulated cohorts are supplied by the calling script.

jmhmm_start_time <- Sys.time()
lod_act <- -5.809153
lod_light <- -1.560658
beta_covar_sim <- c(0, .6, -.5)

#Sets up simulation sizing
day_length <- period_len * simulation_days
num_of_people <- num_people



true_param_list <- CreateDefaultParams(true_mix_num, vcovar_num)
true_param_list <- ApplyEmissionOverlap(true_param_list,emission_overlap)
validate_param_list(true_param_list,true_mix_num,vcovar_num,"true_param_list")
init_true <- true_param_list$init
params_tran_array_true <- true_param_list$params_tran_array
emit_act_true <- true_param_list$emit_act
emit_light_true <- true_param_list$emit_light
corr_mat_true <- true_param_list$corr_mat
nu_mat_true <- true_param_list$nu_mat
beta_vec_true <- true_param_list$beta_vec
beta_age_true <- true_param_list$beta_age
lambda_act_mat_true <- true_param_list$lambda_act_mat
lambda_light_mat_true <- true_param_list$lambda_light_mat

#should only differ from in scenario where we simulate data to see if we can recover correct number of LC
fit_param_list <- CreateDefaultParams(fit_mix_num, vcovar_num)
validate_param_list(fit_param_list,fit_mix_num,vcovar_num,"fit_param_list")
init_start <- fit_param_list$init
params_tran_array_start <- fit_param_list$params_tran_array
emit_act_start <- fit_param_list$emit_act
emit_light_start <- fit_param_list$emit_light
corr_mat_start <- fit_param_list$corr_mat
nu_mat_start <- fit_param_list$nu_mat
beta_vec_start <- fit_param_list$beta_vec
lambda_act_mat_start <- fit_param_list$lambda_act_mat
lambda_light_mat_start <- fit_param_list$lambda_light_mat

mc <- simulated_hmm$mc
act <- simulated_hmm$act
light <- simulated_hmm$light
mixture_mat <- simulated_hmm$mixture_mat
age_vec <- simulated_hmm$age_vec
nu_covar_mat <- simulated_hmm$nu_covar_mat
vcovar_mat <-  simulated_hmm$vcovar_mat
surv_list <- simulated_hmm$survival
surv_covar_sim <- simulated_hmm$surv_covar_sim

id_sim <- cbind(age_vec,surv_covar_sim-1)
surv_covar <- list(age_vec,Vec2Mat(surv_covar_sim))
surv_coef <- list(beta_age_true,beta_covar_sim)
surv_coef_true <- surv_coef
combined_covar_mat <- matrix(surv_covar_sim-1,nrow = num_of_people)
combined_covar_mat <- as.factor(combined_covar_mat)

surv_time <- surv_list$time
surv_event <- surv_list$event

#in simulated data sample weights are set to 1
sweights_vec <- rep(1, dim(act)[2])

test_data <- list(
  act = simulated_hmm_test$act,
  light = simulated_hmm_test$light,
  nu_covar_mat = simulated_hmm_test$nu_covar_mat,
  vcovar_mat = simulated_hmm_test$vcovar_mat,
  surv_time = simulated_hmm_test$survival$time,
  surv_event = simulated_hmm_test$survival$event,
  surv_covar = list(
    simulated_hmm_test$age_vec,
    Vec2Mat(simulated_hmm_test$surv_covar_sim)
  )
)
rm(simulated_hmm_test)

################## EM ##################

##### randomize starting parameters
# init <- matrix(rep(.5,mix_num*2),ncol = 2)
init <- init_start

params_tran_array <- params_tran_array_start + runif(unlist(length(params_tran_array_start)),-randomize_init*2,randomize_init*2)


emit_act <- emit_act_start + runif(length(unlist(emit_act_start)),-randomize_init,randomize_init)
emit_act[,2,,] <- abs(emit_act[,2,,])

emit_light <- emit_light_start + runif(length(unlist(emit_light_start)),-randomize_init*2,randomize_init*2)
emit_light[,2,,] <- abs(emit_light[,2,,])

#makes sure correlation makes sense
corr_mat <- corr_mat_start + runif(length(unlist(corr_mat_start)),-randomize_init/5,randomize_init/5)
corr_mat[corr_mat>.99] <- .99
corr_mat[corr_mat < -0.99] <- -0.99

#makes sure first val is always reference
beta_vec <- beta_vec_start + runif(mix_num,-randomize_init,randomize_init)
beta_vec[1] <- 0

##### Randomize survival starting values #####
for (i in 1:length(surv_coef)){
  surv_coef[[i]] <-surv_coef_true[[i]]  +  runif(length(surv_coef_true[[i]]),-randomize_init/10,randomize_init/10)
  if (length(surv_coef[[i]]) != 1){surv_coef[[i]][1] <- 0}
}
surv_coef[[1]] <- surv_coef_true[[1]] + runif(1,-randomize_init/100,randomize_init/100)

#dont randomize as these are very sensitive
nu_mat <- nu_mat_start
lambda_act_mat <- lambda_act_mat_start
lambda_light_mat <- lambda_light_mat_start

start_params <- make_start_param_list(init = init,
                                      params_tran_array = params_tran_array,
                                      emit_act = emit_act,
                                      emit_light = emit_light,
                                      corr_mat = corr_mat,
                                      nu_mat = nu_mat,
                                      beta_vec = beta_vec,
                                      surv_coef = surv_coef,
                                      lambda_act_mat = lambda_act_mat,
                                      lambda_light_mat = lambda_light_mat)
validate_param_list(start_params,fit_mix_num,vcovar_num,"start_params")

time_vec <- c()
pi_l <- CalcPi(nu_mat,nu_covar_mat)
#sets some controls so matrix sizing lines up
re_prob <- pi_l
if (is.null(dim(re_prob))){re_prob <- matrix(re_prob,ncol = 1)}

validate_hmm_data(act,light,vcovar_mat)
validate_survival_inputs(surv_time,surv_event,surv_covar,num_of_people)
survival_context <- make_survival_context(surv_time,surv_event,surv_covar,
                                          re_prob,fit_mix_num,sweights_vec)

surv_coef_len <- unlist(lapply(surv_coef,length))
surv_covar_risk_vec <- SurvCovarRiskVec(surv_covar,surv_coef)

###needed for tobit emission optimization
vcovar_mat_emit <- vcovar_mat + 1
emit_data <- PrepareEmitLogLikeData(
  act = act,
  light = light,
  vcovar_mat = vcovar_mat_emit,
  lod_act = lod_act,
  lod_light = lod_light
)




#calculates baseline hazards
bhaz_vec <- CalcBLHaz(surv_coef,beta_vec,survival_context$re_prob,
                      surv_covar_risk_vec,survival_context$surv_event,
                      survival_context$surv_time,survival_context$surv_covar, survival_context$sweights_vec)
bline_vec <- bhaz_vec[[1]]
cbline_vec <- bhaz_vec[[2]]

#caluclates case4 probabilities ahead of time and transition list
lintegral_mat <- CalcLintegralMat(emit_act,emit_light,corr_mat,lod_act,lod_light)
tran_list <- GenTranList(params_tran_array,c(1:day_length),mix_num,vcovar_num,
                         period_len = period_len)

print("Pre Forward-Backward")

fb_result <- ForwardBackward(
  act = act,
  light = light,
  init = init,
  tran_list = tran_list,
  emit_act = emit_act,
  emit_light = emit_light,
  lod_act = lod_act,
  lod_light = lod_light,
  corr_mat = corr_mat,
  beta_vec = beta_vec,
  surv_coef = surv_coef,
  surv_covar_risk_vec =
    surv_covar_risk_vec,
  event_vec = surv_event,
  bline_vec = bline_vec,
  cbline_vec = cbline_vec,
  lintegral_mat = lintegral_mat,
  surv_covar = surv_covar,
  vcovar_mat = vcovar_mat,
  lambda_act_mat =
    lambda_act_mat,
  lambda_light_mat =
    lambda_light_mat,
  tobit = tobit,
  incl_surv = incl_surv,
  beta_bool = beta_bool,
  mix_num = mix_num,
  vcovar_num = vcovar_num,
  period_len = period_len
)

alpha <- fb_result$alpha
beta <- fb_result$beta

rm(fb_result)

print("Post Forward-Backward")



new_likelihood <- CalcLikelihood(alpha,pi_l,sweights_vec)
if (incl_surv == MODEL_TYPE_CODES[["joint"]] & beta_bool == 0){new_likelihood <- new_likelihood - SurvLike(beta_vec,surv_covar_risk_vec,surv_coef,survival_context)}
likelihood_vec <- c(new_likelihood)
likelihood <- -Inf
like_diff <- new_likelihood
#check to make sure all values are the same, simple sanity check
# apply(alpha[[1]][,,1]+beta[[1]][,,1],1,logSumExp)
iter_count <- 1
stop_crit <- BASE_STOP_CRIT

#for high overlap have a stricter tolerance for convergence so se calculations dont have negative values
#Theory says that parameters need to be close to MLE for Oakes (which we still use for longitudinal two-stage parameters)
#not using now but may need to
# if (identical(data_source, DATA_SOURCE[["simulation"]]) &&
#     identical(emission_overlap, "high")){
#   stop_crit <- BASE_STOP_CRIT / 10
# }

##### Named EM containers #####
# Fixed inputs are grouped separately from parameters that change during EM.
em_inputs <- list(
  longitudinal = list(
    act = act,
    light = light,
    vcovar_mat = vcovar_mat,
    lod_act = lod_act,
    lod_light = lod_light,
    sweights_vec = sweights_vec
  ),
  survival = list(
    time = surv_time,
    event = surv_event,
    covariates = surv_covar
  ),
  dimensions = list(
    day_length = day_length,
    num_of_people = num_of_people,
    mix_num = mix_num,
    vcovar_num = vcovar_num,
    period_len = period_len
  )
)

em_control <- list(
  convergence_tolerance = stop_crit,
  parameter_tolerance = PARAMETER_STOP_CRIT,
  minimum_iterations = MIN_EM_ITERATIONS,
  interim_save_every = INTERIM_SAVE_EVERY,
  reorder_tolerance_multiplier = REORDER_STOP_CRIT_MULTIPLIER,
  survival_start_iteration = 3,
  run_only_survival = run_only_surv,
  check_transition_update = check_tran
)

max_parameter_change <- Inf
parameter_change_history <- numeric(0)

# start_params already separates the randomized starting parameters from estimates.
em_initial_state <- list(
  parameters = start_params,
  mixture_probabilities = pi_l,
  random_effect_probabilities = re_prob,
  likelihood = new_likelihood
)

likelihood <- new_likelihood

while(((abs(like_diff/likelihood) >
          em_control$convergence_tolerance ||
        max_parameter_change >
          em_control$parameter_tolerance) ||
       iter_count < em_control$minimum_iterations) &&
      !em_control$run_only_survival){


  ##### EM iteration: bookkeeping #####
  start_time <- Sys.time()
  likelihood <- new_likelihood

  sd_ref_scales <- make_em_reference_scales(emit_act, emit_light)

  parameters_before <- pack_em_convergence_values(
    init,params_tran_array,emit_act,emit_light,
    corr_mat,nu_mat,beta_vec,surv_coef, period_len, sd_ref_scales
  )

  ##### E-step: latent-class probabilities #####
  re_prob <- CalcProbRE(alpha,pi_l)
  survival_context <- update_survival_context_re_prob(survival_context,
                                                      re_prob,fit_mix_num)

  ##### M-step: mixing and survival parameters #####
  #need model to fit a bit first otherwise may run into some instability
  if(beta_bool){

    nu_mat  <- CalcNu(nu_mat,re_prob,nu_covar_mat,alpha = alpha, sweights_vec = sweights_vec,
                      mix_num = mix_num,num_of_people = num_of_people)
    pi_l <- CalcPi(nu_mat,nu_covar_mat)
    re_prob <- CalcProbRE(alpha,pi_l)
    survival_context <- update_survival_context_re_prob(survival_context,
                                                        re_prob,fit_mix_num)

    if (incl_surv == MODEL_TYPE_CODES[["joint"]]){
      #calculates survival coef for JM
      beta_surv_coef <- IntoBetaSurvCoef(beta_vec,surv_coef,fit_mix_num)
      beta_surv_coef_se <- CalcBeta(beta_surv_coef,combined_covar_mat,
                                    surv_covar_risk_vec,incl_surv,
                                    survival_context,surv_coef_len,fit_mix_num)
      beta_surv_coef_temp_list <- OutofBetaSurvCoef(beta_surv_coef_se[[1]],
                                                    surv_coef_len,fit_mix_num)
      beta_vec <- beta_surv_coef_temp_list[[1]]
      surv_coef <- beta_surv_coef_temp_list[[2]]
      beta_se <- beta_surv_coef_se[[2]]

      surv_covar_risk_vec <- SurvCovarRiskVec(surv_covar,surv_coef)

      bhaz_vec <- CalcBLHaz(surv_coef,beta_vec,survival_context$re_prob,
                            surv_covar_risk_vec,survival_context$surv_event,
                            survival_context$surv_time,survival_context$surv_covar, survival_context$sweights_vec)
      bline_vec <- bhaz_vec[[1]]
      cbline_vec <- bhaz_vec[[2]]
    }

  }

  ##### E-step: posterior wake/sleep weights #####
  #calculates wake/sleep probabilities, needed for emission dist estimation
  ##### E-step: posterior wake/sleep weights #####
  # Calculates log posterior wake/sleep probabilities.
  weights_array_list <- CondMarginalize(
    alpha,
    beta,
    pi_l
  )

  # Build each state/class/day-type weighted subset once.
  emit_case_cache <- BuildEmitCaseCache(
    log_weights_by_state = weights_array_list,
    emit_data = emit_data,
    sweights_vec = sweights_vec,
    mix_num = dim(emit_act)[3L],
    vcovar_num = dim(emit_act)[4L]
  )
  # The full log-posterior arrays are no longer needed by the
  # emission updates after the cache has been constructed.
  rm(weights_array_list)



  ##### M-step: Tobit emission parameters #####
  ##### M-step: Tobit emission parameters #####

  # Update light-distribution parameters.
  if (incl_light) {

    # Wake-state light mean
    emit_light[1, 1, , ] <- UpdateNormByCase(
      FUN = CalcLightMeanByCase,
      mc_state = 1,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Sleep-state light mean
    emit_light[2, 1, , ] <- UpdateNormByCase(
      FUN = CalcLightMeanByCase,
      mc_state = 2,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Wake-state light standard deviation
    emit_light[1, 2, , ] <- UpdateNormByCase(
      FUN = CalcLightSigByCase,
      mc_state = 1,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Sleep-state light standard deviation
    emit_light[2, 2, , ] <- UpdateNormByCase(
      FUN = CalcLightSigByCase,
      mc_state = 2,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )
  }


  # Update activity-distribution parameters.
  if (incl_act) {

    # Wake-state activity standard deviation
    emit_act[1, 2, , ] <- UpdateNormByCase(
      FUN = CalcActSigByCase,
      mc_state = 1,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Sleep-state activity standard deviation
    emit_act[2, 2, , ] <- UpdateNormByCase(
      FUN = CalcActSigByCase,
      mc_state = 2,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Wake-state activity mean
    emit_act[1, 1, , ] <- UpdateNormByCase(
      FUN = CalcActMeanByCase,
      mc_state = 1,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Sleep-state activity mean
    emit_act[2, 1, , ] <- UpdateNormByCase(
      FUN = CalcActMeanByCase,
      mc_state = 2,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )
  }


  # Correlation is identifiable only when both emissions are included.
  if (incl_act && incl_light) {

    # Wake-state activity-light correlation
    corr_mat[, 1, ] <- UpdateNormByCase(
      FUN = CalcBivarCorrByCase,
      mc_state = 1,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )

    # Sleep-state activity-light correlation
    corr_mat[, 2, ] <- UpdateNormByCase(
      FUN = CalcBivarCorrByCase,
      mc_state = 2,
      emit_act = emit_act,
      emit_light = emit_light,
      corr_mat = corr_mat,
      lod_act = lod_act,
      lod_light = lod_light,
      emit_case_cache = emit_case_cache,
      emit_data = emit_data
    )
  }


  ##### M-step: initial-state probabilities #####
  #this only relies on normal parameters so calculate it now
  lintegral_mat <- CalcLintegralMat(emit_act,emit_light,corr_mat,lod_act,lod_light)
  init <- CalcInit(alpha,beta,pi_l,sweights_vec)

  ##### M-step: transition parameters #####
  #saves old transition values in case likelihood decrease
  params_tran_array_old <- params_tran_array
  #gradient and hessian for tran parameters
  #Old approach
  # tran_gradhess_list <- CalcTranCHelper(alpha,beta,act,light,params_tran_array,
  #                                       emit_act,emit_light,corr_mat,
  #                                       pi_l,lod_act,lod_light,lintegral_mat,vcovar_mat,
  #                                       lambda_act_mat, lambda_light_mat, tobit,
  #                                       em_control$check_transition_update,likelihood,
  #                                       period_len = period_len, sweights_vec = sweights_vec,
  #                                       vcovar_num = vcovar_num)



  #AI improved approach
  #validated against old approach
  #260ish to <20 seconds
  tran_gradhess_list <- CalcTranCHelperFast(alpha,beta,act,light,params_tran_array,
                                        emit_act,emit_light,corr_mat,
                                        pi_l,lod_act,lod_light,lintegral_mat,vcovar_mat,
                                        lambda_act_mat, lambda_light_mat, tobit,
                                        em_control$check_transition_update,likelihood,
                                        period_len = period_len, sweights_vec = sweights_vec,
                                        vcovar_num = vcovar_num)


  tran_check_context <- list(day_length = em_inputs$dimensions$day_length,
                             period_len = em_inputs$dimensions$period_len,
                             mix_num = em_inputs$dimensions$mix_num,
                             vcovar_num = em_inputs$dimensions$vcovar_num,
                             act = em_inputs$longitudinal$act,
                             light = em_inputs$longitudinal$light,
                             init = init,
                             emit_act = emit_act,
                             emit_light = emit_light,
                             lod_act = em_inputs$longitudinal$lod_act,
                             lod_light = em_inputs$longitudinal$lod_light,
                             corr_mat = corr_mat,
                             beta_vec = beta_vec,
                             surv_coef = surv_coef,
                             surv_covar_risk_vec = surv_covar_risk_vec,
                             surv_event = em_inputs$survival$event,
                             bline_vec = bline_vec,
                             cbline_vec = cbline_vec,
                             lintegral_mat = lintegral_mat,
                             sweights_vec = em_inputs$longitudinal$sweights_vec,
                             surv_covar = em_inputs$survival$covariates,
                             vcovar_mat = em_inputs$longitudinal$vcovar_mat,
                             lambda_act_mat = lambda_act_mat,
                             lambda_light_mat = lambda_light_mat,
                             tobit = tobit,
                             incl_surv = incl_surv,
                             beta_bool = beta_bool)

  params_tran_array <- LM(tran_gradhess_list[[1]],tran_gradhess_list[[2]],
                          params_tran_array,
                          em_control$check_transition_update,likelihood,pi_l,
                          mix_num = mix_num,vcovar_num = vcovar_num,
                          tran_check_context = tran_check_context)

  tran_list <- GenTranList(params_tran_array,c(1:day_length),mix_num,vcovar_num,
                           period_len = period_len)

  ##### Likelihood refresh and transition rollback check #####
  fb_result <- ForwardBackward(
    act = act,
    light = light,
    init = init,
    tran_list = tran_list,
    emit_act = emit_act,
    emit_light = emit_light,
    lod_act = lod_act,
    lod_light = lod_light,
    corr_mat = corr_mat,
    beta_vec = beta_vec,
    surv_coef = surv_coef,
    surv_covar_risk_vec =
      surv_covar_risk_vec,
    event_vec = surv_event,
    bline_vec = bline_vec,
    cbline_vec = cbline_vec,
    lintegral_mat = lintegral_mat,
    surv_covar = surv_covar,
    vcovar_mat = vcovar_mat,
    lambda_act_mat =
      lambda_act_mat,
    lambda_light_mat =
      lambda_light_mat,
    tobit = tobit,
    incl_surv = incl_surv,
    beta_bool = beta_bool,
    mix_num = mix_num,
    vcovar_num = vcovar_num,
    period_len = period_len
  )

  alpha <- fb_result$alpha
  beta <- fb_result$beta

  rm(fb_result)

  new_likelihood <- CalcLikelihood(alpha,pi_l,sweights_vec)

  #if JM but during cold start, dont wan to actually include survial in likelihood yet
  if (incl_surv == MODEL_TYPE_CODES[["joint"]] & beta_bool == 0){new_likelihood <- new_likelihood - SurvLike(beta_vec,surv_covar_risk_vec,surv_coef,survival_context)}

  like_diff <- new_likelihood - likelihood

  if (like_diff < 0){
    #all other parameters are either
    #1) closed form
    #2) we can quickly calculate likelihood difference
    #tran likelihood requires forward algorithm and thus much slower
    #thus any like decrease is from transition parameters
    #effectively just doesnt optimize tran in this step of EM
    print("Transition Likelihood Decrease")

    params_tran_array <- params_tran_array_old
    tran_list <- GenTranList(params_tran_array,c(1:day_length),mix_num,vcovar_num,
                             period_len = period_len)

    fb_result <- ForwardBackward(
      act = act,
      light = light,
      init = init,
      tran_list = tran_list,
      emit_act = emit_act,
      emit_light = emit_light,
      lod_act = lod_act,
      lod_light = lod_light,
      corr_mat = corr_mat,
      beta_vec = beta_vec,
      surv_coef = surv_coef,
      surv_covar_risk_vec =
        surv_covar_risk_vec,
      event_vec = surv_event,
      bline_vec = bline_vec,
      cbline_vec = cbline_vec,
      lintegral_mat = lintegral_mat,
      surv_covar = surv_covar,
      vcovar_mat = vcovar_mat,
      lambda_act_mat =
        lambda_act_mat,
      lambda_light_mat =
        lambda_light_mat,
      tobit = tobit,
      incl_surv = incl_surv,
      beta_bool = beta_bool,
      mix_num = mix_num,
      vcovar_num = vcovar_num,
      period_len = period_len
    )

    alpha <- fb_result$alpha
    beta <- fb_result$beta

    rm(fb_result)

    new_likelihood <- CalcLikelihood(alpha,pi_l,sweights_vec)
    if (incl_surv == MODEL_TYPE_CODES[["joint"]] & beta_bool == 0){new_likelihood <- new_likelihood - SurvLike(beta_vec,surv_covar_risk_vec,surv_coef,survival_context)}
    like_diff <- new_likelihood - likelihood
  }

  print(paste("RE num:",mix_num,"Like:",round(abs(like_diff/likelihood),10)))
  likelihood_vec <- c(likelihood_vec,new_likelihood)

  end_time <- Sys.time()
  time_vec <- c(time_vec,as.numeric(difftime(end_time, start_time, units = "secs")))

  # after a few iterations don't have any issues with survival estimation stability
  if (iter_count == em_control$survival_start_iteration){
    beta_bool <- T
    print("Starting to Est Survival and Age Mixing Effect")
  }

  iter_count <- iter_count + 1

  ##### Interim checkpoint #####
  #saves info every few iterations just in case
  if (iter_count %% em_control$interim_save_every == 0){

    tran_df <- ParamsArray2DF(params_tran_array,period_len = period_len,
                              vcovar_num = vcovar_num)
    if (!real_data & true_mix_num == fit_mix_num){
      tran_df_true <- ParamsArray2DF(params_tran_array_true,
                                     period_len = period_len,
                                     vcovar_num = vcovar_num)
      tran_df_truth <- tran_df_true[,1]

      tran_df <- tran_df %>% mutate(truth = tran_df_truth)
      tran_df <- tran_df %>% mutate(resid = prob - truth)
    }


    true_params <- make_true_param_list(init = init_true,
                                        params_tran_array = params_tran_array_true,
                                        emit_act = emit_act_true,
                                        emit_light = emit_light_true,
                                        corr_mat = corr_mat_true,
                                        nu_mat = nu_mat_true,
                                        beta_vec = beta_vec_true,
                                        beta_age = beta_age_true,
                                        lambda_act_mat = lambda_act_mat_true,
                                        lambda_light_mat = lambda_light_mat_true)

    est_params <- make_est_param_list(init = init,
                                      params_tran_array = params_tran_array,
                                      emit_act = emit_act,
                                      emit_light = emit_light,
                                      corr_mat = corr_mat,
                                      nu_mat = nu_mat,
                                      beta_vec = beta_vec,
                                      surv_coef = surv_coef,
                                      tran_df = tran_df,
                                      re_prob = re_prob,
                                      new_likelihood = new_likelihood,
                                      lambda_act_mat = lambda_act_mat,
                                      lambda_light_mat = lambda_light_mat)
    validate_param_list(est_params,fit_mix_num,vcovar_num,"est_params")

    to_save <- make_saved_results(true_params = true_params,
                                  est_params = est_params,
                                  settings = settings,
                                  start_params = start_params)

    save(to_save,file = file.path(output_dir,paste0("Inter",model_name)))


  }




  #parameter change saving
  parameters_after <- pack_em_convergence_values(
    init,params_tran_array,emit_act,emit_light,
    corr_mat,nu_mat,beta_vec,surv_coef, period_len, sd_ref_scales
  )
  max_parameter_change <- max(abs(parameters_after - parameters_before))
  parameter_change_history <- c(parameter_change_history,max_parameter_change)
  print(paste("Maximum absolute parameter change:",signif(max_parameter_change,6)))


} # end EM loop

######
#These probabilities are calculated in the beginning of the previous while loop
#need to recalculate them otherwise we'll get slightly stale values
re_prob <- CalcProbRE(alpha, pi_l)

survival_context <- update_survival_context_re_prob(
  survival_context,
  re_prob,
  fit_mix_num
)

weights_array_list <- CondMarginalize(alpha, beta, pi_l)

weights_array_wake <- exp(weights_array_list[[1]])
weights_array_sleep <- exp(weights_array_list[[2]])
######

likelihood_changes <- diff(likelihood_vec)
em_convergence <- list(
  em_was_run = !em_control$run_only_survival,
  converged = if (em_control$run_only_survival){
  NA
} else {
  is.finite(like_diff) &&
    iter_count >= em_control$minimum_iterations &&
    abs(like_diff/likelihood) <=
      em_control$convergence_tolerance &&
    is.finite(max_parameter_change) &&
    max_parameter_change <=
      em_control$parameter_tolerance
},
  parameter_tolerance = em_control$parameter_tolerance,
  parameter_change_history = parameter_change_history,
  maximum_iterations = em_control$maximum_iterations,
  completed_iterations = length(time_vec),
  iteration_counter = iter_count,
  final_likelihood = new_likelihood,
  final_likelihood_change = like_diff,
  convergence_tolerance = em_control$convergence_tolerance,
  minimum_iterations = em_control$minimum_iterations,
  likelihood_history = likelihood_vec,
  iteration_seconds = time_vec,
  total_iteration_seconds = sum(time_vec),
  likelihood_decrease_count = sum(likelihood_changes < 0,na.rm = TRUE)
)

#if 2-stage model, calculate survival here
if (incl_surv != MODEL_TYPE_CODES[["joint"]]){
  survival_context <- update_survival_context_re_prob(survival_context,
                                                      re_prob,fit_mix_num)
  beta_surv_coef <- IntoBetaSurvCoef(beta_vec,surv_coef,fit_mix_num)
  beta_surv_coef_se <- CalcBeta(beta_surv_coef,combined_covar_mat,
                                surv_covar_risk_vec,incl_surv,
                                survival_context,surv_coef_len,fit_mix_num)
  beta_surv_coef_temp_list <- OutofBetaSurvCoef(beta_surv_coef_se[[1]],
                                                surv_coef_len,fit_mix_num)
  beta_vec <- beta_surv_coef_temp_list[[1]]
  surv_coef <- beta_surv_coef_temp_list[[2]]
  beta_se <- beta_surv_coef_se[[2]]
  beta_vcov <- beta_surv_coef_se$vcov

  surv_covar_risk_vec <- SurvCovarRiskVec(surv_covar,surv_coef)

  bhaz_vec <- CalcBLHazTwoStage(
    beta_vec = beta_vec,
    re_prob = survival_context$re_prob,
    surv_covar_risk_vec = surv_covar_risk_vec,
    surv_event = survival_context$surv_event,
    surv_time = survival_context$surv_time,
    sweights_vec = survival_context$sweights_vec
  )
  bline_vec <- bhaz_vec$bline_vec
  cbline_vec <- bhaz_vec$cbline_vec
}

prediction_model_type <- if (
  incl_surv == MODEL_TYPE_CODES[["joint"]]
) {
  "joint"
} else {
  "two_stage"
}






# Viterbi decoding is not needed for leave-out or class-selection diagnostics.
if(!leave_out && !class_selection_run){
  decoded_mat <- Viterbi(act,light,vcovar_mat)


  weights_array_wake_collapsed <- apply(weights_array_wake,c(1,2),sum)
  weights_array_sleep_collapsed <- apply(weights_array_sleep,c(1,2),sum)
  post_decode <- weights_array_wake_collapsed < .5

  # post_decode <- weights_array_wake
  # for (i in 1:mix_num){
  #   post_decode[,,i] <- weights_array_wake[,,i] < weights_array_sleep[,,i]
  # }

} else {
  decoded_mat <- matrix(NA,2,2)
  post_decode <- matrix(NA,2,2)

}

#transition parameters for later analysis
tran_df <- ParamsArray2DF(params_tran_array,period_len = period_len,
                          vcovar_num = vcovar_num)
if (!real_data & true_mix_num == fit_mix_num){
  tran_df_true <- ParamsArray2DF(params_tran_array_true,
                                 period_len = period_len,
                                 vcovar_num = vcovar_num)
  tran_df_truth <- tran_df_true[,1]

  tran_df <- tran_df %>% mutate(truth = tran_df_truth)
  tran_df <- tran_df %>% mutate(resid = prob - truth)
}

#concatenates true, starting, and estimated parameters into named lists to save
true_params <- make_true_param_list(init = init_true,
                                    params_tran_array = params_tran_array_true,
                                    emit_act = emit_act_true,
                                    emit_light = emit_light_true,
                                    corr_mat = corr_mat_true,
                                    nu_mat = nu_mat_true,
                                    beta_vec = beta_vec_true,
                                    beta_age = beta_age_true,
                                    lambda_act_mat = lambda_act_mat_true,
                                    lambda_light_mat = lambda_light_mat_true)

est_params <- make_est_param_list(init = init,
                                  params_tran_array = params_tran_array,
                                  emit_act = emit_act,
                                  emit_light = emit_light,
                                  corr_mat = corr_mat,
                                  nu_mat = nu_mat,
                                  beta_vec = beta_vec,
                                  surv_coef = surv_coef,
                                  tran_df = tran_df,
                                  re_prob = re_prob,
                                  new_likelihood = new_likelihood,
                                  decoded_mat = decoded_mat,
                                  lambda_act_mat = lambda_act_mat,
                                  lambda_light_mat = lambda_light_mat,
                                  bline_vec = bline_vec,
                                  cbline_vec = cbline_vec,
                                  beta_se = beta_se,
                                  post_decode = post_decode)
if (incl_surv == MODEL_TYPE_CODES[["two_stage"]]) est_params$beta_vcov <- beta_vcov
validate_param_list(est_params,fit_mix_num,vcovar_num,"est_params")

leave_out_to_save <- list()
tab <- table(
  true_class = factor(as.vector(mixture_mat), levels = seq_len(true_mix_num)),
  fitted_class = factor(apply(re_prob, 1, which.max), levels = seq_len(fit_mix_num))
)
mix_assignment <- apply(re_prob, 1, which.max)
if (save_space) simulated_hmm <- list()

#removes some data from saving
if (save_space){
  est_params$decoded_mat <- 0
  est_params$post_decode <- 0
}

#diagnostics
ibs2 <- CalcIBS2(
  surv_time,surv_event,cbline_vec,beta_vec,re_prob,
  surv_covar_risk_vec,
  model_type = prediction_model_type
)
ibs <- CalcIBS(surv_time,surv_event,cbline_vec,beta_vec,surv_coef,surv_covar,
               re_prob,incl_surv,mix_assignment,surv_covar_risk_vec)
cindex <- CalcCindex(
  surv_time,surv_event,beta_vec,re_prob,surv_covar_risk_vec,sweights_vec,
  model_type = prediction_model_type
)
diagnostics <- make_diagnostics_list(cindex = cindex,
                                     ibs = ibs,
                                     confusion_table = tab,
                                     ibs2 = ibs2)
diagnostics$training <- list(cindex = cindex,ibs = ibs)
diagnostics$survival_prediction_model_type <- prediction_model_type
diagnostics$survival_prediction_formula_version <- 2L
diagnostics$convergence <- em_convergence
diagnostics$viterbi_skipped <- leave_out || class_selection_run

if (!real_data){
  final_re_prob <- CalcProbRE(alpha,pi_l)
  diagnostics$class_entropy <- CalcClassEntropy(final_re_prob)

  test_act <- test_data$act
  test_light <- test_data$light
  if (!incl_act){test_act[,] <- NA}
  if (!incl_light){test_light[,] <- NA}

  test_pi_l <- CalcPi(nu_mat,test_data$nu_covar_mat)
  test_tran_list <- GenTranList(
    params_tran_array,seq_len(nrow(test_act)),mix_num,vcovar_num,
    period_len = period_len
  )
  test_surv_covar_risk_vec <- SurvCovarRiskVec(
    test_data$surv_covar,surv_coef
  )
  test_alpha <- Forward(
    act = test_act,light = test_light,
    init = init,tran_list = test_tran_list,
    emit_act = emit_act,emit_light = emit_light,
    lod_act = lod_act,lod_light = lod_light,
    corr_mat = corr_mat,beta_vec = beta_vec,surv_coef = surv_coef,
    surv_covar_risk_vec = test_surv_covar_risk_vec,
    event_vec = numeric(ncol(test_act)),
    bline_vec = numeric(ncol(test_act)),
    cbline_vec = numeric(ncol(test_act)),
    lintegral_mat = lintegral_mat,
    surv_covar = test_data$surv_covar,
    vcovar_mat = test_data$vcovar_mat,
    lambda_act_mat = lambda_act_mat,
    lambda_light_mat = lambda_light_mat,
    tobit = tobit,incl_surv = MODEL_TYPE_CODES[["two_stage"]],
    beta_bool = FALSE,mix_num = mix_num
  )
  test_re_prob <- CalcProbRE(test_alpha,test_pi_l)
  test_mix_assignment <- apply(test_re_prob,1,which.max)
  test_cindex <- CalcCindex(
    test_data$surv_time,test_data$surv_event,beta_vec,test_re_prob,
    test_surv_covar_risk_vec, sweights_vec,
    model_type = prediction_model_type
  )
  test_ibs <- CalcIBS(
    test_data$surv_time,test_data$surv_event,cbline_vec,beta_vec,
    surv_coef,test_data$surv_covar,test_re_prob,incl_surv,
    test_mix_assignment,test_surv_covar_risk_vec,
    baseline_surv_time = surv_time
  )
  diagnostics$test <- list(cindex = test_cindex,ibs = test_ibs)
}

#save everything
bic_parameter_count <- CountModelParameters(
  mix_num = mix_num,
  vcovar_num = vcovar_num,
  nu_covar_num = ncol(nu_covar_mat),
  incl_act = incl_act,
  incl_light = incl_light,
  joint_model = incl_surv == MODEL_TYPE_CODES[["joint"]],
  surv_coef = surv_coef
)
diagnostics$bic_parameter_count <- bic_parameter_count[["total"]]
diagnostics$bic_parameter_breakdown <- bic_parameter_count
bic_sample_size <- ncol(act)
diagnostics$bic_sample_size <- bic_sample_size
diagnostics$bic_likelihood <- if (incl_surv == MODEL_TYPE_CODES[["joint"]]){
  "joint"
} else {
  "longitudinal_only"
}
bic <- CalcBIC(new_likelihood,bic_sample_size,
               bic_parameter_count[["total"]])
aic <- CalcAIC(new_likelihood,bic_parameter_count[["total"]])
diagnostics$aic_parameter_count <- bic_parameter_count[["total"]]
diagnostics$aic_likelihood <- diagnostics$bic_likelihood
diagnostics$runtime_seconds <- as.numeric(difftime(Sys.time(),
                                                   jmhmm_start_time,
                                                   units = "secs"))
diagnostics$memory_peak_gb <- NA_real_
to_save <- make_saved_results(true_params = true_params,
                              est_params = est_params,
                              bic = bic,
                              leave_out = leave_out_to_save,
                              simulated_hmm = simulated_hmm,
                              diagnostics = diagnostics,
                              settings = settings,
                              start_params = start_params,
                              aic = aic)
