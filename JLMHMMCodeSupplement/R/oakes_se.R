# Profiled Oakes calculation adapted from Scripting/JLC-HMMse.R.

get_saved_or_stop <- function(saved_params,param_name){
  get_saved_param(saved_params,param_name,required = TRUE)
}

is_missing_saved_matrix <- function(x){
  is.null(x) || (length(x) == 1 && is.numeric(x) && x == 0)
}

repair_information_for_vcov <- function(I_obs_sym,
                                        parameter_map = NULL,
                                        rel_tol = 1e-5,
                                        floor_rel = 1e-7) {
  I_obs_sym <- 0.5 * (I_obs_sym + t(I_obs_sym))

  eig_raw <- eigen(I_obs_sym, symmetric = TRUE)
  max_eval <- max(abs(eig_raw$values))
  min_eval <- min(eig_raw$values)
  rel_min <- min_eval / max_eval
  num_negative <- sum(eig_raw$values <= 0)

  raw_vcov <- safe_solve(I_obs_sym)
  raw_vcov_diag <- if (is.null(raw_vcov)) {
    rep(NA_real_, nrow(I_obs_sym))
  } else {
    diag(raw_vcov)
  }

  raw_negative_diag_idx <- which(raw_vcov_diag < 0)

  raw_negative_diag_names <- if (!is.null(parameter_map) &&
                                 length(raw_negative_diag_idx) > 0) {
    paste(parameter_map$block[raw_negative_diag_idx],
          parameter_map$param_name[raw_negative_diag_idx],
          raw_negative_diag_idx,
          sep = ".")
  } else {
    names(raw_vcov_diag)[raw_negative_diag_idx]
  }

  if (rel_min < -rel_tol) {
    return(list(
      I_obs_for_vcov = I_obs_sym,
      vcov = NULL,
      se = rep(NA_real_, nrow(I_obs_sym)),
      repaired = FALSE,
      failed = TRUE,
      repair_method = "failed_rel_min_too_negative",
      rel_tol = rel_tol,
      floor_rel = floor_rel,
      min_eigen_raw = min_eval,
      max_eigen_raw = max_eval,
      rel_min_raw = rel_min,
      num_negative_raw = num_negative,
      eigen_floor = NA_real_,
      min_eigen_repaired = NA_real_,
      max_eigen_repaired = NA_real_,
      rel_min_repaired = NA_real_,
      raw_vcov_diag = raw_vcov_diag,
      raw_negative_diag_idx = raw_negative_diag_idx,
      raw_negative_diag_names = raw_negative_diag_names
    ))
  }

  eigen_floor <- floor_rel * max_eval

  if (min_eval <= eigen_floor) {
    values_repaired <- pmax(eig_raw$values, eigen_floor)

    I_obs_for_vcov <- eig_raw$vectors %*%
      diag(values_repaired, nrow = length(values_repaired)) %*%
      t(eig_raw$vectors)

    I_obs_for_vcov <- 0.5 * (I_obs_for_vcov + t(I_obs_for_vcov))
    repaired <- TRUE
    repair_method <- "eigen_floor"
  } else {
    I_obs_for_vcov <- I_obs_sym
    repaired <- FALSE
    repair_method <- "none"
  }

  eig_repaired <- eigen(I_obs_for_vcov, symmetric = TRUE,
                        only.values = TRUE)$values

  vcov <- solve(I_obs_for_vcov)
  se <- sqrt(diag(vcov))

  list(
    I_obs_for_vcov = I_obs_for_vcov,
    vcov = vcov,
    se = se,
    repaired = repaired,
    failed = FALSE,
    repair_method = repair_method,
    rel_tol = rel_tol,
    floor_rel = floor_rel,
    min_eigen_raw = min_eval,
    max_eigen_raw = max_eval,
    rel_min_raw = rel_min,
    num_negative_raw = num_negative,
    eigen_floor = eigen_floor,
    min_eigen_repaired = min(eig_repaired),
    max_eigen_repaired = max(eig_repaired),
    rel_min_repaired = min(eig_repaired) / max(abs(eig_repaired)),
    raw_vcov_diag = raw_vcov_diag,
    raw_negative_diag_idx = raw_negative_diag_idx,
    raw_negative_diag_names = raw_negative_diag_names
  )
}



build_oakes_data <- function(analysis_data,est_params,settings,
                             survival_baseline_mode = "profiled"){
  if (!survival_baseline_mode %in% c("fixed","profiled")){
    stop("survival_baseline_mode must be fixed or profiled")
  }

  init <- get_saved_or_stop(est_params,"init")
  params_tran_array <- get_saved_or_stop(est_params,"params_tran_array")
  emit_act <- get_saved_or_stop(est_params,"emit_act")
  emit_light <- get_saved_or_stop(est_params,"emit_light")
  corr_mat <- get_saved_or_stop(est_params,"corr_mat")
  nu_mat <- get_saved_or_stop(est_params,"nu_mat")
  beta_vec <- get_saved_or_stop(est_params,"beta_vec")
  surv_coef <- get_saved_or_stop(est_params,"surv_coef")
  re_prob <- get_saved_or_stop(est_params,"re_prob")
  lambda_act_mat <- get_saved_or_stop(est_params,"lambda_act_mat")
  lambda_light_mat <- get_saved_or_stop(est_params,"lambda_light_mat")
  bline_vec <- get_saved_param(est_params,"bline_vec",required = FALSE)
  cbline_vec <- get_saved_param(est_params,"cbline_vec",required = FALSE)

  act <- analysis_data$act
  light <- analysis_data$light
  vcovar_mat <- analysis_data$vcovar_mat
  nu_covar_mat <- analysis_data$nu_covar_mat
  surv_time <- analysis_data$surv_time
  surv_event <- analysis_data$surv_event
  surv_covar <- analysis_data$surv_covar
  sweights_vec <- analysis_data$sweights_vec
  lod_act <- analysis_data$lod_act
  lod_light <- analysis_data$lod_light

  if (!settings$include_light){
    light <- matrix(NA,nrow = nrow(light),ncol = ncol(light))
  }
  if (!settings$include_activity){
    act <- matrix(NA,nrow = nrow(act),ncol = ncol(act))
  }

  validate_hmm_data(act,light,vcovar_mat)
  validate_survival_inputs(surv_time,surv_event,surv_covar,ncol(act))
  validate_re_prob(re_prob,ncol(act),settings$fit_mix_num)
  ValidateSEAnalysisData(analysis_data,settings$fit_mix_num)

  survival_context <- make_survival_context(surv_time,surv_event,surv_covar,
                                            re_prob,settings$fit_mix_num,
                                            sweights_vec = sweights_vec)

  bline_vec <- if (is_missing_saved_matrix(bline_vec)) NULL else bline_vec
  cbline_vec <- if (is_missing_saved_matrix(cbline_vec)) NULL else cbline_vec
  if (identical(survival_baseline_mode,"fixed") &&
      (is.null(bline_vec) || is.null(cbline_vec))){
    surv_covar_risk_vec <- SurvCovarRiskVec(surv_covar,surv_coef)
    bhaz_vec <- CalcBLHaz(surv_coef,beta_vec,re_prob,
                          surv_covar_risk_vec,surv_event,
                          surv_time,surv_covar,
                          sweights_vec = sweights_vec)
    bline_vec <- bhaz_vec[[1]]
    cbline_vec <- bhaz_vec[[2]]
  }

  list(
    params = list(init = init,
                  params_tran_array = params_tran_array,
                  emit_act = emit_act,
                  emit_light = emit_light,
                  corr_mat = corr_mat,
                  nu_mat = nu_mat,
                  beta_vec = beta_vec,
                  surv_coef = surv_coef,
                  lambda_act_mat = lambda_act_mat,
                  lambda_light_mat = lambda_light_mat),
    data_context = list(act = act,
                        light = light,
                        vcovar_mat = vcovar_mat,
                         lod_act = lod_act,
                         lod_light = lod_light,
                        sweights_vec = sweights_vec,
                        lambda_act_mat = lambda_act_mat,
                        lambda_light_mat = lambda_light_mat,
                        tobit = settings$tobit,
                        period_len = settings$period_len,
                        nu_covar_mat = nu_covar_mat,
                        survival_context = survival_context,
                        re_prob = re_prob,
                        bline_vec = bline_vec,
                        cbline_vec = cbline_vec,
                        incl_surv = settings$incl_surv,
                        beta_bool = settings$beta_bool,
                        survival_baseline_mode = survival_baseline_mode,
                        profile_maxit = 100L,
                        profile_tol = 1e-9,
                        profile_damping = 1.0)
  )
}

build_h1 <- function(theta_pack,posterior_context,oakes_params,
                     data_context){
  init_h1 <- CalcOakesInitialH1(init = oakes_params$init,
                                init_counts =
                                  posterior_context$init_counts,
                                sleep_state = SLEEP_STATE)

  tran_h1 <- CalcOakesTransitionH1(
    alpha = posterior_context$alpha,
    beta = posterior_context$beta,
    act = data_context$act,
    light = data_context$light,
    params_tran_array = oakes_params$params_tran_array,
    emit_act = oakes_params$emit_act,
    emit_light = oakes_params$emit_light,
    corr_mat = oakes_params$corr_mat,
    pi_l = posterior_context$pi_l,
    lod_act = data_context$lod_act,
    lod_light = data_context$lod_light,
    lintegral_mat = posterior_context$lintegral_mat,
    vcovar_mat = data_context$vcovar_mat,
    lambda_act_mat = data_context$lambda_act_mat,
    lambda_light_mat = data_context$lambda_light_mat,
    tobit = data_context$tobit,
    period_len = data_context$period_len,
    sweights_vec = data_context$sweights_vec)

  emit_h1 <- CalcOakesEmissionH1(
    alpha = posterior_context$alpha,
    beta = posterior_context$beta,
    pi_l = posterior_context$pi_l,
    act = data_context$act,
    light = data_context$light,
    vcovar_mat = data_context$vcovar_mat,
    emit_act = oakes_params$emit_act,
    emit_light = oakes_params$emit_light,
    corr_mat = oakes_params$corr_mat,
    lod_act = data_context$lod_act,
    lod_light = data_context$lod_light,
    sweights_vec = data_context$sweights_vec)

  mix_h1 <- CalcOakesMixingH1(
    nu_mat = oakes_params$nu_mat,
    re_prob = posterior_context$re_prob,
    nu_covar_mat = data_context$nu_covar_mat,
    sweights_vec = data_context$sweights_vec
  )

  if (identical(data_context$survival_baseline_mode,"fixed")){
    surv_h1 <- CalcOakesSurvivalH1(
      beta_vec = oakes_params$beta_vec,
      surv_coef = oakes_params$surv_coef,
      survival_context = posterior_context$survival_context,
      fit_mix_num = theta_pack$fit_mix_num,
      cbline_vec = posterior_context$cbline_vec)
  } else {
    surv_h1 <- CalcOakesProfiledSurvivalH1(
      beta_vec = oakes_params$beta_vec,
      surv_coef = oakes_params$surv_coef,
      survival_context = posterior_context$survival_context,
      fit_mix_num = theta_pack$fit_mix_num,
      surv_covar_risk_vec = posterior_context$surv_covar_risk_vec)
  }

  H1 <- bdiag(init_h1$hessian,tran_h1$hessian,emit_h1$hessian,
              mix_h1$hessian,surv_h1$hessian)
  H1 <- as.matrix(H1)
  rownames(H1) <- names(theta_pack$theta)
  colnames(H1) <- names(theta_pack$theta)

  list(H1 = H1,
       components = list(initial = init_h1,
                         transition = tran_h1,
                         emission = emit_h1,
                         mixing = mix_h1,
                         survival = surv_h1))
}

safe_solve <- function(A,B = NULL){
  tryCatch(
    if (is.null(B)) solve(A) else solve(A,B),
    error = function(e) NULL
  )
}

matrix_diagnostics <- function(mat,name){
  mat <- as.matrix(mat)
  sym <- 0.5 * (mat + t(mat))
  eigen_values <- tryCatch(
    eigen(sym,symmetric = TRUE,only.values = TRUE)$values,
    error = function(e) NA_real_
  )

  data.frame(
    matrix = name,
    nrow = nrow(mat),
    ncol = ncol(mat),
    finite = all(is.finite(mat)),
    max_abs = max(abs(mat),na.rm = TRUE),
    max_abs_asymmetry = max(abs(mat - t(mat)),na.rm = TRUE),
    min_symmetric_eigen = min(eigen_values,na.rm = TRUE),
    max_symmetric_eigen = max(eigen_values,na.rm = TRUE),
    nonpositive_symmetric_eigen_count = sum(eigen_values <= 0,na.rm = TRUE)
  )
}

schur_survival <- function(I_obs,score,parameter_map){
  surv_idx <- which(parameter_map$block == "survival")
  nuis_idx <- setdiff(seq_len(nrow(I_obs)),surv_idx)
  I_ss <- I_obs[surv_idx,surv_idx,drop = FALSE]
  I_nn <- I_obs[nuis_idx,nuis_idx,drop = FALSE]
  I_ns <- I_obs[nuis_idx,surv_idx,drop = FALSE]

  solve_I_nn_I_ns <- safe_solve(I_nn,I_ns)
  used_near_pd <- FALSE
  near_pd_norm_f <- NA_real_
  near_pd_eigenvalues <- NA

  if (is.null(solve_I_nn_I_ns)){
    I_nn_near <- as.matrix(Matrix::nearPD(I_nn,corr = FALSE)$mat)
    solve_I_nn_I_ns <- solve(I_nn_near,I_ns)
  }

  S_surv <- I_ss - t(I_ns) %*% solve_I_nn_I_ns
  S_surv <- 0.5 * (S_surv + t(S_surv))
  S_surv_for_solve <- S_surv
  S_surv_eigen <- eigen(S_surv,symmetric = TRUE,only.values = TRUE)$values

  vcov_surv <- safe_solve(S_surv_for_solve)
  if (is.null(vcov_surv) || any(!is.finite(vcov_surv)) ||
      any(S_surv_eigen <= 0)){
    near_pd <- Matrix::nearPD(S_surv,corr = FALSE)
    S_surv_for_solve <- as.matrix(near_pd$mat)
    vcov_surv <- solve(S_surv_for_solve)
    used_near_pd <- TRUE
    near_pd_norm_f <- near_pd$normF
    near_pd_eigenvalues <- eigen(S_surv_for_solve,symmetric = TRUE,
                                 only.values = TRUE)$values
  }

  se_surv <- sqrt(diag(vcov_surv))
  s_surv <- score[surv_idx]
  delta_surv <- safe_solve(S_surv_for_solve,s_surv)

  score_check <- data.frame(
    parameter = parameter_map$param_name[surv_idx],
    score = s_surv,
    newton_step = as.numeric(delta_surv),
    se = se_surv,
    step_over_se = as.numeric(delta_surv) / se_surv
  )

  list(surv_idx = surv_idx,
       nuisance_idx = nuis_idx,
       projection = solve_I_nn_I_ns,
       S_surv = S_surv,
       S_surv_for_solve = S_surv_for_solve,
       vcov_surv = vcov_surv,
       se_surv = se_surv,
       score_check = score_check,
       diagnostics = list(used_near_pd = used_near_pd,
                          near_pd_norm_f = near_pd_norm_f,
                          S_surv_eigenvalues = S_surv_eigen,
                          S_surv_for_solve_eigenvalues =
                            if (used_near_pd) near_pd_eigenvalues else
                              S_surv_eigen))
}

calculate_oakes <- function(fit) {
  settings <- fit$settings
  if (!identical(settings$model_type, "joint")) stop("Oakes requires a joint-model fit.")
  survival_baseline_mode <- "profiled"
  est_params <- fit$est_params
  analysis_data <- MakeSimulationSEAnalysisData(fit$simulated_hmm)
  oakes_data <- build_oakes_data(analysis_data,est_params,
                                  settings,survival_baseline_mode)
  params <- oakes_data$params
  data_context <- oakes_data$data_context

  theta_pack <- PackOakesTheta(
    init = params$init,
    params_tran_array = params$params_tran_array,
    emit_act = params$emit_act,
    emit_light = params$emit_light,
    corr_mat = params$corr_mat,
    nu_mat = params$nu_mat,
    beta_vec = params$beta_vec,
    surv_coef = params$surv_coef,
    vcovar_mat = data_context$vcovar_mat,
    fit_mix_num = settings$fit_mix_num)

  posterior_context <- RebuildOakesPosteriorContext(
    theta = theta_pack$theta,
    theta_pack = theta_pack,
    data_context = data_context)

  oakes_params <- MakeInactiveDayTypesSafe(
    UnpackOakesTheta(theta_pack$theta,theta_pack),
    data_context$vcovar_mat)

  h1 <- build_h1(theta_pack,posterior_context,oakes_params,data_context)
  H1 <- h1$H1

  h2_eps <- 1e-5
  h2 <- CalcOakesH2(theta_pack = theta_pack,
                    data_context = data_context,
                    eps = h2_eps)
  H2 <- h2$hessian

  H_obs <- H1 + H2
  I_obs <- -H_obs
  I_obs_sym <- 0.5 * (I_obs + t(I_obs))
  rownames(I_obs_sym) <- names(theta_pack$theta)
  colnames(I_obs_sym) <- names(theta_pack$theta)

  vcov_repair <- repair_information_for_vcov(
    I_obs_sym = I_obs_sym,
    parameter_map = theta_pack$parameter_map,
    rel_tol = 1e-5,
    floor_rel = 1e-7
  )

  I_obs_for_vcov <- vcov_repair$I_obs_for_vcov
  vcov <- vcov_repair$vcov
  se <- vcov_repair$se

  oakes_score <- CalcOakesScore(theta = theta_pack$theta,
                                theta_pack = theta_pack,
                                posterior_context = posterior_context,
                                return_components = TRUE)
  posterior_diagnostics <- DiagnosePosteriorContext(posterior_context)
  score_diagnostics <- DiagnoseOakesScore(oakes_score)
  information_diagnostics <- DiagnoseOakesInformation(H1,H2)
  matrix_checks <- rbind(matrix_diagnostics(H1,"H1"),
                          matrix_diagnostics(H2,"H2"),
                          matrix_diagnostics(H_obs,"H_obs"),
                          matrix_diagnostics(I_obs_sym,"I_obs"))
  schur <- schur_survival(I_obs_sym,oakes_score$score,
                          theta_pack$parameter_map)
  list(
    survival_schur = schur,
    survival_baseline_mode = survival_baseline_mode,
    posterior = posterior_diagnostics,
    score = score_diagnostics,
    matrices = matrix_checks,
    information = information_diagnostics,
    full_information_repaired = vcov_repair$repaired
  )
}
