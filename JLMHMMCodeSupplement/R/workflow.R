simulation_modules <- c(
  "constants", "saved_results", "validation", "settings", "params",
  "transitions", "emissions_tobit", "forward_backward", "oakes_info",
  "data_simulation", "helpers", "survival", "diagnostics", "analysis_data"
)

required_packages <- c(
  "Rcpp", "RcppArmadillo", "matrixStats", "MASS", "survival", "dplyr",
  "numDeriv", "Matrix", "Hmisc", "survex", "pbivnorm"
)

compile_engine <- function(root) {
  available <- vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  if (any(!available)) {
    stop("Install the R packages listed in the README. Missing: ",
         paste(required_packages[!available], collapse = ", "), call. = FALSE)
  }
  suppressPackageStartupMessages(invisible(lapply(required_packages, library, character.only = TRUE)))
  engine <- new.env(parent = globalenv())
  seconds <- system.time({
    Rcpp::sourceCpp(file.path(root, "R", "cFunctions.cpp"), env = engine)
  })[["elapsed"]]
  message(sprintf("C++ setup: %.1f seconds", seconds))
  engine$root <- root
  engine$compile_seconds <- seconds
  engine
}

new_model_environment <- function(engine) {
  model <- new.env(parent = engine)
  for (module in simulation_modules) {
    sys.source(file.path(engine$root, "R", paste0(module, ".R")), envir = model)
  }
  model
}

simulation_settings <- function(model, model_type, participants, days,
                                true_classes, fitted_classes, overlap, seed,
                                reduced_output = FALSE) {
  settings <- model$build_settings(
    cli_args = as.character(c(
      fitted_classes, model_type, "simulation", "false", 0.1, "false", "false",
      days, participants, true_classes, tolower(as.character(reduced_output)),
      "true", overlap
    )),
    sim_num = seed
  )
  settings$model_name <- model$build_model_name(settings)
  settings
}

read_example_settings <- function(root) {
  path <- file.path(root, "example_settings.R")
  if (!file.exists(path)) stop("Missing example_settings.R in the supplement folder.", call. = FALSE)
  config <- new.env(parent = baseenv())
  sys.source(path, envir = config)
  settings <- config$example_settings
  if (!is.list(settings)) stop("Define example_settings as a list in example_settings.R.", call. = FALSE)

  whole_number <- function(name, minimum) {
    value <- settings[[name]]
    if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
        !is.finite(value) || value != trunc(value) || value < minimum || value > .Machine$integer.max) {
      stop(name, " in example_settings.R must be a whole number from ",
           minimum, " to ", .Machine$integer.max, ".", call. = FALSE)
    }
    as.integer(value)
  }

  days <- whole_number("days", 1L)
  if (days > 7L) stop("days in example_settings.R must be between 1 and 7.", call. = FALSE)
  classes <- if (is.null(settings$classes)) 2L else whole_number("classes", 2L)
  if (classes > 7L) stop("classes in example_settings.R must be between 2 and 7.", call. = FALSE)
  overlap <- settings$overlap
  overlap_codes <- c(low = "low", medium = "mid", high = "high")
  if (!is.character(overlap) || length(overlap) != 1L || !overlap %in% names(overlap_codes)) {
    stop('overlap in example_settings.R must be "low", "medium", or "high".', call. = FALSE)
  }

  list(seed = whole_number("seed", 0L), participants = whole_number("participants", 2L),
       days = days, classes = classes, overlap = overlap_codes[[overlap]])
}

example_fit_settings <- function(model, config, model_type) {
  simulation_settings(
    model, model_type, participants = config$participants, days = config$days,
    true_classes = config$classes, fitted_classes = config$classes,
    overlap = config$overlap, seed = config$seed
  )
}

simulate_cohorts <- function(engine, settings) {
  model <- new_model_environment(engine)
  model$period_len <- settings$periods_per_day
  model$vcovar_num <- settings$num_day_type_levels
  truth <- model$ApplyEmissionOverlap(
    model$CreateDefaultParams(settings$true_mix_num, model$vcovar_num),
    settings$emission_overlap
  )
  draw <- function() {
    model$SimulateHMM(
      day_length = model$period_len * settings$simulation_days,
      num_of_people = settings$num_people, init = truth$init,
      params_tran_array = truth$params_tran_array, emit_act = truth$emit_act,
      emit_light = truth$emit_light, corr_mat = truth$corr_mat,
      lod_act = -5.809153, lod_light = -1.560658, nu_mat = truth$nu_mat,
      beta_vec_true = truth$beta_vec, beta_age_true = truth$beta_age,
      beta_covar_sim = c(0, .6, -.5), missing_perc = settings$missing_perc,
      lambda_act_mat = truth$lambda_act_mat, lambda_light_mat = truth$lambda_light_mat,
      true_mix_num = settings$true_mix_num
    )
  }
  set.seed(settings$sim_num, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  training <- draw()
  held_out <- draw()
  list(
    seed = settings$sim_num, participants = settings$num_people,
    days = settings$simulation_days, true_classes = settings$true_mix_num,
    overlap = settings$emission_overlap,
    training = training, held_out = held_out, rng_after_simulation = .Random.seed
  )
}

fit_simulated_model <- function(engine, cohorts, settings, output_dir) {
  model <- new_model_environment(engine)
  model$settings <- settings
  model$output_dir <- output_dir
  list2env(settings, envir = model)
  model$simulated_hmm <- cohorts$training
  model$simulated_hmm_test <- cohorts$held_out
  # Start the randomized initialization at the same RNG state as a full run.
  assign(".Random.seed", cohorts$rng_after_simulation, envir = globalenv())
  log_file <- file.path(output_dir, paste0(tools::file_path_sans_ext(settings$model_name), ".log"))
  message("Fitting ", settings$model_type, " model. Progress: ", log_file)
  log <- file(log_file, open = "wt")
  sink(log)
  on.exit({
    sink()
    close(log)
  })
  sys.source(file.path(engine$root, "R", "fit_model.R"), envir = model)
  fit <- model$to_save
  saveRDS(fit, file.path(output_dir, paste0(tools::file_path_sans_ext(settings$model_name), ".rds")))
  if (!isTRUE(fit$diagnostics$convergence$converged)) {
    stop("The ", settings$model_type, " fit did not converge. See ", log_file, call. = FALSE)
  }
  unlink(file.path(output_dir, paste0("Inter", settings$model_name)))
  fit
}

oakes_for_fit <- function(engine, joint_fit, output_dir) {
  model <- new_model_environment(engine)
  list2env(joint_fit$settings, envir = model)
  sys.source(file.path(engine$root, "R", "oakes_se.R"), envir = model)
  message("Calculating profiled Oakes standard errors for the joint fit")
  timing <- system.time({
    oakes <- model$calculate_oakes(joint_fit)
  })
  oakes$runtime_seconds <- timing[["elapsed"]]
  model_name <- tools::file_path_sans_ext(joint_fit$settings$model_name)
  saveRDS(oakes, file.path(output_dir, paste0(model_name, "_oakes.rds")))
  oakes
}

example_class_order <- function(fit) {
  confusion <- fit$diagnostics$confusion_table
  classes <- seq_len(nrow(confusion))

  # Match fitted labels to true labels by maximum classification agreement.
  permutations <- function(labels) {
    if (length(labels) == 1L) return(matrix(labels, nrow = 1L))
    do.call(rbind, lapply(seq_along(labels), function(i) {
      cbind(labels[[i]], permutations(labels[-i]))
    }))
  }
  candidates <- permutations(classes)
  agreement <- apply(candidates, 1L, function(order) sum(confusion[cbind(classes, order)]))
  as.integer(candidates[which.max(agreement), ])
}

example_survival_summary <- function(joint_fit, two_stage_fit, oakes) {
  result_rows <- function(fit, label, survival_vcov, method) {
    truth <- as.numeric(fit$true_params$beta_vec)
    fitted <- as.numeric(fit$est_params$beta_vec)
    nonreference <- seq_along(fitted)[-1L]
    fitted_order <- example_class_order(fit)
    estimate <- fitted[fitted_order[-1L]] - fitted[fitted_order[[1L]]]

    # Age occupies slot 1 of the survival covariance. The fitted reference class
    # has a fixed coefficient of zero, so its row and column have zero variance.
    class_vcov <- matrix(0, length(fitted), length(fitted))
    class_vcov[nonreference, nonreference] <- survival_vcov[nonreference, nonreference, drop = FALSE]
    aligned_vcov <- class_vcov[fitted_order, fitted_order, drop = FALSE]
    variance <- diag(aligned_vcov)[-1L] + aligned_vcov[1L, 1L] - 2 * aligned_vcov[-1L, 1L]
    if (any(!is.finite(estimate)) || any(!is.finite(variance) | variance <= 0)) {
      stop("Invalid survival estimate or standard error from the ",
           fit$settings$model_type, " fit.", call. = FALSE)
    }
    standard_error <- sqrt(variance)
    margin <- qnorm(0.975) * standard_error
    data.frame(
      Model = label, Contrast = paste0(nonreference, " vs 1"),
      `True log-HR` = truth[-1L] - truth[[1L]], `Estimated log-HR` = estimate, SE = standard_error,
      `95% Wald CI` = sprintf("[%.3f, %.3f]", estimate - margin, estimate + margin),
      `SE method` = method, row.names = NULL, check.names = FALSE
    )
  }

  cox_vcov <- two_stage_fit$est_params$beta_vcov
  if (is.null(cox_vcov) && length(two_stage_fit$est_params$beta_vec) == 2L) {
    # Saved two-class fits need only the variance of their single class contrast.
    cox_vcov <- diag(c(0, two_stage_fit$est_params$beta_se[[2L]]^2))
  }
  rbind(
    result_rows(joint_fit, "Joint", oakes$survival_schur$vcov_surv, "Profiled Oakes"),
    result_rows(two_stage_fit, "Two-stage", cox_vcov, "Model-based Cox")
  )
}

example_hmm_summary <- function(model, joint_fit, two_stage_fit) {
  weekday <- 1L
  period_len <- joint_fit$settings$period_len
  states <- c(model$WAKE_STATE, model$SLEEP_STATE)
  classes <- seq_along(joint_fit$true_params$beta_vec)

  state_parameters <- function(params, classes, estimated = FALSE) {
    transitions <- model$GenTranList(
      params$params_tran_array, seq_len(period_len), length(classes), weekday, period_len
    )
    as.vector(vapply(classes, function(class) {
      activity_mean <- params$emit_act[, 1L, class, weekday]
      light_mean <- params$emit_light[, 1L, class, weekday]
      # In each fitted class, label the higher-activity state as wake.
      state_order <- if (estimated) order(activity_mean, decreasing = TRUE) else states
      stay <- rowMeans(vapply(transitions[[class]][[weekday]], diag, numeric(length(states))))
      as.vector(rbind(activity_mean[state_order], light_mean[state_order], stay[state_order]))
    }, numeric(3L * length(states))))
  }

  rows <- expand.grid(
    Parameter = c("Activity mean", "Light mean", "Mean P(stay)"),
    State = c("Wake", "Sleep"), Class = classes,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  data.frame(
    rows[c("Class", "State", "Parameter")],
    Simulated = state_parameters(joint_fit$true_params, classes),
    Joint = state_parameters(joint_fit$est_params, example_class_order(joint_fit), estimated = TRUE),
    `Two-stage` = state_parameters(two_stage_fit$est_params, example_class_order(two_stage_fit), estimated = TRUE),
    check.names = FALSE
  )
}
