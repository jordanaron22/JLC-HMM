#!/usr/bin/env Rscript

sourced_files <- lapply(sys.frames(), function(frame) frame$ofile)
sourced_files <- unlist(Filter(is.character, sourced_files), use.names = FALSE)
command_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!length(sourced_files) && length(command_file) && length(commandArgs(trailingOnly = TRUE))) {
  stop("Usage: Rscript run_example.R", call. = FALSE)
}

# A sourced script can start in a different working directory than the ZIP folder.
candidates <- dirname(c(rev(sourced_files), command_file, "run_example.R"))
found <- file.exists(file.path(candidates, "R", "workflow.R")) &
  file.exists(file.path(candidates, "run_example.R"))
if (!any(found)) {
  stop("Open run_example.R from the extracted BiometricsSupplement folder.", call. = FALSE)
}
root <- normalizePath(candidates[found][[1L]], mustWork = TRUE)
sys.source(file.path(root, "R", "workflow.R"), envir = environment())

example_start <- proc.time()[["elapsed"]]
config <- read_example_settings(root)
output_dir <- file.path(root, "results", "example")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
engine <- compile_engine(root)
model <- new_model_environment(engine)
joint_settings <- example_fit_settings(model, config, "joint")
two_stage_settings <- example_fit_settings(model, config, "two_stage")
message("Generating simulated data from example_settings.R.")
cohorts <- simulate_cohorts(engine, joint_settings)

joint_fit <- fit_simulated_model(engine, cohorts, joint_settings, output_dir)
two_stage_fit <- fit_simulated_model(engine, cohorts, two_stage_settings, output_dir)
oakes <- oakes_for_fit(engine, joint_fit, output_dir)

overlap_label <- c(low = "low", mid = "medium", high = "high")[[cohorts$overlap]]
cat(sprintf("\n%d simulated participants, %d day(s), %d classes, %s emission overlap, seed %d\n",
            cohorts$participants, cohorts$days, cohorts$true_classes, overlap_label, cohorts$seed))
cat("\nSurvival effects (log-hazard ratios relative to class 1)\n")
print(example_survival_summary(joint_fit, two_stage_fit, oakes), row.names = FALSE, digits = 4L)
cat("\nWeekday hidden Markov model parameters\n",
    "Emission means are on the log scale before censoring. Mean P(stay) is the average\n",
    "one-step probability of remaining in the same state across the day.\n", sep = "")
print(example_hmm_summary(model, joint_fit, two_stage_fit), row.names = FALSE, digits = 4L)

held_out_diagnostics <- data.frame(
  Model = c("Joint", "Two-stage"),
  `C-index` = c(joint_fit$diagnostics$test$cindex, two_stage_fit$diagnostics$test$cindex),
  `Integrated Brier score` = c(joint_fit$diagnostics$test$ibs, two_stage_fit$diagnostics$test$ibs),
  check.names = FALSE
)
cat("\nHeld-out survival prediction\n")
print(held_out_diagnostics, row.names = FALSE, digits = 4L)

timings <- c(
  compilation = engine$compile_seconds,
  joint_fit = joint_fit$diagnostics$runtime_seconds,
  two_stage_fit = two_stage_fit$diagnostics$runtime_seconds,
  oakes = oakes$runtime_seconds,
  total = proc.time()[["elapsed"]] - example_start
)
cat("\nElapsed time in seconds\n")
print(round(timings, 1L))
message("Model fits and logs written to ", output_dir)
