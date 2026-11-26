#!/usr/bin/env Rscript

library(ggplot2)

# Run from the repository root. Refresh parse_sim_results.rds with ParseSim.R
# when new runs arrive. The archived parse supplies earlier seeds.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) {
  stop("Usage: HeldOutSurvivalByClassPlot.R [parsed_rds] [plot_file] [archive_rds]")
}
plot_file <- if (length(args) >= 2L) args[[2]] else
  file.path("Output", "Plots", "sim_held_out_survival_by_class.png")
if (length(args)) {
  parsed_files <- c(args[[1]], if (length(args) == 3L) args[[3]])
} else {
  parsed_files <- file.path(
    "Output", c("parse_sim_results.rds", "parse_sim_results_archive.rds")
  )
  parsed_files <- parsed_files[file.exists(parsed_files)]
}
if (!length(parsed_files)) {
  stop("No parsed simulation results found. Run Output/Parsers/ParseSim.R first.")
}

days <- c(1, 3, 7)
class_counts <- 1:7
true_classes <- 5L
metric_labels <- c(cindex = "Held-out C-index", ibs = "Held-out IBS")
overlap_labels <- c(low = "Low", mid = "Medium", high = "High")
scenario_key <- c("simulation_days", "emission_overlap")
candidate_key <- c(scenario_key, "fit_mix_num")
fit_key <- c(candidate_key, "sim_num")

read_scores <- function(file) {
  parsed <- readRDS(file)
  parsed <- subset(
    parsed,
    model_type == "joint" & data_source == "simulation" & num_people == 5000 &
      true_mix_num == true_classes & simulation_days %in% days &
      fit_mix_num %in% class_counts & emission_overlap %in% names(overlap_labels) &
      class_selection_run & save_reduced_output & init_jitter_scale > 0 &
      !run_bootstrap & !run_leave_one_out_cv & !use_hot_start
  )
  if (anyDuplicated(parsed[fit_key])) {
    stop("Duplicate joint-model fits for the same day, overlap, class count, and seed in ", file)
  }

  data.frame(
    parsed[fit_key],
    converged = parsed$diagnostic_convergence_converged,
    scoring_version = parsed$diagnostic_survival_prediction_formula_version,
    cindex = parsed$diagnostic_test_cindex,
    ibs = parsed$diagnostic_test_ibs
  )
}

# Give the current parse priority if both files include the same fit.
scores <- do.call(rbind, lapply(parsed_files, read_scores))
scores <- scores[!duplicated(scores[fit_key]), ]
scores <- subset(scores, converged & is.finite(cindex) & is.finite(ibs))
if (!identical(unique(as.integer(scores$scoring_version)), 2L)) {
  stop("Expected survival prediction formula version 2 for all eligible fits.")
}

# Match test cohorts within each duration and overlap setting for all available
# class counts. With the full grid, each retained seed has all seven fits in its setting.
scenario <- interaction(scores$simulation_days, scores$emission_overlap, drop = TRUE)
candidates_per_scenario <- table(scenario[!duplicated(scores[candidate_key])])
fits_per_seed <- ave(scores$fit_mix_num, scenario, scores$sim_num, FUN = length)
scores <- scores[fits_per_seed == as.integer(candidates_per_scenario[scenario]), ]
if (nrow(scores) == 0L) {
  stop("No matched replicates across the available candidates.")
}
replicates <- unique(scores[c(scenario_key, "sim_num")])
message("Matched replicates by follow-up duration and overlap:")
print(with(replicates, table(Days = factor(simulation_days, levels = days),
                             Overlap = factor(emission_overlap,
                                              levels = names(overlap_labels)))))

plot_data <- do.call(rbind, lapply(names(metric_labels), function(metric) {
  means <- aggregate(list(mean_score = scores[[metric]]),
                     by = scores[candidate_key], FUN = mean)
  means$metric <- metric
  means
}))

# Keep empty candidate rows so lines break at missing interior class counts.
plot_grid <- expand.grid(
  simulation_days = days,
  emission_overlap = names(overlap_labels),
  fit_mix_num = class_counts,
  metric = names(metric_labels),
  stringsAsFactors = FALSE
)
plot_data <- merge(plot_grid, plot_data, by = c(candidate_key, "metric"), all.x = TRUE)
caption <- "The dashed vertical line marks the true class count."
missing_candidates <- sum(is.na(plot_data$mean_score)) / length(metric_labels)
if (missing_candidates > 0L) {
  warning(missing_candidates, " candidate settings have no matched results. ",
          "The figure shows the available fits.", call. = FALSE)
  caption <- paste(caption, "Only available fits are shown.")
}

day_labels <- c("1 day", "3 days", "7 days")
plot_data$follow_up <- factor(plot_data$simulation_days, days, day_labels)
plot_data$metric <- factor(plot_data$metric, names(metric_labels),
                           unname(metric_labels))

plot_data$overlap <- factor(plot_data$emission_overlap, names(overlap_labels),
                            unname(overlap_labels))
survival_plot <- ggplot(plot_data, aes(fit_mix_num, mean_score, colour = overlap)) +
  geom_vline(xintercept = true_classes, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.65, na.rm = TRUE) +
  geom_point(size = 1.6, na.rm = TRUE) +
  scale_colour_viridis_d(end = .85, name = "Emission overlap") +
  facet_grid(metric ~ follow_up, scales = "free_y") +
  scale_x_continuous(breaks = class_counts) +
  scale_y_continuous(labels = function(x) sprintf("%.3f", x)) +
  labs(
    title = "Held-Out Survival Metric by Latent Class Count",
    x = "Fitted latent classes",
    y = "Mean test score"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "top")

dir.create(dirname(plot_file), recursive = TRUE, showWarnings = FALSE)
ggsave(plot_file, plot = survival_plot, width = 10, height = 5.5, dpi = 300)
message("Saved plot to ", plot_file)
