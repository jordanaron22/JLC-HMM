# Joint mixture of hidden Markov models for actigraphy data

This supplement includes sample code to fit the JLMHMM and a standard two-stage HMM to simulated activity, light, and survival data. It also implements the Oakes information calculation for the joint model and the standard model-based SE for the two-stage model.

## Setup

Extract the ZIP. Install R and a compatible C++ build toolchain. On Windows, use the version of [Rtools](https://cran.r-project.org/bin/windows/Rtools/) that matches R. On macOS, see the [R for macOS compiler guidance](https://mac.r-project.org/tools/).

In R, install the packages before running.

```r
install.packages(c(
  "Rcpp", "RcppArmadillo", "matrixStats", "MASS", "survival", "dplyr",
  "numDeriv", "Matrix", "Hmisc", "survex", "pbivnorm"
))
```

The example was tested with R 4.6.0 on 64-bit Windows using Rtools 4.5 (GCC 14.3.0). Package versions were Rcpp 1.1.2, RcppArmadillo 15.4.2-1, matrixStats 1.5.0, MASS 7.3-65, survival 3.8-6, dplyr 1.2.1, numDeriv 2016.8-1.1, Matrix 1.7-5, Hmisc 5.2-6, survex 1.2.0, and pbivnorm 0.6.0.

## Run the example

Open and run `run_example.R` within your R IDE.

The default example uses seed 1, sample size of 500, one day of longitudinal follow-up, and two latent classes with high emission overlap and should take around 10 minutes to run. Both the joint and two-stage models use the same training data. An independently simulated dataset of equivalent size is used to evaluate survival prediction.

At the end of the run, the R console prints three tables and a runtime summary.

- **Survival effects.** The true and estimated log-hazard ratios for each class versus class 1, standard errors, and 95% Wald intervals. The joint fit uses Oakes information. The two-stage fit uses the model-based Cox standard error.
- **Hidden Markov model.** For each class and wake/sleep state, the table compares true and fitted activity and light means on the log scale. It also compares the probability of staying in the same latent wake/sleep state over one 15-minute interval, averaged across the entire day.
- **Held-out survival prediction.** The C-index and integrated Brier score (IBS) for each model, calculated using the independently simulated dataset.

The first two tables align fitted class labels to the true labels by classification agreement. Within each fitted class, the higher-activity state is labeled wake.

The RDS files in `results/example/` contain the fits and Oakes diagnostics. The fit logs in the same folder record progress and convergence. Filenames identify the scenario and seed.

After running `run_example.R`, the simulated data can be found in `cohorts$training`.

## Customize the example

Edit `example_settings.R`, save it, then run `run_example.R` again. The file controls the seed, the number of participants, length of longitudinal follow-up (1 to 7 days), and the emission overlap (low, medium, high). Higher overlap makes the latent classes more similar. Larger sample size and longer follow-up will increase fitting time. With small sample sizes, the models may fail to converge.
