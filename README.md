# BLADE: A Bayesian Latent factor Analysis for Detection of changEs in means and latent structures in comparative trials

**Authors : Pauline Dusfour-Castan, Bénédicte Fontez, Elsa Ballini, Patrice Loisel** 

## Overview
BLADE is a Bayesian latent factor approach designed to detect changes in both the mean levels and the latent structure of multivariate data collected in comparative trials.

The approach relies on a two-stage Bayesian learning procedure in which the control group provides a reference for estimating deviations in the treated group. Regularization priors are used to identify relevant changes while accounting for the latent structure of the data.

BLADE allows for the identification of:
- Changes in mean levels ($\Delta U$);
- Changes in latent structures ($\Delta W$);
- Variables affected by either or both types of changes.

This repository contains the R and Stan code implementing BLADE.

## Repository structure

- R/ : contains R functions for model estimation, posterior post-processing, change detection and visualization
- stan/ : contains stan models for the control and treated groups
- simulations/ : contains data generation, simulation studies and performance evaluation
- results/ : contains precomputed simulation results

## Software requirements

BLADE is implemented in R 4.5.0.

### Packages

```r
library(cmdstanr)
library(posterior)
library(relabeLoadings)
library(clue)
library(ggplot2)
library(patchwork)
```

### Software versions

The following software and package versions were used:

| Software / Package | Version |
|:-------------------|:--------|
| R                  | 4.5.0 |
| CmdStan            | 2.38.0 |
| cmdstanr           | 0.9.0.9000 |
| posterior          | 1.7.0 |
| relabeLoadings     | 1.0 |
| clue               | 0.3-68 |
| ggplot2            | 4.0.3 |
| patchwork          | 1.3.2 |

## Getting started

Download or clone this repository and set the working directory in R to the root directory of the repository.

Load the R functions provided in the repository:

```r
source("R/preprocessing.R")
source("R/posterior_utils.R")
source("R/fit_control.R")
source("R/postprocess_control.R")
source("R/fit_treated.R")
source("R/postprocess_treated.R")
source("R/detect_changes.R")
source("R/initialization.R")
source("R/visualization.R")

source("simulations/generate_data.R")
source("simulations/evaluate_performance.R")
```

The BLADE procedure consists of four main steps:

1. Data preprocessing using the control group as a reference.
2. Estimation of the control group model.
3. Estimation of the treated group model through deviations from the reference parameters.
4. Posterior post-processing and detection of mean and structural changes.

## Example of application

This example illustrates the application of BLADE to simulated data involving both mean and structural changes.

### Data generation 

The simulated dataset consists of 60 control observations and 40 treated observations, with 20 observed variables and four latent factors.

Four changes in mean levels and two changes in loading coefficients are introduced in the treated group.

```r
source("simulations/generate_data.R")

sim <- gen_simu(
  r = 1,
  scenario = 1,
  n1 = 60,
  n2 = 40,
  base_seed = 12243,
  sigma_eps = 0.1,
  sd_load = 0.5
)

X1 <- sim$X1
X2 <- sim$X2
```

### Data preprocessing 

Both groups are standardized using the means and standard deviations of the control group. A common rotation matrix is computed from the standardized control data.

```r
prep <- preprocessing(X1, X2)

Y1 <- prep$Y1
Y2 <- prep$Y2
Rot <- prep$Rot
```

### Control group estimation

The latent factor model is first fitted to the control group.

```r
q_max <- 10
fit_c <- fit_control(
  Y1 = Y1,
  Rot = Rot,
  q = q_max
)
# fit_c$save_object(file = file.path(output_dir, "fit_control.rds"))
```
#### Control group posterior post-processing

Posterior draws are extracted and processed to obtain posterior summaries of the model parameters and construct the reference parameters used in the treated group model.

```r
post_c <- postprocess_control(
  fit = fit_c,
  prep = prep,
  q = q_max
)
# saveRDS(post_c, file = file.path(output_dir, "post_control.rds"))
```

<p align="center">
  <img src="results/scenario1/estim_control_loadings.png" width="600">
  <br>
  <em>Figure 1. Estimated loading matrix for the control group
  under Scenario 1.</em>
</p>

### Treated group estimation

The treated group model is fitted conditionally on the reference parameters obtained from the control group. 

```r
fit_t <- fit_treated(
  Y2 = Y2,
  Rot = Rot,
  U0 = post_c$reference$U0,
  L0_diag = post_c$reference$L0_diag,
  L0_offdiag = post_c$reference$L0_offdiag,
  q = q_max
)
# fit_t$save_object(file = file.path(output_dir, "fit_treated.rds"))
```
#### Treated group posterior post-processing

```r
post_t <- postprocess_treated(
  fit = fit_t,
  prep = prep,
  control = post_c
)
# saveRDS(post_t, file = file.path(output_dir, "post_treated.rds"))
```

### Change detection

BLADE identifies variables affected by changes in mean levels, latent structures, or both.

The variable-level detection results can be accessed using:

```r
results$detection$variables
```

For each observed variable, the output indicates whether a change is detected in the mean component, the loading component, or both.

The indices of the detected variables can be obtained using:

```r
results$detection$selected_vars
```

### Visualization

The repository provides visualization functions to explore the estimated loading matrices and the posterior distributions of mean and structural changes.

#### Loading matrices

Heatmaps are used to visualize the estimated latent structures of the control and treated groups.

#### Mean changes

Posterior means and 95% credible intervals are displayed for each element of the mean deviation vector.

#### Structural changes

Posterior means and 95% credible intervals are displayed for each element of the loading deviation matrix.


