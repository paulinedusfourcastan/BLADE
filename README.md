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

- README.R : main file, contains an application of BLADE approach.
- BLADE.Rproj : the project to open with Rstudio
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

Installation instructions are provided in `README.R`.

## Getting started

Download or clone this repository and open `BLADE.Rproj` in RStudio. Detailed instructions for installing the required packages and implementing BLADE are provided in [README.R](README.R).

Load the R functions provided in the repository:

```r
source("R/preprocessing.R")
source("R/posterior_utils.R")
source("R/fit_control.R")
source("R/postprocess_control.R")
source("R/fit_treated.R")
source("R/postprocess_treated.R")
source("R/detect_changes.R")
source("R/fit_blade.R")
source("R/visualization.R")
```

The BLADE procedure consists of four main steps:

1. Data preprocessing using the control group as a reference.
2. Estimation of the control group model.
3. Estimation of the treated group model through deviations from the reference parameters.
4. Posterior post-processing and detection of mean and structural changes.

## Example of application

This example illustrates the application of BLADE to simulated data involving both mean and structural changes.

### Data generation and preprocessing

The simulated dataset consists of 60 control observations and 40 treated observations, with 20 observed variables and four latent factors.

Four changes in mean levels and two changes in loading coefficients are introduced in the treated group.

```r
source("simulations/generate_data.R")

sim <- gen_simu(
  r = 1,
  scenario = 1,
  n1 = 60,
  n2 = 40,
  base_seed = 12343,
  sigma_eps = 0.1,
  sd_load = 0.5
)

X1 <- sim$X1
X2 <- sim$X2
```

```r
prep <- preprocessing(
  X1 = X1,
  X2 = X2
)

Y1 <- prep$Y1
Y2 <- prep$Y2
Rot <- prep$Rot
```

### Model estimation

### Visualization of the estimated loading matrices

### Detection of mean changes

### Detection of structural changes

### Performance evaluation
