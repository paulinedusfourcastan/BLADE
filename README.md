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
