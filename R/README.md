# R functions

This directory contains the R functions implementing BLADE, from data preprocessing to posterior inference, change detection and visualization.

## File description

| File | Description |
|:-----|:------------|
| `preprocessing.R` | Data centering and scaling using the control group as a reference, and computation of the rotation matrix. |
| `posterior_utils.R` | Utility functions for posterior draw extraction, factor rotation, alignment and reordering. |
| `fit_control.R` | Bayesian estimation of the control group model. |
| `postprocess_control.R` | Posterior post-processing of the control group and extraction of reference parameters. |
| `fit_treated.R` | Bayesian estimation of the treated group model. |
| `postprocess_treated.R` | Posterior post-processing of the treated group and extraction of mean and loading deviations. |
| `detect_changes.R` | Detection of mean and structural changes using posterior credible intervals. |
| `fit_blade.R` | Main function implementing the complete BLADE procedure. |
| `visualization.R` | Visualization of mean loading matrices, and posterior deviations. |


