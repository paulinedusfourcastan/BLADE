# File description

| File | Description |
|:-----|:------------|
| `generate_data.R` | Functions for generating simulated datasets under the three scenarios. |
| `evaluate_performance.R` | Functions for evaluating parameter estimation and change detection performance. |
| `scenario1_example.R` | Complete example of BLADE applied to a representative realization of Scenario 1. |

# Simulation scenarios

Three simulation scenarios are considered to evaluate the ability of BLADE to detect changes in mean levels and latent structures.

| Scenario | Description | Mean changes | Loading changes |
|:---------|:------------|-------------:|----------------:|
| 1 | Combined mean and structural changes | 4 | 2 |
| 2 | Structural changes only | 0 | 5 |
| 3 | Mean changes only | 4 | 0 |

The following settings are common to all three scenarios:

| Parameter | Value |
|:----------|------:|
| Number of control observations | 60 |
| Number of treated observations | 40 |
| Number of observed variables | 20 |
| True number of latent factors | 4 |
| Maximum number of fitted latent factors | 10 |
| Residual standard deviation | 0.1 |
| Number of replicates per scenario | 50 |

