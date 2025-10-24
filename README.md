# Adaptive Clinical Trial Simulation (Binary Outcome)

This project simulates an adaptive clinical trial design for binary outcomes, using Bayesian methods to assess efficacy and futility at various interim looks. The simulation runs multiple trials to evaluate the behavior of an adaptive trial with stopping rules.

## Key Parameters:
- **p0**: Probability of success in the control group (default 0.20).
- **delta**: Difference in success probability between treatment and control (default 0.10).
- **p1**: Probability of success in the treatment group (default 0.30).
- **alpha**: Type I error rate (default 0.05).
- **post_prob_eff**: Posterior probability threshold for stopping for efficacy (default 0.99).
- **post_prob_futility**: Posterior probability threshold for stopping for futility (default 0.10).

## Files in this Repository:
- **adaptive_simulation.R**: The R script that runs the simulations.
- **data/**: Folder containing the results of the simulations in CSV format.
- **figures/**: Folder containing plots and visualizations generated from the simulation results.

## Requirements:
- **tidyverse**: For data manipulation and visualization.

To install the required package, run:
```r
install.packages("tidyverse")
