# Selection for artemisinin partial resistance

MRes project asking which resistance phenotypes and transmission settings
give kelch13 selection coefficients as high as those seen in Africa and South
East Asia. Later work adds single low dose primaquine to see whether it slows
that spread.

Simulations use the individual-based malaria model
[magenta](https://github.com/OJWatson/magenta). Each run has one artemisinin
resistance locus (kelch13), starting at 5%, with a 1% fitness cost. After a
2-year burn-in, resistance is switched on and the kelch13 frequency is
recorded every 30 days for 10 years. The selection coefficient is the slope of
logit(frequency) against time (per year).

The grid varies:

- transmission: EIR calibrated to PfPR2-10 of 5, 16, 27, 38, 49 and 60%
- treatment coverage (ft): 20 to 70%
- mean slow parasite clearance (SPC) of treated kelch13 mutants: 5 to 25 days
- probability that treating a kelch13 mutant succeeds (LPF): 1 to 0.6

with 10 seeds per parameter set (9000 simulations).

## Running it

Install the packages with `remotes::install_deps()`, then run the scripts in
`analysis/` in order:

| Script | What it does |
|---|---|
| `00_calibrate_eir.R` | finds the EIR for each target PfPR2-10 |
| `01_build_grid.R` | builds the parameter grid |
| `02_submit_cluster.R` | runs the grid on the DIDE cluster with hipercow |
| `03_collect_results.R` | estimates one selection coefficient per simulation |
| `04_plots.R` | heatmaps of mean selection coefficient |

`02` must be run from a copy of the project on the DIDE Malaria share.
Simulations save to `outputs/simulations/`, which is not in git. Run `03` and
`04` from the same copy, or copy `outputs/simulations/` back first.

## Layout

```
R/                 functions: run_simulation(), run_simulation_group(),
                   estimate_selection(), EIR calibration
analysis/          numbered scripts, run in order
data/processed/    EIR calibration, parameter grid, selection results
outputs/           per-simulation results (not in git)
figures/           figures
```
