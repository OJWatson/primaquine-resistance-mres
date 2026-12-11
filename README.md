# Primaquine and Malaria Drug Resistance

## Project overview

A modelling study to assess the potential for single-low-dose primaquine to prevent the spread of drug-resistant malaria parasites.

This project forms part of my MRes in Biomedical Research (Epidemiology, Evolution and Control of Infectious Diseases) at Imperial College London.

**Author:** Ruby Saville  
**Academic year:** 2026–2027

## Research aims

- Investigate how epidemiological settings and resistance phenotypes influence selection for artemisinin-resistant *Plasmodium falciparum*.
- Identify parameter combinations that reproduce plausible rates of resistance spread.
- Assess the potential for single-low-dose primaquine to reduce the spread of artemisinin resistance when administered alongside artemisinin-based combination therapies (ACTs).

## Modelling approach

Simulations are conducted using [magenta](https://github.com/OJWatson/magenta), an individual-based model of malaria transmission and parasite genetics.

The initial parameter sweep investigates the relationship between epidemiological settings, resistance phenotypes and selection for artemisinin resistance.

### Parameter sweep

| Parameter | Values |
|---|---|
| Target PfPR2–10 | 5%, 16%, 27%, 38%, 49%, 60% |
| Treatment coverage (ft) | 0.2–0.7, increments of 0.1 |
| Slow parasite clearance (SPC) | 5, 10, 15, 20, 25 days |
| Late parasitological failure parameter (LPF) | 1.0–0.6, increments of 0.1 |
| Relative fitness | 0.99 |
| Population size | 50,000 |
| Initial resistance allele frequency | 0.05 (nominal starting frequency) |
| Burn-in period | 2 years |
| Follow-up period | 10 years |
| Replicates per parameter combination | 10 |

The parameter sweep consists of 900 unique parameter combinations, each with 10 stochastic replicates, giving a total of 9,000 simulations.

EIR values are calibrated against target microscopy-detectable malaria prevalence in children aged 2–10 years at a reference treatment coverage of 45%.

Resistance is selectively neutral during the burn-in period, with resistance-associated effects enabled during follow-up.

### Selection coefficient

The selection coefficient is estimated by fitting a linear regression to the logit-transformed resistance allele frequency against time in years.

Where fixation or loss occurs, the regression is restricted to observations before the first occurrence of either boundary. Simulation outcomes and the number of observations used to estimate selection are recorded separately.

## Repository structure

```text
.
├── DESCRIPTION
├── NAMESPACE
├── README.md
├── R/
│   ├── calibration.R
│   ├── create_custom_drug.R
│   ├── drug_list_create_fixed.R
│   ├── estimate_selection.R
│   ├── run_simulation.R
│   └── run_simulation_group.R
├── analysis/
│   ├── 00_calibrate_eir.R
│   ├── 01_build_grid.R
│   ├── 02_submit_cluster.R
│   ├── 03_collect_results.R
│   ├── 04_visualise_results.R
│   ├── benchmark.R
│   └── archive/
├── data/
│   └── processed/
├── outputs/
│   ├── grouped_runs/
│   └── benchmark/
└── figures/
```

Reusable functions are stored in `R/`, while numbered analysis scripts define the main modelling workflow.

Preliminary SPC pilot scripts are retained in `analysis/archive/` for historical reference.

## Installation

Clone the repository and open the RStudio project file.

Install the required packages:

```r
install.packages(c("remotes", "devtools"))

install.packages(
  "hipercow",
  repos = c(
    "https://mrc-ide.r-universe.dev",
    "https://cloud.r-project.org"
  )
)

remotes::install_deps(upgrade = "never")
```

The project dependencies are listed in `DESCRIPTION`.

The parameter sweep was conducted using magenta version 1.3.8 and R version 4.4.1 on the DIDE Windows cluster. Check package versions before reproducing the simulations, as installing dependencies may retrieve newer versions.

Project functions can be loaded using:

```r
devtools::load_all()
```

## Reproducing the analysis

### 1. Calibrate EIR

```r
source("analysis/00_calibrate_eir.R")
```

Calculates EIR values corresponding to the six target prevalence levels and generates the EIR–prevalence calibration figure.

### 2. Generate the parameter grid

```r
source("analysis/01_build_grid.R")
```

Creates the 9,000-simulation parameter grid and assigns simulations to 900 groups.

Fixed random seeds and unique simulation IDs ensure consistency across submissions.

### 3. Run the parameter sweep

```r
source("analysis/02_submit_cluster.R")
```

Prepares incomplete simulation groups and configures the hipercow environment.

Simulations are submitted to the Imperial College London DIDE cluster using [hipercow](https://mrc-ide.github.io/hipercow/).

Each cluster job corresponds to one parameter combination and runs its outstanding stochastic replicates. Existing simulation files are validated and skipped to avoid unnecessary computation.

Before enabling the bulk submission command, ensure that:

- The DIDE cluster environment has been initialised and provisioned with the required packages.
- A test job has completed successfully.
- No overlapping simulation jobs are running or queued.

The submission command is intentionally commented out in the analysis script to prevent accidental duplicate submissions.

Further information on cluster configuration is available in the [DIDE cluster guide](https://mrc-ide.github.io/hipercow/articles/dide-cluster.html).

### 4. Collect simulation results

```r
source("analysis/03_collect_results.R")
```

Reads individual simulation outputs, validates recorded parameters against the original grid, estimates selection coefficients and generates a combined results table.

Missing simulation IDs and invalid simulation files are reported separately.

For large datasets, collection may be more efficient when performed on the cluster rather than across a shared network drive.

### 5. Visualise results

```r
source("analysis/04_visualise_results.R")
```

Generates heatmaps showing mean selection coefficients across epidemiological settings and resistance phenotypes.

Figures are displayed in RStudio and saved automatically to `figures/`.

## Data and outputs

Generated parameter grids and aggregated selection coefficient results are stored in `data/processed/`.

Individual simulation trajectories are stored in `outputs/grouped_runs/`, with one RDS file per simulation.

Benchmark results are stored in `outputs/benchmark/`.

Individual simulation outputs and hipercow working files are excluded from Git version control because of their size.

## Project status

- EIR calibration and parameter grid generation completed.
- Initial resistance parameter sweep in progress.
- Selection coefficient estimation and visualisation implemented.
- Primaquine parameterisation and intervention modelling planned.

## Licence

Code is provided under the [MIT licence](LICENSE.md).
