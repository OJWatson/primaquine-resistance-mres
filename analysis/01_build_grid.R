# Load calibrated EIR values
eir_calibration <- readRDS("data/eir_calibration.rds")

# Define parameter values
eir_values <- eir_calibration$EIR
ft_values <- seq(0.2, 0.7, by = 0.1)
spc_values <- c(5, 10, 15, 20, 25)
lpf_values <- seq(1, 0.6, by = -0.1)

# Generate 10 reproducible seeds
set.seed(123)

seeds <- sample.int(1e9, size = 10)

# Create all parameter combinations
parameter_grid <- expand.grid(
  EIR = eir_values,
  ft = ft_values,
  spc = spc_values,
  lpf = lpf_values,
  seed = seeds
)

# Add fixed simulation parameters
parameter_grid$N <- 50000
parameter_grid$fitness <- 0.99
parameter_grid$burnin_years <- 2
parameter_grid$followup_years <- 10
parameter_grid$starting_plaf <- 0.05

# Add calibrated malaria prevalence
parameter_grid$target_PfPR <- eir_calibration$target_PfPR[
  match(parameter_grid$EIR, eir_calibration$EIR)
]

# Give each simulation a unique ID
parameter_grid$simulation_id <- seq_len(nrow(parameter_grid))

# Check the number of simulations
stopifnot(nrow(parameter_grid) == 9000)

# Save the parameter grid
saveRDS(
  parameter_grid,
  "data/parameter_grid.rds"
)

