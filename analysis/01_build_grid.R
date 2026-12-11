devtools::load_all()
library(dplyr)

# Load calibrated EIR values
eir_calibration <- readRDS(
  here::here("data", "processed", "eir_calibration.rds")
)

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

# Check the parameter grid
stopifnot(
  nrow(parameter_grid) == 9000,
  !anyDuplicated(parameter_grid$simulation_id)
)

# Save the parameter grid only if consistent with existing grid
grid_path <- here::here("data", "processed", "parameter_grid.rds")

if (file.exists(grid_path)) {
  existing_grid <- readRDS(grid_path)

  stopifnot(identical(existing_grid, parameter_grid))
}

saveRDS(parameter_grid, grid_path)

# Group simulations by parameter combination
grouped_grid <- parameter_grid %>%
  group_by(EIR, ft, spc, lpf) %>%
  mutate(group_id = cur_group_id()) %>%
  ungroup()

# Check that there are 900 groups with 10 replicates each
stopifnot(
  n_distinct(grouped_grid$group_id) == 900,
  all(table(grouped_grid$group_id) == 10)
)

# Define grouped grid output path
grouped_grid_path <- here::here(
  "data", "processed", "grouped_grid.rds"
)

# Protect existing group assignments
if (file.exists(grouped_grid_path)) {
  existing_grouped_grid <- readRDS(grouped_grid_path)

  stopifnot(identical(existing_grouped_grid, grouped_grid))
}

# Save grouped parameter grid
saveRDS(grouped_grid, grouped_grid_path)
