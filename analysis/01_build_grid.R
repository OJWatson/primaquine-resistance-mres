# Build the parameter grid: 6 EIR x 6 ft x 5 SPC x 5 LPF = 900 parameter
# sets, each with 10 seeds (9000 simulations). Saves
# data/processed/parameter_grid.rds.

eir_calibration <- readRDS(here::here("data", "processed", "eir_calibration.rds"))

set.seed(123)
seeds <- sample.int(1e9, size = 10)

parameter_grid <- expand.grid(
  EIR = eir_calibration$EIR,
  ft = seq(0.2, 0.7, by = 0.1),
  spc = c(5, 10, 15, 20, 25),
  lpf = seq(1, 0.6, by = -0.1),
  seed = seeds
)

# Fixed simulation settings
parameter_grid$N <- 50000
parameter_grid$fitness <- 0.99
parameter_grid$burnin_years <- 2
parameter_grid$followup_years <- 10
parameter_grid$starting_plaf <- 0.05

parameter_grid$target_PfPR <- eir_calibration$target_PfPR[
  match(parameter_grid$EIR, eir_calibration$EIR)
]

# One cluster job per parameter set, running all of its seeds
parameter_grid$group_id <- match(
  interaction(parameter_grid[c("EIR", "ft", "spc", "lpf")], drop = TRUE),
  unique(interaction(parameter_grid[c("EIR", "ft", "spc", "lpf")], drop = TRUE))
)
parameter_grid$simulation_id <- seq_len(nrow(parameter_grid))

stopifnot(
  nrow(parameter_grid) == 9000,
  max(parameter_grid$group_id) == 900,
  all(table(parameter_grid$group_id) == 10)
)

saveRDS(parameter_grid, here::here("data", "processed", "parameter_grid.rds"))
