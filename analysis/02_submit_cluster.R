# Run the grid on the DIDE cluster with hipercow, one job per parameter set
# (10 seeds each). Run from a copy of the project on the Malaria share.
# Each simulation saves to outputs/simulations/ as it finishes.

library(hipercow)

# One-off setup. magenta needs compiling, and the cluster's default R has no
# Rtools, so use R 4.5.3.
hipercow_init(driver = "dide-windows", r_version = "4.5.3")
hipercow_provision()
hipercow_environment_create(sources = c(
  "R/run_simulation.R",
  "R/run_simulation_group.R"
))

parameter_grid <- readRDS(here::here("data", "processed", "parameter_grid.rds"))
groups <- data.frame(group_id = sort(unique(parameter_grid$group_id)))

# Test one job first and check how long it takes
test_id <- task_create_expr(run_simulation_group(1))
task_wait(test_id)
task_status(test_id)
task_info(test_id)$times

# Submit everything. Groups whose simulations are all saved finish at once,
# so this is also how to rerun failed jobs.
sweep <- task_create_bulk_expr(
  run_simulation_group(group_id),
  groups,
  bundle_name = "parameter_sweep"
)

hipercow_bundle_status(sweep)
