library(hipercow)
library(dplyr)

source("R/estimate_selection.R")

# Load the parameter grid
parameter_grid <- readRDS("data/parameter_grid.rds")

# Identify all Week 2 bundles
bundle_names <- hipercow_bundle_list()$name

bundle_names <- bundle_names[
  startsWith(bundle_names, "week2_")
]

# Collect successful simulations from the cluster
all_results <- list()

for (bundle_name in bundle_names) {

  bundle <- hipercow_bundle_load(bundle_name)

  statuses <- hipercow_bundle_status(bundle)

  successful_ids <- bundle$ids[statuses == "success"]

  for (id in successful_ids) {

    all_results[[id]] <- task_result(id)

  }
}

# Collect individual results from grouped jobs
grouped_files <- list.files(
  "outputs/grouped_runs",
  pattern = "\\.rds$",
  full.names = TRUE
)

grouped_results <- lapply(
  grouped_files,
  function(file) {
    tryCatch(
      readRDS(file),
      error = function(e) NULL
    )
  }
)

# Combine completed jobs and individual grouped results
simulation_results <- bind_rows(
  all_results,
  grouped_results
)

# Check that some results are available
stopifnot(nrow(simulation_results) > 0)

# Remove duplicated monthly observations
simulation_results <- simulation_results %>%
  distinct(simulation_id, day, .keep_all = TRUE)

# Calculate one selection coefficient per simulation
selection_results <- simulation_results %>%
  group_by(
    simulation_id,
    EIR,
    target_PfPR,
    ft,
    SPC,
    LPF,
    seed,
    fitness
  ) %>%
  summarise(
    initial_frequency = first(initial_frequency),
    final_frequency = kelch13[which.max(day)],
    selection_coefficient = estimate_selection(day, kelch13),
    .groups = "drop"
  ) %>%
  arrange(simulation_id)

# Check for duplicate simulation IDs
stopifnot(!anyDuplicated(selection_results$simulation_id))

# Save the selection coefficient results
saveRDS(
  selection_results,
  "data/selection_results.rds"
)

# Report progress
cat(
  "Collected", nrow(selection_results),
  "of", nrow(parameter_grid), "simulations\n"
)

print(selection_results, width = Inf)
