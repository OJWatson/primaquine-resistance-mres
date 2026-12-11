library(hipercow)
library(dplyr)

source("R/estimate_selection.R")

# Load original parameter grid
parameter_grid <- readRDS("data/parameter_grid.rds")

# Collect results from individual cluster jobs only
bundle_names <- c(
  "week2_test",
  "week2_extreme",
  "week2_replicate1",
  "week2_recovery_test"
)

all_results <- list()

for (bundle_name in bundle_names) {

  cat("Collecting:", bundle_name, "\n")

  bundle <- hipercow_bundle_load(bundle_name)

  statuses <- hipercow_bundle_status(bundle)

  successful_ids <- bundle$ids[statuses == "success"]

  for (id in successful_ids) {

    result <- tryCatch(
      task_result(id),
      error = function(e) {
        cat("Unable to retrieve task:", id, "\n")
        return(NULL)
      }
    )

    if (!is.null(result)) {
      all_results[[id]] <- result
    }
  }
}

# Collect individual checkpoint files from grouped jobs
grouped_files <- list.files(
  "outputs/grouped_runs",
  pattern = "\\.rds$",
  full.names = TRUE
)

cat("Reading", length(grouped_files), "checkpoint files\n")

grouped_results <- lapply(
  grouped_files,
  function(file) {
    tryCatch(
      readRDS(file),
      error = function(e) NULL
    )
  }
)

# Combine all individual simulation outputs
simulation_results <- bind_rows(
  c(unname(all_results), grouped_results)
)

stopifnot(nrow(simulation_results) > 0)

# Remove any duplicate observations
simulation_results <- simulation_results %>%
  distinct(simulation_id, day, .keep_all = TRUE)

cat("Calculating selection coefficients\n")

# Estimate selection coefficient for each simulation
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

# Save results
saveRDS(
  selection_results,
  "data/selection_results.rds"
)

# Report progress
cat(
  "Collected",
  nrow(selection_results),
  "of",
  nrow(parameter_grid),
  "simulations\n"
)

print(selection_results, width = Inf)
