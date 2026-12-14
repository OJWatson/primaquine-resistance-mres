library(dplyr)
library(here)

# Load required functions
source(here("R", "estimate_selection.R"))
source(here("R", "collect_simulation_results.R"))

# Collect and validate simulation outputs
collection <- collect_simulation_results(
  output_dir = here("outputs", "fitness_sensitivity"),
  grid_path = here("data", "processed", "parameter_grid.rds")
)

selection_results <- collection$selection_results

# Confirm all simulations are valid
stopifnot(
  nrow(selection_results) == 9000,
  length(collection$missing_ids) == 0,
  nrow(collection$invalid_results) == 0,
  !anyDuplicated(selection_results$simulation_id),
  all(is.finite(selection_results$selection_coefficient))
)

# Save validated results
saveRDS(
  selection_results,
  here("data", "processed", "selection_results_corrected.rds")
)

saveRDS(
  collection,
  here("data", "processed", "full_corrected_collection.rds")
)

# Summarise selection coefficients
summary(selection_results$selection_coefficient)

# Summarise resistance outcomes
count(selection_results, outcome)
