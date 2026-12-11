devtools::load_all()

library(hipercow)
library(dplyr)

# Load grouped parameter grid
grouped_grid <- readRDS(
  here::here("data", "processed", "grouped_grid.rds")
)

# Check parameter grid structure
stopifnot(
  nrow(grouped_grid) == 9000,
  !anyDuplicated(grouped_grid$simulation_id),
  n_distinct(grouped_grid$group_id) == 900,
  all(table(grouped_grid$group_id) == 10)
)

# Identify existing simulation files
files <- list.files(
  here::here("outputs", "grouped_runs"),
  pattern = "^simulation_[0-9]+\\.rds$"
)

# Extract completed simulation IDs
completed_ids <- as.integer(
  sub("^simulation_([0-9]+)\\.rds$", "\\1", files)
)

stopifnot(
  !anyDuplicated(completed_ids),
  all(completed_ids %in% grouped_grid$simulation_id)
)

# Calculate progress for each parameter combination
group_progress <- grouped_grid %>%
  mutate(
    is_complete = simulation_id %in% completed_ids
  ) %>%
  group_by(group_id) %>%
  summarise(
    completed = sum(is_complete),
    missing = sum(!is_complete),
    .groups = "drop"
  )

# Identify groups requiring further simulations
remaining_groups <- group_progress %>%
  filter(missing > 0) %>%
  select(group_id) %>%
  as.data.frame()

# Report simulation progress
cat("Total simulations:", nrow(grouped_grid), "\n")
cat("Existing simulation files:", length(completed_ids), "\n")
cat("Remaining simulations:", sum(group_progress$missing), "\n")
cat("Remaining groups:", nrow(remaining_groups), "\n")

# Configure cluster environment
hipercow_environment_create(
  name = "default",
  packages = c("magenta", "here"),
  sources = c(
    "R/create_custom_drug.R",
    "R/drug_list_create_fixed.R",
    "R/run_simulation.R",
    "R/run_simulation_group.R"
  )
)

# Test the cluster environment using a completed group
# Uncomment to submit the test job

# test_id <- task_create_expr(run_simulation_group(3))
# print(test_id)

# Submit remaining groups
# Only uncomment after successful validation and confirming
# that no overlapping simulation jobs are active

# sweep <- task_create_bulk_expr(
#   run_simulation_group(group_id),
#   remaining_groups,
#   bundle_name = "parameter_sweep_remaining"
# )
