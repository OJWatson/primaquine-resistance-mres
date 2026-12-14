library(hipercow)
library(dplyr)

# Expected Magenta commit
expected_sha <- "05c17231557b81aae38e6570eb817a0a8cf72069"

# Load grouped parameter grid
grouped_grid <- readRDS(
  here::here("data", "processed", "grouped_grid.rds")
)

# Validate parameter grid
stopifnot(
  nrow(grouped_grid) == 9000,
  !anyDuplicated(grouped_grid$simulation_id),
  n_distinct(grouped_grid$group_id) == 900,
  all(table(grouped_grid$group_id) == 10)
)

# Identify completed simulations
output_dir <- here::here("outputs", "fitness_sensitivity")

files <- list.files(
  output_dir,
  pattern = "^simulation_[0-9]+\\.rds$"
)

completed_ids <- as.integer(
  sub("^simulation_([0-9]+)\\.rds$", "\\1", files)
)

stopifnot(
  !anyDuplicated(completed_ids),
  all(completed_ids %in% grouped_grid$simulation_id)
)

# Calculate simulation progress
group_progress <- grouped_grid %>%
  mutate(is_complete = simulation_id %in% completed_ids) %>%
  group_by(group_id, target_PfPR) %>%
  summarise(
    completed = sum(is_complete),
    missing = sum(!is_complete),
    .groups = "drop"
  )

# Identify groups requiring further simulations
remaining_groups <- group_progress %>%
  filter(missing > 0)

# Separate groups according to memory requirements
groups_8gb <- remaining_groups %>%
  filter(target_PfPR <= 0.27) %>%
  select(group_id) %>%
  as.data.frame()

groups_16gb <- remaining_groups %>%
  filter(target_PfPR > 0.27) %>%
  select(group_id) %>%
  as.data.frame()

# Report simulation progress
cat("Total simulations:", nrow(grouped_grid), "\n")
cat("Existing simulation files:", length(completed_ids), "\n")
cat("Remaining simulations:", sum(group_progress$missing), "\n")
cat("Remaining groups:", nrow(remaining_groups), "\n")
cat("Groups requiring 8 GB:", nrow(groups_8gb), "\n")
cat("Groups requiring 16 GB:", nrow(groups_16gb), "\n")

# Load group simulation function
source(here::here("R", "run_parameter_sweep_group.R"))

# CLUSTER CONFIGURATION
# Before submission, ensure the cluster environment uses
# rubysaville05/magenta at the expected commit specified above.
#
# hipercow_environment_create(
#   name = "parameter_sweep",
#   packages = c("magenta", "here"),
#   sources = c(
#     "R/create_custom_drug.R",
#     "R/drug_list_create_fixed.R",
#     "R/run_simulation_efficient.R",
#     "R/run_parameter_sweep_group.R"
#   )
# )

# TEST SUBMISSION
# Only uncomment after configuring the cluster environment.
#
# test_id <- task_create_call(
#   fn = run_parameter_sweep_group,
#   args = list(group_id = groups_8gb$group_id[1]),
#   environment = "parameter_sweep",
#   driver = "dide-windows",
#   resources = hipercow_resources(
#     cores = 1L,
#     memory_per_process = "8G"
#   )
# )

# FULL SWEEP SUBMISSION
# Only uncomment after successful test validation and
# confirming no overlapping cluster jobs are active.
#
# if (nrow(groups_8gb) > 0) {
#   sweep_8gb <- task_create_bulk_call(
#     fn = run_parameter_sweep_group,
#     data = groups_8gb,
#     environment = "parameter_sweep",
#     bundle_name = "parameter_sweep_8gb",
#     driver = "dide-windows",
#     resources = hipercow_resources(
#       cores = 1L,
#       memory_per_process = "8G"
#     )
#   )
# }
#
# if (nrow(groups_16gb) > 0) {
#   sweep_16gb <- task_create_bulk_call(
#     fn = run_parameter_sweep_group,
#     data = groups_16gb,
#     environment = "parameter_sweep",
#     bundle_name = "parameter_sweep_16gb",
#     driver = "dide-windows",
#     resources = hipercow_resources(
#       cores = 1L,
#       memory_per_process = "16G"
#     )
#   )
# }
