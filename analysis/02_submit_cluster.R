library(hipercow)

# Load parameter grid
parameter_grid <- readRDS("data/parameter_grid.rds")

# Select first six simulations for testing
test_grid <- parameter_grid[1:6, ]

# Function to run one simulation on the cluster
run_cluster <- function(
    EIR, ft, spc, lpf, seed, N, fitness,
    burnin_years, followup_years, starting_plaf,
    target_PfPR, simulation_id
) {

  source("R/run_simulation.R")

  output <- run_simulation(
    EIR = EIR,
    ft = ft,
    spc = spc,
    lpf = lpf,
    seed = seed,
    N = N,
    fitness = fitness,
    starting_plaf = starting_plaf,
    burnin_years = burnin_years,
    followup_years = followup_years
  )

  # Attach simulation metadata
  output$simulation_id <- simulation_id
  output$target_PfPR <- target_PfPR

  return(output)
}

# Submit six test simulations
test_bundle <- task_create_bulk_call(
  fn = run_cluster,
  data = test_grid,
  bundle_name = "week2_test"
)

# Select extreme parameter combinations
extreme_grid <- subset(
  parameter_grid,
  ft == max(ft) &
    spc == 25 &
    lpf == min(lpf) &
    seed == parameter_grid$seed[1]
)

# Submit extreme simulations to the cluster
extreme_bundle <- task_create_bulk_call(
  fn = run_cluster,
  data = extreme_grid,
  bundle_name = "week2_extreme"
)

# Select the first replicate of every parameter combination
first_replicate_grid <- subset(
  parameter_grid,
  seed == parameter_grid$seed[1]
)

# Exclude the 12 simulations already submitted
first_replicate_grid <- subset(
  first_replicate_grid,
  !simulation_id %in% c(1:6, 895:900)
)

# Check the number of simulations
stopifnot(nrow(first_replicate_grid) == 888)

dim(first_replicate_grid)

# Submit remaining simulations from the first replicate
first_replicate_bundle <- task_create_bulk_call(
  fn = run_cluster,
  data = first_replicate_grid,
  bundle_name = "week2_replicate1"
)

# Load the full parameter grid
parameter_grid <- readRDS("data/parameter_grid.rds")

# Select the remaining nine replicates
remaining_grid <- subset(
  parameter_grid,
  seed != parameter_grid$seed[1]
)

# Check the number of remaining simulations
stopifnot(nrow(remaining_grid) == 8100)

dim(remaining_grid)

# Group simulations by parameter combination
library(dplyr)

remaining_grid <- remaining_grid %>%
  group_by(EIR, ft, spc, lpf) %>%
  mutate(group_id = cur_group_id()) %>%
  ungroup()

# Check that every group contains nine replicates
stopifnot(all(table(remaining_grid$group_id) == 9))

# Create one row per cluster job
group_grid <- data.frame(
  group_id = unique(remaining_grid$group_id)
)

# Save grouped parameter grid
saveRDS(remaining_grid, "data/remaining_grid.rds")

dim(group_grid)

# Function to run a group of nine simulations
run_cluster_group <- function(group_id) {

  source("R/run_simulation.R")

  remaining_grid <- readRDS("data/remaining_grid.rds")

  # Select the nine simulations for this group
  job_grid <- remaining_grid[
    remaining_grid$group_id == group_id,
  ]

  results <- vector("list", nrow(job_grid))

  # Create folder for individual simulation checkpoints
  dir.create(
    "outputs/grouped_runs",
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Run each replicate sequentially
  for (i in seq_len(nrow(job_grid))) {

    params <- job_grid[i, ]

    output <- run_simulation(
      EIR = params$EIR,
      ft = params$ft,
      spc = params$spc,
      lpf = params$lpf,
      seed = params$seed,
      N = params$N,
      fitness = params$fitness,
      starting_plaf = params$starting_plaf,
      burnin_years = params$burnin_years,
      followup_years = params$followup_years
    )

    # Attach simulation metadata
    output$simulation_id <- params$simulation_id
    output$target_PfPR <- params$target_PfPR

    # Save each simulation immediately
    saveRDS(
      output,
      file.path(
        "outputs/grouped_runs",
        paste0("simulation_", params$simulation_id, ".rds")
      )
    )

    results[[i]] <- output
  }

  # Combine all nine simulation results
  return(do.call(rbind, results))
}

# Exclude the grouped test job
remaining_group_grid <- group_grid[-1, , drop = FALSE]

# Check the number of remaining jobs
stopifnot(nrow(remaining_group_grid) == 899)

dim(remaining_group_grid)

# Submit all remaining grouped simulations
remaining_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = remaining_group_grid,
  bundle_name = "week2_remaining"
)

# Submit first batch of grouped simulations
batch1_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch1_grid,
  bundle_name = "week2_batch1"
)

# Select the next 100 grouped jobs
batch2_grid <- remaining_group_grid[101:200, , drop = FALSE]

# Submit Batch 2
batch2_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch2_grid,
  bundle_name = "week2_batch2"
)

# Select the next 100 grouped jobs
batch3_grid <- remaining_group_grid[201:300, , drop = FALSE]

# Submit Batch 3
batch3_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch3_grid,
  bundle_name = "week2_batch3"
)

# Select the next 100 grouped jobs
batch4_grid <- remaining_group_grid[301:400, , drop = FALSE]

# Submit Batch 4
batch4_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch4_grid,
  bundle_name = "week2_batch4"
)

# Select the next 100 grouped jobs
batch5_grid <- remaining_group_grid[401:500, , drop = FALSE]

# Submit Batch 5
batch5_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch5_grid,
  bundle_name = "week2_batch5"
)

# Select the next 100 grouped jobs
batch6_grid <- remaining_group_grid[501:600, , drop = FALSE]

# Submit Batch 6
batch6_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch6_grid,
  bundle_name = "week2_batch6"
)

# Select the next 100 grouped jobs
batch7_grid <- remaining_group_grid[601:700, , drop = FALSE]

# Submit Batch 7
batch7_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch7_grid,
  bundle_name = "week2_batch7"
)

# Select the next 100 grouped jobs
batch8_grid <- remaining_group_grid[701:800, , drop = FALSE]

# Submit Batch 8
batch8_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch8_grid,
  bundle_name = "week2_batch8"
)

# Select the final 99 grouped jobs
batch9_grid <- remaining_group_grid[801:899, , drop = FALSE]

# Submit Batch 9
batch9_bundle <- task_create_bulk_call(
  fn = run_cluster_group,
  data = batch9_grid,
  bundle_name = "week2_batch9"
)
