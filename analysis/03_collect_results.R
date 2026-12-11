devtools::load_all()

library(dplyr)

# Load original parameter grid
parameter_grid <- readRDS(
  here::here("data", "processed", "parameter_grid.rds")
)

stopifnot(!anyDuplicated(parameter_grid$simulation_id))

# Identify individual simulation files
files <- list.files(
  here::here("outputs", "grouped_runs"),
  pattern = "^simulation_[0-9]+\\.rds$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

# Extract simulation IDs from filenames
file_ids <- as.integer(
  sub("^simulation_([0-9]+)\\.rds$", "\\1", basename(files))
)

stopifnot(
  !anyDuplicated(file_ids),
  all(file_ids %in% parameter_grid$simulation_id)
)

# Identify missing simulations
missing_ids <- setdiff(
  parameter_grid$simulation_id,
  file_ids
)

cat("Found", length(files), "simulation files\n")
cat("Missing simulations:", length(missing_ids), "\n")

# Prepare storage for results
results <- vector("list", length(files))
errors <- vector("list", length(files))

# Match each file to its expected parameters
grid_rows <- match(file_ids, parameter_grid$simulation_id)

# Read, validate and summarise each simulation
for (i in seq_along(files)) {

  result <- tryCatch({

    x <- readRDS(files[i])
    expected <- parameter_grid[grid_rows[i], ]

    # Validate output structure
    stopifnot(
      is.data.frame(x),
      nrow(x) == 121,
      all(x$simulation_id == expected$simulation_id),
      all(x$seed == expected$seed),
      all(x$EIR == expected$EIR),
      all(x$ft == expected$ft),
      all(x$SPC == expected$spc),
      all(x$LPF == expected$lpf),
      all(x$fitness == expected$fitness),
      all(x$target_PfPR == expected$target_PfPR),
      identical(
        as.numeric(x$day),
        seq(30, 3630, 30)
      ),
      all(is.finite(x$kelch13)),
      all(x$kelch13 >= 0 & x$kelch13 <= 1),
      all(is.finite(x$initial_frequency)),
      all(x$initial_frequency >= 0 &
            x$initial_frequency <= 1),
      length(unique(x$initial_frequency)) == 1
    )

    # Identify first occurrence of fixation or loss
    boundary_index <- match(
      TRUE,
      x$kelch13 %in% c(0, 1)
    )

    # Record simulation outcome
    outcome <- if (is.na(boundary_index)) {
      "segregating"
    } else if (x$kelch13[boundary_index] == 0) {
      "lost"
    } else {
      "fixed"
    }

    # Number of observations before fixation or loss
    n_observations <- if (is.na(boundary_index)) {
      nrow(x)
    } else {
      boundary_index - 1L
    }

    # Calculate selection coefficient
    data.frame(
      simulation_id = expected$simulation_id,
      initial_frequency = first(x$initial_frequency),
      final_frequency = last(x$kelch13),
      outcome = outcome,
      boundary_day = x$day[boundary_index],
      n_observations = n_observations,
      selection_coefficient = estimate_selection(
        x$day,
        x$kelch13
      )
    )

  }, error = function(e) {

    errors[[i]] <<- data.frame(
      simulation_id = file_ids[i],
      error = conditionMessage(e)
    )

    NULL
  })

  results[i] <- list(result)

  # Report progress every 100 files
  if (i %% 100 == 0 || i == length(files)) {
    cat(
      "Processed", i, "of", length(files),
      "files (",
      round(100 * i / length(files), 1),
      "%)\n"
    )

    flush.console()
  }
}

# Combine validated simulation summaries
selection_results <- bind_rows(results)

stopifnot(nrow(selection_results) > 0)

# Join original simulation parameters
selection_results <- selection_results %>%
  left_join(parameter_grid, by = "simulation_id") %>%
  rename(
    SPC = spc,
    LPF = lpf
  ) %>%
  arrange(simulation_id)

# Combine validation errors
invalid_results <- bind_rows(
  data.frame(
    simulation_id = integer(),
    error = character()
  ),
  bind_rows(errors)
)

# Check final results
stopifnot(
  !anyDuplicated(selection_results$simulation_id),
  nrow(selection_results) +
    length(missing_ids) +
    nrow(invalid_results) ==
    nrow(parameter_grid)
)

# Report outcomes
print(count(selection_results, outcome))

cat(
  "Missing selection coefficients:",
  sum(is.na(selection_results$selection_coefficient)),
  "\n"
)

cat("Missing simulations:", length(missing_ids), "\n")
cat("Invalid simulations:", nrow(invalid_results), "\n")

# Save selection results
saveRDS(
  selection_results,
  here::here(
    "data", "processed", "selection_results_revised.rds"
  )
)

# Save missing simulation IDs
saveRDS(
  missing_ids,
  here::here(
    "data", "processed", "missing_simulation_ids.rds"
  )
)

# Save validation errors
saveRDS(
  invalid_results,
  here::here(
    "data", "processed", "invalid_simulations.rds"
  )
)

cat(
  "Collected", nrow(selection_results),
  "of", nrow(parameter_grid), "simulations\n"
)
