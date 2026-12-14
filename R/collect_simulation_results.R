collect_simulation_results <- function(
  test_ids = NULL,
  output_dir = here::here("outputs", "fitness_sensitivity"),
  grid_path = here::here("data", "processed", "parameter_grid.rds")
) {

  # Load the original parameter grid
  parameter_grid <- readRDS(
    grid_path
  )

  stopifnot(
    nrow(parameter_grid) > 0,
    !anyDuplicated(parameter_grid$simulation_id)
  )

  # Optionally restrict collection to a small test subset
  if (!is.null(test_ids)) {
    stopifnot(all(test_ids %in% parameter_grid$simulation_id))

    parameter_grid <- parameter_grid[
      parameter_grid$simulation_id %in% test_ids,
    ]
  }

  # Identify expected simulation files

  stopifnot(dir.exists(output_dir))

  expected_files <- file.path(
    output_dir,
    paste0(
      "simulation_",
      parameter_grid$simulation_id,
      ".rds"
    )
  )

  # Check expected filenames directly
  exists <- file.exists(expected_files)

  missing_ids <- parameter_grid$simulation_id[!exists]

  files <- expected_files[exists]
  file_ids <- parameter_grid$simulation_id[exists]

  stopifnot(length(files) > 0)

  cat("Found", length(files), "simulation files\n")
  cat("Missing simulations:", length(missing_ids), "\n")

  # Required columns in each simulation output
  required_columns <- c(
    "simulation_id",
    "seed",
    "EIR",
    "ft",
    "SPC",
    "LPF",
    "fitness",
    "target_PfPR",
    "day",
    "kelch13",
    "initial_frequency"
  )

  # Prepare storage
  results <- vector("list", length(files))
  errors <- vector("list", length(files))

  grid_rows <- match(
    file_ids,
    parameter_grid$simulation_id
  )

  # Read, validate and summarise each simulation
  for (i in seq_along(files)) {

    result <- tryCatch({

      x <- readRDS(files[i])
      expected <- parameter_grid[grid_rows[i], ]

      # Validate structure and required columns
      stopifnot(
        is.data.frame(x),
        all(required_columns %in% names(x)),
        nrow(x) == 121
      )

      # Validate simulation parameters and outputs
      stopifnot(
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
        initial_frequency = dplyr::first(
          x$initial_frequency
        ),
        final_frequency = dplyr::last(x$kelch13),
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
  selection_results <- dplyr::bind_rows(results)

  stopifnot(nrow(selection_results) > 0)

  # Join original simulation parameters
  selection_results <- selection_results %>%
    dplyr::left_join(
      parameter_grid,
      by = "simulation_id"
    ) %>%
    dplyr::rename(
      SPC = spc,
      LPF = lpf
    ) %>%
    dplyr::arrange(simulation_id)

  # Combine validation errors
  invalid_results <- dplyr::bind_rows(
    data.frame(
      simulation_id = integer(),
      error = character()
    ),
    dplyr::bind_rows(errors)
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
  print(dplyr::count(selection_results, outcome))

  cat(
    "Missing selection coefficients:",
    sum(is.na(selection_results$selection_coefficient)),
    "\n"
  )

  cat("Missing simulations:", length(missing_ids), "\n")
  cat("Invalid simulations:", nrow(invalid_results), "\n")

  cat(
    "Collected", nrow(selection_results),
    "of", nrow(parameter_grid), "simulations\n"
  )

  # Return results without overwriting existing files
  return(list(
    selection_results = selection_results,
    missing_ids = missing_ids,
    invalid_results = invalid_results
  ))
}
