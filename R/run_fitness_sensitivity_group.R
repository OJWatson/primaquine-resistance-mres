run_fitness_sensitivity_group <- function(group_id) {

  # Verify corrected Magenta version
  stopifnot(
    identical(
      packageDescription("magenta")[["RemoteSha"]],
      "05c17231557b81aae38e6570eb817a0a8cf72069"
    )
  )

  # Load grouped parameter grid
  groups <- readRDS(
    "data/processed/fitness_sensitivity_grouped.rds"
  )

  group <- groups[[group_id]]

  stopifnot(nrow(group) == 10)

  # Create separate output directory
  dir.create(
    "outputs/fitness_sensitivity",
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (i in seq_len(nrow(group))) {

    p <- group[i, ]

    output_file <- file.path(
      "outputs/fitness_sensitivity",
      paste0("simulation_", p$simulation_id, ".rds")
    )

    # Skip simulations already completed
    if (file.exists(output_file)) {
      next
    }

    result <- run_simulation_efficient(
      EIR = p$EIR,
      ft = p$ft,
      spc = p$spc,
      lpf = p$lpf,
      seed = p$seed,
      N = p$N,
      fitness = p$fitness,
      starting_plaf = p$starting_plaf,
      burnin_years = p$burnin_years,
      followup_years = p$followup_years
    )

    result$simulation_id <- p$simulation_id
    result$target_PfPR <- p$target_PfPR

    stopifnot(
      nrow(result) == 121,
      all(is.finite(result$kelch13)),
      all(result$kelch13 >= 0),
      all(result$kelch13 <= 1)
    )

    # Save each simulation individually
    temp_file <- paste0(output_file, ".tmp")

    saveRDS(result, temp_file)

    stopifnot(file.rename(temp_file, output_file))

    rm(result)
    gc()
  }

  return(group_id)
}
