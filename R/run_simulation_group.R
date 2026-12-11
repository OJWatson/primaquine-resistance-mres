# Run all replicates for one parameter combination
run_simulation_group <- function(group_id) {

  # Load grouped parameter grid
  parameter_grid <- readRDS(
    here::here("data", "processed", "grouped_grid.rds")
  )

  job_grid <- parameter_grid[
    parameter_grid$group_id == group_id,
  ]

  stopifnot(nrow(job_grid) == 10)

  # Location of individual simulation outputs
  out_dir <- here::here("outputs", "grouped_runs")

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  n_run <- 0
  n_skipped <- 0

  for (i in seq_len(nrow(job_grid))) {

    pars <- job_grid[i, ]

    out_file <- file.path(
      out_dir,
      paste0("simulation_", pars$simulation_id, ".rds")
    )

    # Check whether an existing simulation is valid
    if (file.exists(out_file)) {

      valid <- tryCatch({

        x <- readRDS(out_file)

        is.data.frame(x) &&
          nrow(x) == 121 &&
          all(x$simulation_id == pars$simulation_id) &&
          identical(as.numeric(x$day), seq(30, 3630, 30)) &&
          all(is.finite(x$kelch13)) &&
          all(x$kelch13 >= 0 & x$kelch13 <= 1) &&
          isTRUE(all.equal(x$EIR, rep(pars$EIR, 121))) &&
          isTRUE(all.equal(x$ft, rep(pars$ft, 121))) &&
          all(x$SPC == pars$spc) &&
          isTRUE(all.equal(x$LPF, rep(pars$lpf, 121))) &&
          all(x$seed == pars$seed) &&
          all(x$fitness == pars$fitness)

      }, error = function(e) FALSE)

      if (valid) {
        n_skipped <- n_skipped + 1
        next
      }

      # Do not overwrite an invalid existing file
      stop("Invalid existing simulation: ", out_file)
    }

    # Run missing simulation
    output <- run_simulation(
      EIR = pars$EIR,
      ft = pars$ft,
      spc = pars$spc,
      lpf = pars$lpf,
      seed = pars$seed,
      N = pars$N,
      fitness = pars$fitness,
      starting_plaf = pars$starting_plaf,
      burnin_years = pars$burnin_years,
      followup_years = pars$followup_years
    )

    # Attach simulation metadata
    output$simulation_id <- pars$simulation_id
    output$target_PfPR <- pars$target_PfPR

    # Save to a temporary file first
    temp_file <- tempfile(
      tmpdir = out_dir,
      fileext = ".tmp"
    )

    saveRDS(output, temp_file)

    stopifnot(file.rename(temp_file, out_file))

    n_run <- n_run + 1
  }

  return(data.frame(
    group_id = group_id,
    simulations_run = n_run,
    simulations_skipped = n_skipped
  ))
}
