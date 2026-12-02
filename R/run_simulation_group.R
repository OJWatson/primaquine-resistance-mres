#' Run every replicate of one parameter set (one cluster job)
#'
#' Saves each simulation to `outputs/simulations/simulation_<id>.rds` as soon
#' as it finishes, and skips simulations already saved, so a job that dies can
#' be resubmitted without redoing finished runs.
#'
#' @param group_id Parameter set to run (column `group_id` of the grid)
#'
#' @return Number of simulations run (invisibly)
run_simulation_group <- function(group_id) {
  parameter_grid <- readRDS(here::here("data", "processed", "parameter_grid.rds"))
  job_grid <- parameter_grid[parameter_grid$group_id == group_id, ]

  out_dir <- here::here("outputs", "simulations")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  n_run <- 0
  for (i in seq_len(nrow(job_grid))) {
    pars <- job_grid[i, ]
    out_file <- file.path(out_dir, paste0("simulation_", pars$simulation_id, ".rds"))
    if (file.exists(out_file)) {
      next
    }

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
    output$simulation_id <- pars$simulation_id

    saveRDS(output, out_file)
    n_run <- n_run + 1
  }

  invisible(n_run)
}
