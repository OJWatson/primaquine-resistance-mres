benchmark_simulations <- function(N = 5000) {

  # Verify corrected Magenta version
  stopifnot(
    identical(
      packageDescription("magenta")[["RemoteSha"]],
      "05c17231557b81aae38e6570eb817a0a8cf72069"
    )
  )

  params <- list(
    EIR = 7.8846352,
    ft = 0.4,
    spc = 15,
    lpf = 0.8,
    seed = 161401295,
    N = N,
    fitness = 0.99,
    starting_plaf = 0.05,
    burnin_years = 2,
    followup_years = 10
  )

  original_time <- system.time({
    original <- do.call(run_simulation, params)
  })

  gc()

  efficient_time <- system.time({
    efficient <- do.call(run_simulation_efficient, params)
  })

  stopifnot(
    identical(original$day, efficient$day),
    nrow(original) == nrow(efficient)
  )

  list(
    original = original,
    efficient = efficient,

    comparison = list(
      n_original = nrow(original),
      n_efficient = nrow(efficient),

      initial_frequency_identical = identical(
        original$initial_frequency,
        efficient$initial_frequency
      ),

      trajectories_identical = identical(
        original$kelch13,
        efficient$kelch13
      ),

      max_frequency_difference = max(abs(
        original$kelch13 - efficient$kelch13
      )),

      original_elapsed_seconds = unname(
        original_time["elapsed"]
      ),

      efficient_elapsed_seconds = unname(
        efficient_time["elapsed"]
      ),

      outputs_equal = all.equal(original, efficient)
    )
  )
}
