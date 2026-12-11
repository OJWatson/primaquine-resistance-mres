library(magenta)

source("R/create_custom_drug.R")
source("R/drug_list_create_fixed.R")

run_simulation <- function(
    EIR,
    ft,
    spc,
    lpf,
    seed,
    N = 50000,
    fitness = 0.99,
    starting_plaf = 0.05,
    burnin_years = 2,
    followup_years = 10
) {

  # Create custom drug
  drug <- create_custom_drug(
    spc = spc,
    lpf = lpf
  )

  # Create drug list with resistance disabled
  drugs <- drug_list_create_fixed(
    resistance_flag = FALSE,
    number_of_resistance_loci = 1,
    artemisinin_loci = 0,
    cost_of_resistance = fitness,
    drugs = list(drug)
  )

  # Two-year burn-in
  burnin <- magenta::pipeline(
    EIR = EIR,
    ft = ft,
    N = N,
    years = burnin_years,
    num_loci = 1,
    plaf = starting_plaf,
    drug_list = drugs,
    full_save = TRUE,
    seed = seed
  )

  # Check resistance is disabled during burn-in
  stopifnot(
    isFALSE(burnin$parameters_List$g_resistance_flag)
  )

  # Function to calculate resistance allele frequency
  get_k13 <- function(state) {

    barcodes <- state$populations_event_and_strains_List$
      Strain_barcode_vectors

    strains <- unlist(barcodes, recursive = FALSE)

    if (length(strains) == 0) {
      return(NA_real_)
    }

    # Check that there is only one locus
    stopifnot(
      all(vapply(strains, length, integer(1)) == 1L)
    )

    mean(vapply(
      strains,
      function(x) as.numeric(x[1]),
      numeric(1)
    ))
  }

  # Calculate resistance frequency after burn-in
  initial_frequency <- get_k13(burnin)

  # Enable resistance selection
  state <- burnin

  state$parameters_List$g_resistance_flag <- TRUE
  state$saved_inputs$drug_list$resistance_flag <- TRUE
  state$parameters_List$g_dur_SPC <- spc

  # Temporarily save the population state
  state_file <- tempfile(fileext = ".rds")
  saveRDS(state, state_file)

  on.exit(unlink(state_file), add = TRUE)

  # Ten-year resistance simulation
  result <- magenta::pipeline(
    saved_state_path = state_file,
    EIR = EIR,
    ft = ft,
    N = N,
    num_loci = 1,
    plaf = starting_plaf,
    years = followup_years,
    update_length = 30,
    update_save = TRUE,
    human_update_save = TRUE,
    full_update_save = TRUE,
    summary_saves_only = FALSE,
    seed = seed
  )

  # Extract saved population states
  # Exclude the final object, which contains loggers
  states <- result[1:(length(result) - 1)]

  # Check resistance is enabled
  stopifnot(
    length(states) > 1,
    all(vapply(states, function(x) {
      !is.null(x$populations_event_and_strains_List) &&
        isTRUE(x$parameters_List$g_resistance_flag) &&
        x$parameters_List$g_dur_SPC == spc
    }, logical(1)))
  )

  # Extract simulation days
  days <- vapply(
    states,
    function(x) as.numeric(x$parameters_List$g_current_time),
    numeric(1)
  )

  # Express time relative to the end of burn-in
  days <- days - burnin$parameters_List$g_current_time

  # Extract resistance allele frequencies
  frequency <- data.frame(
    seed = seed,
    EIR = EIR,
    ft = ft,
    SPC = spc,
    LPF = lpf,
    fitness = fitness,
    initial_frequency = initial_frequency,
    day = days,
    kelch13 = vapply(states, get_k13, numeric(1))
  )

  # Remove large simulation objects
  rm(result, states, burnin, state)
  gc()

  return(frequency)
}
