run_simulation_efficient <- function(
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

  # Burn-in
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

  stopifnot(
    isFALSE(burnin$parameters_List$g_resistance_flag)
  )

  # Calculate resistance allele frequency
  get_k13 <- function(state) {

    barcodes <- state$populations_event_and_strains_List$
      Strain_barcode_vectors

    strains <- unlist(barcodes, recursive = FALSE)

    if (length(strains) == 0) {
      return(NA_real_)
    }

    stopifnot(
      all(vapply(strains, length, integer(1)) == 1L)
    )

    mean(vapply(
      strains,
      function(x) as.numeric(x[1]),
      numeric(1)
    ))
  }

  initial_frequency <- get_k13(burnin)

  burnin_end_day <- burnin$parameters_List$g_current_time

  # Enable resistance selection
  state <- burnin

  state$parameters_List$g_resistance_flag <- TRUE
  state$saved_inputs$drug_list$resistance_flag <- TRUE
  state$parameters_List$g_dur_SPC <- spc

  # Temporarily save population state
  state_file <- tempfile(fileext = ".rds")
  saveRDS(state, state_file)

  on.exit(unlink(state_file), add = TRUE)

  # Release burn-in objects before follow-up
  rm(burnin, state)
  gc()

  # Custom function to save summary statistics
  save_summary <- function(res, i, sim.out, mpl, num_loci) {

    # Temporarily retrieve the current population state
    pl <- magenta:::param_list_simulation_get_create(
      statePtr = sim.out$Ptr
    )

    current_state <- magenta:::simulation_R(
      pl,
      seed = seed
    )

    # Validate simulation configuration
    stopifnot(
      isTRUE(current_state$parameters_List$g_resistance_flag),
      current_state$parameters_List$g_dur_SPC == spc
    )

    # Extract only the required statistics
    res[[i]] <- list(
      day = as.numeric(
        current_state$parameters_List$g_current_time
      ) - burnin_end_day,

      kelch13 = get_k13(current_state)
    )

    return(res)
  }

  # Resistance simulation using custom saving function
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
    update_save_func = save_summary,
    human_update_save = TRUE,
    full_update_save = TRUE,
    summary_saves_only = FALSE,
    seed = seed
  )

  # Exclude final simulation object, as before
  summaries <- result[seq_len(length(result) - 1)]

  # Construct output using original format
  frequency <- data.frame(
    seed = seed,
    EIR = EIR,
    ft = ft,
    SPC = spc,
    LPF = lpf,
    fitness = fitness,
    initial_frequency = initial_frequency,

    day = vapply(
      summaries,
      function(x) x$day,
      numeric(1)
    ),

    kelch13 = vapply(
      summaries,
      function(x) x$kelch13,
      numeric(1)
    )
  )

  rm(result, summaries)
  gc()

  return(frequency)
}
