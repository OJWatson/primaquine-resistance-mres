
# SPC 10 vs 20 days - EIR=10, ft=0.6

run_spc <- function(seed) {

  # DHA–piperaquine and resistance settings
  dha_ppq <- magenta:::drug_create_dhappq()

  drugs <- magenta:::drug_list_create(
    resistance_flag = FALSE,
    number_of_resistance_loci = 6,
    artemisinin_loci = 4,
    cost_of_resistance = rep(0.99, 6),
    drugs = list(dha_ppq)
  )

  # Starting frequencies: 5% kelch13 and 1% piperaquine resistance
  starting_plaf <- c(0, 0, 0, 0, 0.05, 0.01)

  # One-year burn-in without resistance selection
  burnin <- magenta::pipeline(
    EIR = 10,
    ft = 0.6,
    N = 20000,
    years = 1,
    num_loci = 6,
    plaf = starting_plaf,
    drug_list = drugs,
    full_save = TRUE,
    seed = seed
  )

  stopifnot(isFALSE(burnin$parameters_List$g_resistance_flag))

  # Calculate kelch13 frequency from parasite barcodes
  get_k13 <- function(state) {
    barcodes <- state$populations_event_and_strains_List$Strain_barcode_vectors
    strains <- unlist(barcodes, recursive = FALSE)

    if (length(strains) == 0) return(NA_real_)

    stopifnot(all(vapply(strains, length, integer(1)) == 6L))

    mean(vapply(strains, function(x) x[5], logical(1)))
  }

  # Compare SPC 10 and 20 days
  spc_runs <- lapply(c(10, 20), function(spc) {

    state <- burnin

    # Enable resistance selection and change SPC duration
    state$parameters_List$g_resistance_flag <- TRUE
    state$saved_inputs$drug_list$resistance_flag <- TRUE
    state$parameters_List$g_dur_SPC <- spc

    state_file <- tempfile(fileext = ".rds")
    saveRDS(state, state_file)

    # Ten-year follow-up
    result <- magenta::pipeline(
      saved_state_path = state_file,
      years = 10,
      update_length = 30,
      update_save = TRUE,
      human_update_save = TRUE,
      full_update_save = TRUE,
      summary_saves_only = FALSE,
      seed = seed
    )

    unlink(state_file)

    # Extract saved population states
    states <- result[1:(length(result) - 1)]

    stopifnot(
      length(states) > 1,
      all(vapply(states, function(x) {
        !is.null(x$populations_event_and_strains_List) &&
          isTRUE(x$parameters_List$g_resistance_flag) &&
          x$parameters_List$g_dur_SPC == spc
      }, logical(1)))
    )

    # Extract kelch13 frequencies
    frequency <- data.frame(
      seed = seed,
      SPC = spc,
      day = 30 * seq_along(states),
      kelch13 = vapply(states, get_k13, numeric(1))
    )

    rm(result, states)
    gc()

    frequency
  })

  do.call(rbind, spc_runs)
}
