#' Simulate kelch13 selection for one parameter set
#'
#' One-locus artemisinin drug in magenta. Barcode position 0 is kelch13.
#' magenta's drug_list_create() fails with a single resistance locus, so the
#' barcode has a second, neutral locus that starts at 0 and has no cost.
#' Treated kelch13 mutant infections clear successfully with probability
#' `lpf` (so 1 - `lpf` is the chance of late parasitological failure), and
#' otherwise clear slowly over a mean of `spc` days. Resistance has no effect
#' on prophylaxis. The model runs a burn-in with resistance off, then switches
#' it on and records the kelch13 frequency every 30 days.
#'
#' @param EIR Annual entomological inoculation rate
#' @param ft Treatment coverage
#' @param spc Mean duration of slow parasite clearance (days)
#' @param lpf Probability that treatment of a kelch13 mutant succeeds
#' @param seed Random seed
#' @param N Population size
#' @param fitness Relative fitness of kelch13 mutants (0.99 = 1% cost)
#' @param starting_plaf Starting kelch13 frequency
#' @param burnin_years Years run before resistance is switched on
#' @param followup_years Years run after resistance is switched on
#'
#' @return Data frame with one row per 30 days: day (since the end of the
#'   burn-in), kelch13 frequency, PfPR2-10, and the parameters.
run_simulation <- function(EIR, ft, spc, lpf, seed, N, fitness,
                           starting_plaf = 0.05,
                           burnin_years, followup_years) {

  # Wild type always cleared; kelch13 mutants fail with probability 1 - lpf
  drug <- magenta::drug_create(
    prob_of_lpf = c(1, lpf),
    barcode_res_pos = 0,
    prophylactic_pos = 0,
    dur_SPC = spc,
    prophylactic_resistant_probability =
      1 - pgamma(seq(0, 60, 0.2), shape = 16.8, rate = 16.8 / 17.9)
  )

  drugs <- magenta:::drug_list_create(
    resistance_flag = FALSE,
    number_of_resistance_loci = 2,
    artemisinin_loci = 0,
    cost_of_resistance = c(fitness, 1),
    drugs = list(drug)
  )

  burnin <- magenta::pipeline(
    EIR = EIR,
    ft = ft,
    N = N,
    years = burnin_years,
    num_loci = 2,
    plaf = c(starting_plaf, 0),
    drug_list = drugs,
    full_save = TRUE,
    seed = seed
  )

  # Switch on resistance. magenta reads the slow clearance duration from the
  # global g_dur_SPC, not from the drug, so set it here too.
  burnin$parameters_List$g_resistance_flag <- TRUE
  burnin$saved_inputs$drug_list$resistance_flag <- TRUE
  burnin$parameters_List$g_dur_SPC <- spc

  state_file <- tempfile(fileext = ".rds")
  saveRDS(burnin, state_file)
  on.exit(unlink(state_file))

  initial_frequency <- kelch13_frequency(
    burnin$populations_event_and_strains_List$Strain_barcode_vectors
  )
  rm(burnin)

  # Record only kelch13 frequency and PfPR2-10 (by microscopy, as magenta
  # calculates it) at each 30 day update
  save_kelch13 <- function(res, i, sim.out, mpl, num_loci) {
    genetics <- magenta:::population_get_genetics_df_n(
      list(statePtr = sim.out$Ptr, sample_size = 0, sample_states = 0:5)
    )
    loggers <- sim.out$Loggers
    two_ten <- loggers$Ages > 720 & loggers$Ages < 3650
    p_detect <- magenta:::q_fun(
      mpl$d1, loggers$ID, mpl$ID0, mpl$kD,
      sapply(loggers$Ages, magenta:::fd, mpl$fD0, mpl$aD, mpl$gammaD)
    )
    res[[i]] <- list(
      kelch13 = if (nrow(genetics$barcodes) > 0) {
        mean(as.integer(genetics$barcodes[, 1]))
      } else {
        NA_real_
      },
      PfPR = (sum(loggers$InfectionStates %in% c(1, 4) & two_ten) +
        sum(p_detect[loggers$InfectionStates == 2 & two_ten])) / sum(two_ten)
    )
    res
  }

  followup <- magenta::pipeline(
    saved_state_path = state_file,
    EIR = EIR,
    ft = ft,
    years = followup_years,
    update_length = 30,
    update_save = TRUE,
    update_save_func = save_kelch13,
    seed = seed
  )

  saves <- followup[seq_len(length(followup) - 1)]

  data.frame(
    day = 30 * seq_along(saves),
    kelch13 = vapply(saves, function(x) x$kelch13, numeric(1)),
    PfPR = vapply(saves, function(x) x$PfPR, numeric(1)),
    initial_frequency = initial_frequency,
    EIR = EIR,
    ft = ft,
    spc = spc,
    lpf = lpf,
    seed = seed,
    fitness = fitness
  )
}

#' kelch13 frequency across all parasite strains
#'
#' @param barcodes List of strain barcodes (logical or 0/1 vectors), possibly
#'   nested by person
#'
#' @return Proportion of strains carrying kelch13 (barcode position 0)
kelch13_frequency <- function(barcodes) {
  strains <- unlist(barcodes, recursive = FALSE)
  if (length(strains) == 0) {
    return(NA_real_)
  }
  mean(vapply(strains, function(x) as.logical(x[1]), logical(1)))
}
