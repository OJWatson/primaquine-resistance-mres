#20/11- 10 fixed seeds, EIR=10, ft=0.6

library(magenta)
library(ggplot2)

source("R/estimate_selection.R")

# DHA–piperaquine and resistance settings
dha_ppq <- magenta:::drug_create_dhappq()

drugs <- magenta:::drug_list_create(
  resistance_flag = c(FALSE, rep(TRUE, 10)),
  number_of_resistance_loci = 6,
  artemisinin_loci = 4,
  cost_of_resistance = rep(0.99, 6),
  drugs = list(dha_ppq)
)

# Starting frequencies: 5% kelch13 and 1% piperaquine resistance
starting_plaf <- c(0, 0, 0, 0, 0.05, 0.01)

# One fixed seed for each replicate
seeds <- c(
  123456789L, 123456790L, 123456791L, 123456792L, 123456793L,
  123456794L, 123456795L, 123456796L, 123456797L, 123456798L
)

# Run the same setting once for each seed
eir10_ft60_runs <- lapply(seeds, function(seed) {
  magenta::pipeline(
    EIR = 10,
    ft = 0.6,
    N = 20000,
    years = 11,
    num_loci = 6,
    plaf = starting_plaf,
    drug_list = drugs,
    update_length = 30,
    update_save = TRUE,
    human_update_save = TRUE,
    full_update_save = FALSE,
    summary_saves_only = TRUE,
    genetics_df_without_summarising = TRUE,
    only_allele_freqs = TRUE,
    seed = seed
  )
})


eir10_ft60_frequency <- do.call(rbind, lapply(seq_along(eir10_ft60_runs), function(i) {
  run <- eir10_ft60_runs[[i]]

  has_frequency <- vapply(run, function(result) {
    is.list(result) && length(result$af) == 6L
  }, logical(1))

  months <- which(has_frequency)

  data.frame(
    seed = rep(seeds[i], length(months)),
    day = 30 * months,
    kelch13 = vapply(run[months], function(result) result$af[5], numeric(1))
  )
}))

ggplot(eir10_ft60_frequency, aes(x = day / 365, y = 100 * kelch13,
                                colour = factor(seed))) +
  geom_line() +
  labs(
    title = "Kelch13 frequency across 10 replicates",
    subtitle = "EIR 10, 60% treatment coverage",
    x = "Time (years)",
    y = "Kelch13 resistance marker frequency (%)",
    colour = "Seed"
  ) +
  theme_classic()

after_burn_in <- subset(eir10_ft60_frequency, day >= 420)

eir10_ft60_selection <- sapply(split(after_burn_in, after_burn_in$seed), function(run) {
  estimate_selection(run$day, run$kelch13)
})

eir10_ft60_selection

mean(eir10_ft60_selection)
#0.06096263
