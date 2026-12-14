library(magenta)

dha_ppq <- magenta:::drug_create_dhappq()

drugs <- magenta:::drug_list_create(
  resistance_flag = c(FALSE, TRUE),
  number_of_resistance_loci = 6,
  artemisinin_loci = 4,
  cost_of_resistance = rep(0.99, 6),
  drugs = list(dha_ppq)
)

pilot <- magenta::pipeline(
  EIR = 10,
  ft = 0.4,
  N = 2000,
  years = 2,
  num_loci = 6,
  plaf = c(0, 0, 0, 0, 0.05, 0.01),
  drug_list = drugs,
  update_length = 30,
  update_save = TRUE,
  human_update_save = TRUE,
  full_update_save = TRUE,,
  seed = 123456789L
)

snapshots <- pilot[1:23]

pilot_frequency <- data.frame(
  day = sapply(snapshots, function(snapshot) {
    snapshot$parameters_List$g_current_time
  }),
  kelch13 = sapply(snapshots, function(snapshot) {
    barcodes <- snapshot$populations_event_and_strains_List$Strain_barcode_vectors
    strains <- unlist(barcodes, recursive = FALSE)
    mean(vapply(strains, function(barcode) barcode[5], logical(1)))
  })
)

library(ggplot2)

ggplot(pilot_frequency, aes(x = day / 365, y = 100 * kelch13)) +
  geom_line() +
  labs(
    x = "Time (years)",
    y = "Parasite strains carrying the kelch13 resistance marker (%)"
  ) +
  theme_classic()
