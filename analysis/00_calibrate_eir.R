library(ggplot2)

devtools::load_all()

# Target malaria slide prevalence
target_pfpr <- seq(0.05, 0.60, length.out = 6)

# Reference treatment coverage
ft <- 0.45

# Find EIR values corresponding to target prevalence
selected_eir <- sapply(target_pfpr, find_eir, ft = ft)

# Create calibration table
eir_calibration <- data.frame(
  target_PfPR = target_pfpr,
  EIR = selected_eir,
  calculated_PfPR = sapply(
    selected_eir, calculate_pfpr, ft = ft
  )
)

print(eir_calibration)

# Save calibrated EIR values
saveRDS(
  eir_calibration,
  here::here("data", "processed", "eir_calibration.rds")
)

# Generate EIR-prevalence relationship
candidate_eir <- exp(
  seq(log(0.1), log(500), length.out = 100)
)

calibration <- data.frame(
  EIR = candidate_eir,
  PfPR = sapply(candidate_eir, calculate_pfpr, ft = ft)
)

calibration_plot <- ggplot(
  calibration, aes(x = EIR, y = PfPR)
) +
  geom_line(colour = "blue") +
  geom_hline(
    yintercept = target_pfpr,
    linetype = "dashed",
    colour = "grey50"
  ) +
  scale_y_continuous(labels = scales::label_percent()) +
  scale_x_log10() +
  labs(
    title = "Relationship between EIR and malaria prevalence",
    subtitle = "Treatment coverage = 45%",
    x = "Annual EIR",
    y = "PfPR2-10"
  ) +
  theme_minimal()

# Display calibration figure in RStudio
print(calibration_plot)

# Save calibration figure
ggsave(
  here::here("figures", "eir_calibration.png"),
  plot = calibration_plot,
  width = 8,
  height = 5,
  dpi = 300
)
