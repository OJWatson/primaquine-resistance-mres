devtools::load_all()

library(dplyr)
library(ggplot2)

# Load revised selection coefficient results from Script 03
selection_results <- readRDS(
  here::here("data", "processed", "selection_results_revised.rds")
)

# Calculate mean selection coefficient across replicates
plot_data <- selection_results %>%
  group_by(EIR, target_PfPR, ft, SPC, LPF) %>%
  summarise(
    mean_s = mean(selection_coefficient, na.rm = TRUE),
    sd_s = sd(selection_coefficient, na.rm = TRUE),
    n_replicates = n(),
    n_valid = sum(is.finite(selection_coefficient)),
    .groups = "drop"
  )

# Check the aggregated results
head(plot_data)

# Create figures directory if needed
dir.create(
  here::here("figures"),
  showWarnings = FALSE,
  recursive = TRUE
)

# Figure 1: Selection across epidemiological settings
heatmap1 <- ggplot(
  plot_data,
  aes(
    x = factor(round(target_PfPR * 100)),
    y = factor(round(ft * 100)),
    fill = mean_s
  )
) +
  geom_tile(colour = "grey85") +
  facet_grid(LPF ~ SPC, labeller = label_both) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    na.value = "grey80"
  ) +
  labs(
    title = "Selection for artemisinin resistance",
    x = "Target PfPR2-10 (%)",
    y = "Treatment coverage (%)",
    fill = "Mean s\n(per year)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(heatmap1)

ggsave(
  here::here("figures", "selection_epidemiological_settings.png"),
  plot = heatmap1,
  width = 14,
  height = 10,
  dpi = 300
)

# Figure 2: Selection across resistance phenotypes
heatmap2 <- ggplot(
  plot_data,
  aes(
    x = factor(SPC),
    y = factor(LPF),
    fill = mean_s
  )
) +
  geom_tile(colour = "grey85") +
  facet_grid(
    round(ft * 100) ~ round(target_PfPR * 100)
  ) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    na.value = "grey80"
  ) +
  labs(
    title = "Selection across resistance phenotypes",
    subtitle = "Rows: treatment coverage (%) | Columns: target PfPR (%)",
    x = "Slow parasite clearance (days)",
    y = "LPF parameter",
    fill = "Mean s\n(per year)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank()
  )

print(heatmap2)

ggsave(
  here::here("figures", "selection_resistance_phenotypes.png"),
  plot = heatmap2,
  width = 14,
  height = 10,
  dpi = 300
)
