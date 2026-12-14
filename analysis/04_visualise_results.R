library(dplyr)
library(ggplot2)

# Load validated selection coefficients
selection_results <- readRDS(
  here::here(
    "data", "processed",
    "selection_results_corrected.rds"
  )
)

# Calculate mean selection across replicates
plot_data <- selection_results %>%
  group_by(EIR, target_PfPR, ft, SPC, LPF) %>%
  summarise(
    mean_s = mean(selection_coefficient),
    sd_s = sd(selection_coefficient),
    n_replicates = n(),
    n_valid = sum(is.finite(selection_coefficient)),
    .groups = "drop"
  )

# Validate aggregated data
stopifnot(
  nrow(plot_data) == 900,
  all(plot_data$n_replicates == 10),
  all(plot_data$n_valid == 10)
)

# Use consistent colour limits across both heatmaps
selection_limits <- range(c(plot_data$mean_s, 0))

# Create figures directory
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
    limits = selection_limits,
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
  here::here(
    "figures",
    "selection_epidemiological_settings.png"
  ),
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
    limits = selection_limits,
    na.value = "grey80"
  ) +
  labs(
    title = "Selection across resistance phenotypes",
    subtitle = paste(
      "Rows: treatment coverage (%) |",
      "Columns: target PfPR (%)"
    ),
    x = "Slow parasite clearance (days)",
    y = "Resistant parasite efficacy parameter",
    fill = "Mean s\n(per year)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank()
  )

print(heatmap2)

ggsave(
  here::here(
    "figures",
    "selection_resistance_phenotypes.png"
  ),
  plot = heatmap2,
  width = 14,
  height = 10,
  dpi = 300
)
