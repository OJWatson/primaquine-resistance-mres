# Heatmaps of the mean selection coefficient across settings and resistance
# phenotypes. Saves figures/selection_by_setting.png and
# figures/selection_by_phenotype.png.

library(dplyr)
library(ggplot2)

selection_results <- readRDS(here::here("data", "processed", "selection_results.rds"))

# Mean across seeds for each parameter set
plot_data <- selection_results |>
  group_by(target_PfPR, ft, spc, lpf) |>
  summarise(
    mean_s = mean(selection_coefficient, na.rm = TRUE),
    n_valid = sum(is.finite(selection_coefficient)),
    .groups = "drop"
  )

fill_scale <- scale_fill_gradient2(
  low = "blue", mid = "white", high = "red",
  midpoint = 0, na.value = "grey80"
)

by_setting <- ggplot(
  plot_data,
  aes(factor(round(target_PfPR * 100)), factor(round(ft * 100)), fill = mean_s)
) +
  geom_tile(colour = "grey85") +
  facet_grid(lpf ~ spc, labeller = label_both) +
  fill_scale +
  labs(
    title = "Selection for kelch13 across transmission settings",
    x = "Target PfPR2-10 (%)",
    y = "Treatment coverage (%)",
    fill = "Mean s\n(per year)"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

by_phenotype <- ggplot(
  plot_data,
  aes(factor(spc), factor(lpf), fill = mean_s)
) +
  geom_tile(colour = "grey85") +
  facet_grid(round(ft * 100) ~ round(target_PfPR * 100)) +
  fill_scale +
  labs(
    title = "Selection for kelch13 across resistance phenotypes",
    subtitle = "Rows: treatment coverage (%). Columns: target PfPR2-10 (%)",
    x = "Mean slow parasite clearance (days)",
    y = "Probability treatment of a kelch13 mutant succeeds",
    fill = "Mean s\n(per year)"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

ggsave(here::here("figures", "selection_by_setting.png"), by_setting,
       width = 12, height = 7, dpi = 300, bg = "white")
ggsave(here::here("figures", "selection_by_phenotype.png"), by_phenotype,
       width = 12, height = 7, dpi = 300, bg = "white")
