library(dplyr)
library(ggplot2)

# Load both sets of simulation results
original_results <- readRDS(
  here::here(
    "data", "processed",
    "selection_results_revised.rds"
  )
)

corrected_results <- readRDS(
  here::here(
    "data", "processed",
    "selection_results_corrected.rds"
  )
)

# Validate both datasets
stopifnot(
  nrow(original_results) == 9000,
  nrow(corrected_results) == 9000,
  !anyDuplicated(original_results$simulation_id),
  !anyDuplicated(corrected_results$simulation_id),
  all(is.finite(original_results$selection_coefficient)),
  all(is.finite(corrected_results$selection_coefficient))
)

# Confirm that simulation parameters match
parameter_columns <- c(
  "simulation_id", "EIR", "target_PfPR",
  "ft", "SPC", "LPF", "seed", "fitness",
  "N", "starting_plaf", "burnin_years",
  "followup_years"
)

stopifnot(
  isTRUE(all.equal(
    original_results %>%
      arrange(simulation_id) %>%
      select(all_of(parameter_columns)),
    corrected_results %>%
      arrange(simulation_id) %>%
      select(all_of(parameter_columns))
  ))
)

# Pair simulations by simulation ID
paired_results <- corrected_results %>%
  rename(s_corrected = selection_coefficient) %>%
  left_join(
    original_results %>%
      select(
        simulation_id,
        s_original = selection_coefficient
      ),
    by = "simulation_id"
  ) %>%
  mutate(
    delta_s = s_corrected - s_original
  )

stopifnot(
  nrow(paired_results) == 9000,
  all(is.finite(paired_results$delta_s))
)

# Overall comparison
overall_comparison <- paired_results %>%
  summarise(
    original_mean = mean(s_original),
    corrected_mean = mean(s_corrected),
    mean_change = mean(delta_s),
    median_change = median(delta_s),
    sd_change = sd(delta_s),
    percentage_reduction =
      100 * (1 - corrected_mean / original_mean),
    percentage_decreased = 100 * mean(delta_s < 0),
    correlation = cor(s_original, s_corrected)
  )

print(overall_comparison)

# Compare mean selection across parameter combinations
scenario_comparison <- paired_results %>%
  group_by(EIR, target_PfPR, ft, SPC, LPF) %>%
  summarise(
    mean_s_original = mean(s_original),
    mean_s_corrected = mean(s_corrected),
    sd_s_original = sd(s_original),
    sd_s_corrected = sd(s_corrected),
    mean_delta_s = mean(delta_s),
    sd_delta_s = sd(delta_s),
    n_replicates = n(),
    .groups = "drop"
  )

stopifnot(
  nrow(scenario_comparison) == 900,
  all(scenario_comparison$n_replicates == 10)
)

# Scenario-level comparison
scenario_comparison %>%
  summarise(
    mean_change = mean(mean_delta_s),
    percentage_decreased =
      100 * mean(mean_delta_s < 0),
    correlation = cor(
      mean_s_original,
      mean_s_corrected
    )
  ) %>%
  print()

# Effect of fitness by transmission intensity
fitness_by_prevalence <- scenario_comparison %>%
  group_by(target_PfPR) %>%
  summarise(
    original_mean = mean(mean_s_original),
    corrected_mean = mean(mean_s_corrected),
    average_delta_s = mean(mean_delta_s),
    median_delta_s = median(mean_delta_s),
    sd_delta_s = sd(mean_delta_s),
    min_delta_s = min(mean_delta_s),
    max_delta_s = max(mean_delta_s),
    percentage_decreased =
      100 * mean(mean_delta_s < 0),
    .groups = "drop"
  )

print(fitness_by_prevalence)

# Effect on empirical scenario classification
scenario_comparison <- scenario_comparison %>%
  mutate(
    original_match = between(
      mean_s_original, 0.298, 0.472
    ),
    corrected_match = between(
      mean_s_corrected, 0.298, 0.472
    ),
    match_status = case_when(
      original_match & corrected_match ~ "Retained",
      original_match & !corrected_match ~ "Lost",
      !original_match & corrected_match ~ "New",
      TRUE ~ "Neither"
    )
  )

print(count(scenario_comparison, match_status))

# Identify scenarios whose classification changed
changed_scenarios <- scenario_comparison %>%
  filter(match_status %in% c("Lost", "New"))

print(changed_scenarios)

# Identify scenarios with the largest reductions
largest_reductions <- scenario_comparison %>%
  slice_min(mean_delta_s, n = 10)

print(largest_reductions)

# Symmetric colour limits
delta_limit <- max(
  abs(scenario_comparison$mean_delta_s)
)

dir.create(
  here::here("figures"),
  showWarnings = FALSE,
  recursive = TRUE
)

# Figure 1: Fitness effect across epidemiological settings
heatmap3 <- ggplot(
  scenario_comparison,
  aes(
    x = factor(round(target_PfPR * 100)),
    y = factor(round(ft * 100)),
    fill = mean_delta_s
  )
) +
  geom_tile(colour = "grey85") +
  facet_grid(LPF ~ SPC, labeller = label_both) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-delta_limit, delta_limit),
    na.value = "grey80"
  ) +
  labs(
    title = "Effect of fitness cost across epidemiological settings",
    subtitle = "Fitness multiplier: 0.99 versus 1.00",
    x = "Target PfPR2-10 (%)",
    y = "Treatment coverage (%)",
    fill = "Difference in s\n(per year)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(heatmap3)

ggsave(
  here::here(
    "figures",
    "fitness_effect_epidemiological_settings.png"
  ),
  plot = heatmap3,
  width = 14,
  height = 10,
  dpi = 300
)

# Figure 2: Fitness effect across resistance phenotypes
heatmap4 <- ggplot(
  scenario_comparison,
  aes(
    x = factor(SPC),
    y = factor(LPF),
    fill = mean_delta_s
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
    limits = c(-delta_limit, delta_limit),
    na.value = "grey80"
  ) +
  labs(
    title = "Effect of fitness cost across resistance phenotypes",
    subtitle = paste(
      "Fitness multiplier: 0.99 versus 1.00 |",
      "Rows: treatment coverage (%) |",
      "Columns: target PfPR (%)"
    ),
    x = "Slow parasite clearance (days)",
    y = "Resistant parasite efficacy parameter",
    fill = "Difference in s\n(per year)"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank()
  )

print(heatmap4)

ggsave(
  here::here(
    "figures",
    "fitness_effect_resistance_phenotypes.png"
  ),
  plot = heatmap4,
  width = 14,
  height = 10,
  dpi = 300
)
