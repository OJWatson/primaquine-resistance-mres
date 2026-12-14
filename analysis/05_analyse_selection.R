library(dplyr)
library(ggplot2)

# Load validated simulation results
selection_results <- readRDS(
  here::here(
    "data", "processed",
    "selection_results_corrected.rds"
  )
)

# Validate results
stopifnot(
  nrow(selection_results) == 9000,
  !anyDuplicated(selection_results$simulation_id),
  all(is.finite(selection_results$selection_coefficient))
)

# Overall distribution of selection coefficients
summary(selection_results$selection_coefficient)
sd(selection_results$selection_coefficient)

# Resistance outcomes
count(selection_results, outcome)

# Summarise selection across stochastic replicates
scenario_summary <- selection_results %>%
  group_by(EIR, target_PfPR, ft, SPC, LPF) %>%
  summarise(
    mean_s = mean(selection_coefficient),
    sd_s = sd(selection_coefficient),
    min_s = min(selection_coefficient),
    max_s = max(selection_coefficient),
    n_replicates = n(),
    .groups = "drop"
  )

stopifnot(
  nrow(scenario_summary) == 900,
  all(scenario_summary$n_replicates == 10)
)

# Relationship between transmission intensity and selection
selection_by_prevalence <- scenario_summary %>%
  group_by(target_PfPR) %>%
  summarise(
    min_s = min(mean_s),
    median_s = median(mean_s),
    overall_mean_s = mean(mean_s),
    max_s = max(mean_s),
    .groups = "drop"
  )

print(selection_by_prevalence)

# Parameter combinations producing maximum selection
maximum_selection_scenarios <- scenario_summary %>%
  group_by(target_PfPR) %>%
  slice_max(
    order_by = mean_s,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

print(maximum_selection_scenarios)

# Percentage decline in maximum selection
maximum_selection_decline <- 100 * (
  1 -
    selection_by_prevalence$max_s[
      selection_by_prevalence$target_PfPR == 0.60
    ] /
    selection_by_prevalence$max_s[
      selection_by_prevalence$target_PfPR == 0.05
    ]
)

print(maximum_selection_decline)

# Identify scenarios matching empirical selection estimates
scenario_summary <- scenario_summary %>%
  mutate(
    broader_match = between(mean_s, 0.2, 0.5),
    uganda_match = between(mean_s, 0.298, 0.472)
  )

# Distribution of matching scenarios
matching_scenarios_summary <- scenario_summary %>%
  group_by(target_PfPR) %>%
  summarise(
    broader_matches = sum(broader_match),
    uganda_matches = sum(uganda_match),
    .groups = "drop"
  )

print(matching_scenarios_summary)

# Total matching scenarios
print(
  colSums(
    matching_scenarios_summary[
      c("broader_matches", "uganda_matches")
    ]
  )
)

# Extract empirically matching scenarios
candidate_scenarios <- scenario_summary %>%
  filter(uganda_match)

stopifnot(nrow(candidate_scenarios) == 65)

# Save analytical datasets
saveRDS(
  scenario_summary,
  here::here("data", "processed", "scenario_summary.rds")
)

saveRDS(
  selection_by_prevalence,
  here::here("data", "processed", "selection_by_prevalence.rds")
)

saveRDS(
  maximum_selection_scenarios,
  here::here("data", "processed", "maximum_selection_scenarios.rds")
)

saveRDS(
  matching_scenarios_summary,
  here::here("data", "processed", "matching_scenarios_summary.rds")
)

saveRDS(
  candidate_scenarios,
  here::here("data", "processed", "candidate_scenarios.rds")
)
