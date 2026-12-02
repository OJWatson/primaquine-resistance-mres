# Read the saved simulations, estimate one selection coefficient per run and
# save data/processed/selection_results.rds (one row per simulation).

library(dplyr)
devtools::load_all()

parameter_grid <- readRDS(here::here("data", "processed", "parameter_grid.rds"))

files <- list.files(
  here::here("outputs", "simulations"),
  pattern = "^simulation_[0-9]+\\.rds$",
  full.names = TRUE
)
simulations <- bind_rows(lapply(files, readRDS))

missing <- setdiff(parameter_grid$simulation_id, simulations$simulation_id)
message(length(missing), " of ", nrow(parameter_grid), " simulations missing")

# Final frequency tells us if kelch13 was lost or fixed during follow-up
selection_results <- simulations |>
  group_by(simulation_id) |>
  summarise(
    initial_frequency = first(initial_frequency),
    final_frequency = kelch13[which.max(day)],
    selection_coefficient = estimate_selection(day, kelch13),
    mean_PfPR = mean(PfPR),
    .groups = "drop"
  ) |>
  mutate(outcome = case_when(
    final_frequency == 0 ~ "lost",
    final_frequency == 1 ~ "fixed",
    .default = "segregating"
  )) |>
  left_join(parameter_grid, by = "simulation_id") |>
  arrange(simulation_id)

stopifnot(!anyDuplicated(selection_results$simulation_id))
print(count(selection_results, outcome))

saveRDS(selection_results, here::here("data", "processed", "selection_results.rds"))
