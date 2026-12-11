devtools::load_all()

# Benchmark a single simulation
benchmark_time <- system.time({
  benchmark_run <- run_simulation(
    EIR = 7.8846352,
    ft = 0.4,
    spc = 15,
    lpf = 0.8,
    seed = 123456789L,
    N = 50000,
    burnin_years = 2,
    followup_years = 10,
    fitness = 0.99
  )
})

# Display simulation runtime
print(benchmark_time)

# Create benchmark output directory
dir.create(
  here::here("outputs", "benchmark"),
  recursive = TRUE,
  showWarnings = FALSE
)

# Save benchmark results
saveRDS(
  benchmark_run,
  here::here("outputs", "benchmark", "benchmark_run.rds")
)

saveRDS(
  benchmark_time,
  here::here("outputs", "benchmark", "benchmark_time.rds")
)
