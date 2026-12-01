library(magenta)
source("R/run_simulation.R")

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

print(benchmark_time)
saveRDS(benchmark_run, "data/benchmark_run.rds")
saveRDS(benchmark_time, "data/benchmark_time.rds")
