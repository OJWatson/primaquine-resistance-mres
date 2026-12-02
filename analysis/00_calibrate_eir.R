# Find the EIR that gives each target PfPR2-10, using magenta's deterministic
# equilibrium at the midpoint of the treatment coverage range (ft = 0.45).
# Saves data/processed/eir_calibration.rds.

devtools::load_all()

target_PfPR <- c(0.05, 0.16, 0.27, 0.38, 0.49, 0.60)
calibration_ft <- 0.45

eir_calibration <- data.frame(
  target_PfPR = target_PfPR,
  EIR = vapply(target_PfPR, find_eir, numeric(1), ft = calibration_ft)
)

# Check the calibration hits each target
eir_calibration$PfPR <- vapply(
  eir_calibration$EIR, calculate_pfpr, numeric(1), ft = calibration_ft
)
stopifnot(all(abs(eir_calibration$PfPR - target_PfPR) < 1e-4))
print(eir_calibration)

saveRDS(eir_calibration, here::here("data", "processed", "eir_calibration.rds"))
