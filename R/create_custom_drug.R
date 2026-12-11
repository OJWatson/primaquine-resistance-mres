library(magenta)
# Function to create a custom drug with one resistance locus
create_custom_drug <- function(spc, lpf) {

  # Prophylactic protection parameters from DHA-piperaquine
  w_scale <- 28.1
  w_slope <- 4.4

  # Calculate prophylactic protection over time
  pip <- exp(-((seq(0, 60, 0.2) / w_scale)^w_slope))

  # Create custom drug
  drug <- magenta:::drug_create(
    prob_of_lpf = c(1, lpf),
    barcode_res_pos = 0,
    prophylactic_pos = 0,
    dur_P = 25,
    dur_SPC = spc,
    drug_clearance_max_time = 60,
    prophylactic_probability = pip,
    prophylactic_resistant_probability = pip
  )

  return(drug)
}
