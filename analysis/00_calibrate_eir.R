library(magenta)
library(ggplot2)

# Target malaria slide prevalence
target_pfpr <- seq(0.05, 0.60, length.out = 6) #create six equally spaced numbers between 0.05 and 0.60

# Reference treatment coverage
ft <- 0.45

# Create age brackets following magenta's heuristic
num_age_brackets <- 20
num_het_brackets <- 5
max_age <- 100

ratio <- (max_age / 0.1)^(1 / num_age_brackets)

age_vector <- 0.1 * ratio^(1:num_age_brackets)
age_vector[1] <- 0

# Include exact age boundaries for PfPR2-10
age_vector <- sort(unique(c(age_vector, 2, 10)))

# Model parameters
mpl <- magenta:::model_param_list_create(
  eta = 1 / (21 * 365)
)

# Function to calculate slide prevalence in ages 2-10
calculate_pfpr <- function(EIR, ft = 0.45) {

  eq <- magenta:::equilibrium_init_create(
    age_vector = age_vector,
    het_brackets = num_het_brackets,
    ft = ft,
    EIR = EIR,
    model_param_list = mpl,
    quiet = TRUE
  )

  # Identify age brackets covering ages 2-10
  idx <- which(eq$age >= 2 * 365 &
                 eq$age < 10 * 365)

  # Calculate microscopy-detectable infections
  detectable <- eq$init_D[idx, , 1] +
    eq$init_T[idx, , 1] +
    eq$init_A[idx, , 1] *
    eq$p_det_eq[idx, ]

  # Calculate prevalence
  pfpr <- sum(detectable) / sum(eq$den[idx])

  return(pfpr)
}

candidate_eir <- exp(
  seq(log(0.1), log(500), length.out = 100)
)

calibration <- data.frame(
  EIR = candidate_eir,
  PfPR = sapply(candidate_eir, calculate_pfpr)
)

ggplot(calibration, aes(x = EIR, y = PfPR)) +
  geom_line(colour = "blue") +
  geom_hline(
    yintercept = target_pfpr,
    linetype = "dashed",
    colour = "grey50"
  ) +
  scale_y_continuous(labels = scales::label_percent()) +
  scale_x_log10() +
  labs(
    title = "Relationship between EIR and malaria prevalence",
    subtitle = "Treatment coverage = 45%",
    x = "Annual EIR",
    y = "PfPR2-10"
  ) +
  theme_minimal()

find_eir <- function(target) {

  uniroot(
    function(EIR) calculate_pfpr(EIR) - target,
    interval = c(0.1, 500),
    tol = 0.0001
  )$root
}

selected_eir <- sapply(target_pfpr, find_eir)

eir_calibration <- data.frame(
  target_PfPR = target_pfpr,
  EIR = selected_eir,
  calculated_PfPR = sapply(
    selected_eir, calculate_pfpr
  )
)

print(eir_calibration)

saveRDS(
  eir_calibration,
  "data/eir_calibration.rds"
)
