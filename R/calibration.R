# Calculate equilibrium microscopy-detectable PfPR2-10
calculate_pfpr <- function(EIR, ft = 0.45) {

  # Create age brackets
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

  # Calculate equilibrium
  eq <- magenta:::equilibrium_init_create(
    age_vector = age_vector,
    het_brackets = num_het_brackets,
    ft = ft,
    EIR = EIR,
    model_param_list = mpl,
    quiet = TRUE
  )

  # Identify age brackets covering ages 2-10
  idx <- which(
    eq$age >= 2 * 365 &
      eq$age < 10 * 365
  )

  # Calculate microscopy-detectable infections
  detectable <- eq$init_D[idx, , 1] +
    eq$init_T[idx, , 1] +
    eq$init_A[idx, , 1] *
    eq$p_det_eq[idx, ]

  # Calculate prevalence
  sum(detectable) / sum(eq$den[idx])
}

# Find the EIR corresponding to a target PfPR2-10
find_eir <- function(target, ft = 0.45) {

  uniroot(
    function(EIR) calculate_pfpr(EIR, ft) - target,
    interval = c(0.1, 500),
    tol = 0.0001
  )$root
}
