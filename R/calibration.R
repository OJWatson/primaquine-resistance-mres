#' Equilibrium slide prevalence in 2-10 year olds
#'
#' Uses magenta's deterministic equilibrium, with the same age groups as
#' magenta's pipeline. Counts T and D, plus A weighted by the probability of
#' detection by microscopy.
#'
#' @param EIR Annual entomological inoculation rate
#' @param ft Treatment coverage
#'
#' @return PfPR2-10 (proportion)
calculate_pfpr <- function(EIR, ft) {
  age_vector <- c(seq(0, 10, 0.1), seq(10.5, 100, 0.5))
  eq <- magenta:::equilibrium_init_create(
    age_vector = age_vector,
    het_brackets = 5,
    ft = ft,
    EIR = EIR,
    model_param_list = magenta:::model_param_list_create()
  )

  by_age <- function(x) apply(x, 1, sum)
  positive <- by_age(eq$init_T) + by_age(eq$init_D) +
    apply(eq$init_A * as.vector(eq$p_det_eq), 1, sum)

  age_years <- eq$age / 365
  two_ten <- age_years >= 2 & age_years < 10
  sum(positive[two_ten]) / sum(eq$den[two_ten])
}

#' Find the EIR that gives a target PfPR2-10
#'
#' @param target_PfPR Target PfPR2-10 (proportion)
#' @param ft Treatment coverage
#'
#' @return Annual EIR
find_eir <- function(target_PfPR, ft) {
  uniroot(
    function(EIR) calculate_pfpr(EIR, ft) - target_PfPR,
    interval = c(0.01, 500),
    tol = 1e-6
  )$root
}
