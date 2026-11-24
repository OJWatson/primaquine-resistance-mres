estimate_selection <- function(day, frequency) {
  if (any(!is.finite(frequency) | frequency <= 0 | frequency >= 1)) {
    return(NA_real_)
  }

  time_years <- day / 365
  fit <- lm(qlogis(frequency) ~ time_years)
  unname(coef(fit)["time_years"])
}
