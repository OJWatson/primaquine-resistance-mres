estimate_selection <- function(day, frequency) {

  # Check input lengths and values
  stopifnot(
    length(day) == length(frequency),
    all(is.finite(day)),
    all(diff(day) > 0)
  )

  # Identify the first occurrence of fixation or loss
  boundary <- which(frequency == 0 | frequency == 1)

  # Retain only observations before fixation or loss
  if (length(boundary) > 0) {
    keep <- seq_len(boundary[1] - 1)
    day <- day[keep]
    frequency <- frequency[keep]
  }

  # Check that sufficient valid observations remain
  if (length(frequency) < 2 ||
      any(!is.finite(frequency)) ||
      any(frequency <= 0 | frequency >= 1)) {
    return(NA_real_)
  }

  # Convert time from days to years
  time_years <- day / 365

  # Estimate annual selection coefficient
  fit <- lm(qlogis(frequency) ~ time_years)

  unname(coef(fit)["time_years"])
}
