#' Estimate the selection coefficient from a frequency time series
#'
#' Slope of a linear regression of logit(frequency) on time, i.e. the change
#' in log-odds per year. Only time points where the allele is still
#' segregating (0 < frequency < 1) are used, so a run that fixes or is lost
#' is fitted up to that point rather than dropped.
#'
#' @param day Days since resistance was switched on
#' @param frequency Allele frequency at each day
#' @param min_points Fewest segregating time points needed for a fit
#'
#' @return Selection coefficient (per year), or NA if too few points
estimate_selection <- function(day, frequency, min_points = 3) {
  segregating <- is.finite(frequency) & frequency > 0 & frequency < 1
  if (sum(segregating) < min_points) {
    return(NA_real_)
  }

  time_years <- day[segregating] / 365
  fit <- lm(qlogis(frequency[segregating]) ~ time_years)
  unname(coef(fit)["time_years"])
}
