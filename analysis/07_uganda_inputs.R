# Uganda regional inputs: malaria prevalence and effective treatment coverage (ft) with uncertainty.
#
# Scale: the 10 Uganda MIS/DHS sub-regions (South Buganda, North Buganda, Kampala, East Central,
# Eastern, West Nile, Northern, Karamoja, Western, South West). These are the finest regions that
# every MIS (2009, 2014, 2018, 2024) reports with sampling CIs, so survey uncertainty and model
# surfaces can be compared on one set of polygons (the DHS 2014 MIS boundaries).
#
# Two sources, kept as separate rows (long format: region x year x variable x source):
#  1. DHS/MIS surveys via the DHS API (rdhs; the API is public, no DHS login needed).
#     - pfpr: microscopy prevalence, children 6-59 months. Interval = 95% design-based sampling CI
#       (+-2 SE from the API). Not age-standardised, so not exactly PfPR2-10.
#     - ft: children with fever who took an ACT. The API gives no CI for this indicator, so the
#       interval is a binomial Wilson CI on the unweighted denominator. It ignores the survey
#       design effect and so understates the true sampling error.
#     Only survey years have values; there is no interpolation.
#  2. Malaria Atlas Project (malariaAtlas::getRaster), 2000-2025 surfaces, 5 km pixels, aggregated
#     to regions with population weights (population density from the site file, fetched through
#     packit with the `gh` login; if unreachable, area weights are used, see `weights`).
#     - pfpr: PfPR2-10 (2026-08 release). The raster carries pixel-level 95% credible bounds (LCI,
#       UCI). lower/upper are the weighted regional mean of those bounds. That treats pixel errors as
#       perfectly correlated, so it is a wide, conservative model interval.
#     - ft: effective treatment (2026-08 release). A single band, no uncertainty product, so
#       lower/upper are NA. The surface is constant within Uganda (national series, no regional
#       signal), so regional ft differences come only from the surveys.
#     For both, spatial_p10/spatial_p90 give the weighted 10th-90th percentile of pixel estimates
#     inside the region. That is spatial variation, NOT an uncertainty interval; it shows how
#     heterogeneous a region is.
#
# Output: data/processed/uganda_region_inputs.{rds,csv}, figures/uganda_region_inputs.png

library(dplyr)
library(tidyr)
library(sf)
library(terra)
library(ggplot2)

years <- 2000:2025

# 1. Regions ----
# Region polygons: DHS 2014 MIS boundaries (10 sub-regions). Map labels used by the surveys to them.
bnd <- rdhs::download_boundaries(surveyId = "UG2014MIS", method = "sf")[[1]] |>
  st_make_valid()
region_lookup <- tribble(
  ~reg_id,            ~region,
  "UGMIS2014452002", "South Buganda",
  "UGMIS2014452003", "North Buganda",
  "UGMIS2014452004", "Kampala",
  "UGMIS2014452020", "East Central",
  "UGMIS2014452021", "Eastern",
  "UGMIS2014452022", "Karamoja",
  "UGMIS2014452023", "Northern",
  "UGMIS2014452009", "West Nile",
  "UGMIS2014452014", "Western",
  "UGMIS2014452015", "South West"
)
regions <- bnd |>
  inner_join(region_lookup, by = c("REG_ID" = "reg_id")) |>
  select(region)
stopifnot(nrow(regions) == 10)

# Survey label -> region (labels differ between surveys; sub-regions below these 10 are ignored)
label_lookup <- c(
  "South Buganda" = "South Buganda", "North Buganda" = "North Buganda", "Kampala" = "Kampala",
  "East Central (AIS/MIS)" = "East Central", "East Central" = "East Central",
  "Mid Eastern" = "Eastern", "Eastern" = "Eastern",
  "Mid Northern" = "Northern", "Northern" = "Northern", "North" = "Northern",
  "North East" = "Karamoja", "Karamoja" = "Karamoja",
  "West Nile" = "West Nile", "Western" = "Western", "South West" = "South West"
)

# 2. DHS/MIS survey estimates ----
dhs_raw <- rdhs::dhs_data(
  countryIds = "UG", indicatorIds = c("ML_PMAL_C_MSY", "ML_FEVT_C_ACT"), breakdown = "subnational"
)

wilson <- function(p, n, z = 1.96) {
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  list(lower = centre - half, upper = centre + half)
}

dhs <- dhs_raw |>
  # 2006 DHS used 9 regions that merge Karamoja into its neighbours, so it cannot be mapped
  filter(SurveyId != "UG2006DHS") |>
  mutate(region = unname(label_lookup[trimws(sub("^\\.+", "", CharacteristicLabel))])) |>
  filter(!is.na(region)) |>
  transmute(
    region, year = SurveyYear, survey_id = SurveyId,
    variable = if_else(IndicatorId == "ML_PMAL_C_MSY", "pfpr", "ft"),
    estimate = Value / 100,
    lower = suppressWarnings(as.numeric(CILow)) / 100,
    upper = suppressWarnings(as.numeric(CIHigh)) / 100,
    n = DenominatorUnweighted
  ) |>
  distinct() |>
  mutate(
    interval_type = if_else(
      variable == "pfpr", "95% design-based sampling CI (+-2 SE)",
      "95% binomial Wilson CI, unweighted n, no design effect (understates sampling error)"),
    is_uncertainty = TRUE,
    source = "DHS/MIS survey",
    weights = NA_character_
  )
# ft: no CI from the API, so compute the Wilson interval
w <- wilson(dhs$estimate, dhs$n)
fill_ft <- dhs$variable == "ft" & is.na(dhs$lower)
dhs$lower[fill_ft] <- w$lower[fill_ft]
dhs$upper[fill_ft] <- w$upper[fill_ft]
stopifnot(!anyNA(dhs$lower), !anyNA(dhs$upper))

# 3. MAP surfaces ----
map_stack <- function(dataset_id) {
  # getRaster prints GML envelope text, so silence it
  invisible(capture.output(
    r <- malariaAtlas::getRaster(dataset_id = dataset_id, shp = st_union(regions), year = years)
  ))
  terra::rast(lapply(seq_along(r), function(i) r[i]))
}
# Bands per year are (estimate, mask, LCI, UCI) for pfpr and (estimate) for ft
pick_band <- function(r, band) {
  nb <- nlyr(r) / length(years)
  stopifnot(nb == round(nb))
  out <- r[[seq(band, nlyr(r), by = nb)]]
  names(out) <- years
  out
}
pfpr_raw <- map_stack("Malaria__202608_Global_Pf_Parasite_Rate")
stopifnot(nlyr(pfpr_raw) == 4 * length(years))
pfpr_r <- pick_band(pfpr_raw, 1); pfpr_lci <- pick_band(pfpr_raw, 3); pfpr_uci <- pick_band(pfpr_raw, 4)
ft_r <- pick_band(map_stack("Interventions__202608_Global_Antimalarial_Effective_Treatment"), 1)
# the ft grid is offset from the PfPR grid by ~1e-5 degrees: snap it to the PfPR grid
ft_r <- terra::resample(ft_r, pfpr_r, method = "near")

# Pixel weights: population density by year from the site file (district population / area)
pop_weights <- function(template) {
  tryCatch({
    gh <- system("gh auth token", intern = TRUE)
    tok <- httr2::request("https://malariaverse-sitefiles.packit.dide.ic.ac.uk/api/auth/login/api") |>
      httr2::req_body_json(list(token = gh)) |> httr2::req_perform() |> httr2::resp_body_json()
    Sys.setenv(GITHUB_TOKEN = tok$token)
    s <- site::fetch_site(id = "20260612-145546-5b46ad30") # UGA, admin level 1 (districts)
    shp <- st_make_valid(s$shape$level_1)
    pop <- s$population$population_total |>
      group_by(name_1, year) |> summarise(par = sum(par), .groups = "drop")
    shp$area_km2 <- as.numeric(st_area(shp)) / 1e6
    layers <- lapply(years, function(y) {
      d <- pop |> filter(year == pop$year[which.min(abs(pop$year - y))]) # nearest year if out of range
      v <- vect(left_join(shp, d, by = "name_1") |> mutate(dens = par / area_km2))
      rasterize(v, template[[1]], field = "dens")
    })
    out <- rast(layers); names(out) <- years
    list(r = out, weights = "population density (site file)")
  }, error = function(e) {
    message("Population weights unavailable (", conditionMessage(e), "); using area weights")
    ones <- rep(template[[1]] * 0 + 1, length(years)); names(ones) <- years
    list(r = ones, weights = "area (population unavailable)")
  })
}
pw <- pop_weights(pfpr_r)

weighted_q <- function(x, w, p) {
  o <- order(x); x <- x[o]; w <- w[o]
  x[which(cumsum(w) / sum(w) >= p)[1]]
}
summarise_map <- function(r, variable, lci = NULL, uci = NULL) {
  ext <- function(x) terra::extract(x, vect(regions), exact = TRUE, ID = TRUE)
  e <- ext(r); w <- ext(pw$r)
  stopifnot(identical(e$ID, w$ID))
  bounds <- if (!is.null(lci)) list(lci = ext(lci), uci = ext(uci))
  bind_rows(lapply(years, function(y) {
    k <- as.character(y)
    d <- tibble(id = e$ID, v = e[[k]], w = w[[k]] * e$fraction,
                lo = if (!is.null(lci)) bounds$lci[[k]] else NA_real_,
                hi = if (!is.null(lci)) bounds$uci[[k]] else NA_real_) |>
      filter(!is.na(v), !is.na(w), w > 0)
    d |> group_by(region = regions$region[id]) |>
      summarise(estimate = weighted.mean(v, w),
                lower = if (!is.null(lci)) weighted.mean(lo, w) else NA_real_,
                upper = if (!is.null(lci)) weighted.mean(hi, w) else NA_real_,
                spatial_p10 = weighted_q(v, w, 0.1), spatial_p90 = weighted_q(v, w, 0.9),
                n = n(), .groups = "drop") |>
      mutate(year = y)
  })) |> mutate(variable = variable)
}
map_est <- bind_rows(summarise_map(pfpr_r, "pfpr", pfpr_lci, pfpr_uci),
                     summarise_map(ft_r, "ft")) |>
  mutate(
    survey_id = NA_character_,
    interval_type = if_else(
      variable == "pfpr",
      "MAP pixel 95% credible bounds, regional weighted mean (pixel errors assumed perfectly correlated, conservative)",
      "none (MAP publishes no ft uncertainty)"),
    is_uncertainty = variable == "pfpr",
    source = "MAP raster (2026-08 release)",
    weights = pw$weights
  )

# 4. Combine: one row per region x year x variable x source, NA where a source has no value ----
inputs <- bind_rows(dhs, map_est) |>
  select(region, year, variable, source, survey_id, estimate, lower, upper,
         spatial_p10, spatial_p90, interval_type, is_uncertainty, n, weights) |>
  complete(region, year = years, nesting(variable, source)) |>
  arrange(region, variable, source, year)

dir.create(here::here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
saveRDS(inputs, here::here("data", "processed", "uganda_region_inputs.rds"))
write.csv(inputs, here::here("data", "processed", "uganda_region_inputs.csv"), row.names = FALSE)

cat("rows:", nrow(inputs), " with estimate:", sum(!is.na(inputs$estimate)), "\n")
print(inputs |> filter(!is.na(estimate)) |> group_by(variable, source) |>
        summarise(years = paste(sort(unique(year)), collapse = ","), .groups = "drop"))

# 5. Figure ----
lab <- c(pfpr = "Prevalence", ft = "Effective treatment (ft)")
plot_df <- inputs |> filter(!is.na(estimate)) |>
  mutate(variable = factor(lab[variable], levels = lab))
p <- ggplot(plot_df, aes(year, estimate, colour = source, fill = source)) +
  geom_ribbon(data = filter(plot_df, !is.na(spatial_p10)), aes(ymin = spatial_p10, ymax = spatial_p90),
              alpha = 0.12, colour = NA) +
  geom_ribbon(data = filter(plot_df, grepl("MAP", source), !is.na(lower)), aes(ymin = lower, ymax = upper),
              alpha = 0.3, colour = NA) +
  geom_line(data = filter(plot_df, grepl("MAP", source))) +
  geom_pointrange(data = filter(plot_df, grepl("DHS", source)), aes(ymin = lower, ymax = upper),
                  size = 0.3) +
  facet_grid(region ~ variable, scales = "free_y") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = NULL, colour = NULL, fill = NULL,
       caption = paste("MAP dark ribbon: model 95% credible interval (prevalence only). MAP pale ribbon: spatial 10th-90th percentile of pixels.",
                       "Survey bars: 95% sampling CI (ft: binomial, no design effect).", sep = "\n")) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0), plot.caption = element_text(size = 6.5))
dir.create(here::here("figures"), showWarnings = FALSE)
ggsave(here::here("figures", "uganda_region_inputs.png"), p, width = 7, height = 13, dpi = 150)
