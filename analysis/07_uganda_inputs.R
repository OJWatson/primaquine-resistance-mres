# Uganda regional inputs: one harmonised consensus of prevalence and effective treatment (ft) with bounds,
# plus kelch13 selection coefficients, on the 10 Uganda MIS/DHS sub-regions (DHS 2014 MIS boundaries).
#
# Sources (per region x year x variable): site file (district pfpr2_10, tx_cov), MAP 2026-08 rasters
# (PfPR2-10, effective treatment), DHS/MIS surveys (6-59 month microscopy prevalence, ACT among febrile
# children). District and raster values are aggregated to regions with the same population weights.
# Consensus rule: only site and MAP pool (same quantity). estimate = mean of pooled estimates;
# lower/upper = min of lowers / max of uppers (a source without bounds contributes its estimate). This
# spans each source's own uncertainty and their disagreement; it is deliberately conservative, not a
# precision-weighted meta-analytic pool.
# Prevalence: DHS/MIS (6-59 month microscopy) is a different quantity, so it is an observation for the plot only.
# ft: site and MAP are near-national and carry no regional signal, so the pooled curve is calibrated per region
# to the DHS/MIS ACT-use surveys: factor = mean over survey years of DHS / pooled; factor bounds = min of
# DHS lower / pooled and max of DHS upper / pooled (spanning survey error and year-to-year instability of the
# region's relative position). ft = pooled * factor in every year, clamped to [0, 1]. This assumes a region's
# treatment coverage relative to the national level is stable over time, which is what lets a factor
# estimated from survey years apply to non-survey years.
# Selection coefficients (Meier-Scherling et al. 2025, Lancet Microbe) are per sentinel district; they are
# mapped to the region containing the district and are one value per region, repeated across years.
#
# Output: data/processed/uganda_region_inputs.{rds,csv} (consensus), uganda_region_sources.csv (per source),
# figures/uganda_region_inputs.png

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

# Site file (UGA, admin level 1 districts), fetched once: population weights and district estimates.
# Cached locally so reruns are fast; the packit login uses the gh token (never printed).
site_cache <- file.path(tempdir(), "uga_site.rds")
if (file.exists(site_cache)) {
  s <- readRDS(site_cache)
} else {
  gh <- system("gh auth token", intern = TRUE)
  tok <- httr2::request("https://malariaverse-sitefiles.packit.dide.ic.ac.uk/api/auth/login/api") |>
    httr2::req_body_json(list(token = gh)) |> httr2::req_perform() |> httr2::resp_body_json()
  Sys.setenv(GITHUB_TOKEN = tok$token)
  s <- site::fetch_site(id = "20260612-145546-5b46ad30")
  saveRDS(s, site_cache)
}
shp <- st_make_valid(s$shape$level_1)
pop <- s$population$population_total |>
  group_by(name_1, urban_rural, year) |> summarise(par = sum(par), .groups = "drop")

# Pixel weights: population density by year (district population / area)
pop_weights <- function(template) {
  pop_d <- pop |> group_by(name_1, year) |> summarise(par = sum(par), .groups = "drop")
  shp$area_km2 <- as.numeric(st_area(shp)) / 1e6
  layers <- lapply(years, function(y) {
    d <- pop_d |> filter(year == pop_d$year[which.min(abs(pop_d$year - y))]) # nearest year if out of range
    v <- vect(left_join(shp, d, by = "name_1") |> mutate(dens = par / area_km2))
    rasterize(v, template[[1]], field = "dens")
  })
  out <- rast(layers); names(out) <- years
  list(r = out, weights = "population density (site file)")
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
    source = "MAP", survey_id = NA_character_,
    interval_type = if_else(
      variable == "pfpr",
      "MAP pixel 95% credible bounds, regional weighted mean (pixel errors assumed perfectly correlated, conservative)",
      "none (MAP publishes no ft uncertainty)")
  )

# 4. Site-file district estimates, rasterised per year and aggregated with the same weights ----
# pfpr2_10 and tx_cov (effective treatment) are district x urban/rural x year; combine urban/rural by population.
site_dist <- s$prevalence |> select(name_1, urban_rural, year, pfpr2_10 = pfpr) |>
  full_join(s$interventions$treatment$implementation |>
              group_by(name_1, urban_rural, year) |> summarise(tx_cov = mean(tx_cov), .groups = "drop"),
            by = c("name_1", "urban_rural", "year")) |>
  left_join(pop, by = c("name_1", "urban_rural", "year")) |>
  group_by(name_1, year) |>
  summarise(across(c(pfpr2_10, tx_cov), ~ weighted.mean(.x, par, na.rm = TRUE)), .groups = "drop")
site_raster <- function(field) {
  layers <- lapply(years, function(y) {
    v <- vect(left_join(shp, filter(site_dist, year == y), by = "name_1"))
    rasterize(v, pfpr_r[[1]], field = field)
  })
  out <- rast(layers); names(out) <- years
  out
}
site_est <- bind_rows(summarise_map(site_raster("pfpr2_10"), "pfpr"),
                      summarise_map(site_raster("tx_cov"), "ft")) |>
  mutate(source = "Site file", survey_id = NA_character_, lower = NA_real_, upper = NA_real_,
         interval_type = "none (site file gives a point estimate)")

# 5. Consensus: pool site and MAP; ft is then calibrated to DHS/MIS by region ----
pooled <- bind_rows(map_est, site_est) |> filter(!is.na(estimate)) |>
  mutate(lo = coalesce(lower, estimate), hi = coalesce(upper, estimate))
consensus <- pooled |>
  group_by(region, year, variable) |>
  summarise(est = mean(estimate), lower = min(lo), upper = max(hi), n_sources = n(),
            sources = paste(sort(source), collapse = ", "), .groups = "drop") |>
  rename(estimate = est)

# ft calibration: scale the pooled curve by each region's survey-to-model ratio (assumes stable relative position)
ft_model <- consensus |> filter(variable == "ft") |>
  select(region, year, model = estimate, model_lo = lower, model_hi = upper, n_pooled = n_sources)
ft_factor <- dhs |> filter(variable == "ft") |>
  inner_join(ft_model, by = c("region", "year")) |>
  group_by(region) |>
  summarise(factor = mean(estimate / model), factor_lo = min(lower / model), factor_hi = max(upper / model),
            .groups = "drop")
stopifnot(setequal(ft_factor$region, regions$region))
clamp01 <- function(x) pmin(pmax(x, 0), 1)
ft_cal <- ft_model |> left_join(ft_factor, by = "region") |>
  mutate(estimate = clamp01(model * factor),
         lower = pmin(clamp01(model_lo * factor_lo), estimate),
         upper = pmax(clamp01(model_hi * factor_hi), estimate),
         variable = "ft", n_sources = n_pooled + 1L, sources = "Site file, MAP, DHS/MIS (regional calibration)")
consensus <- bind_rows(filter(consensus, variable != "ft"),
                       ft_cal |> select(region, year, variable, estimate, lower, upper, n_sources, sources,
                                        ft_model = model, ft_region_factor = factor))
grid <- expand_grid(region = regions$region, year = years)
consensus_wide <- grid |>
  left_join(
    consensus |> select(-ft_model, -ft_region_factor) |>
      pivot_wider(names_from = variable, values_from = c(estimate, lower, upper, n_sources, sources),
                  names_glue = "{variable}_{.value}"),
    by = c("region", "year")) |>
  left_join(
    ft_cal |> select(region, year, ft_model = model, ft_region_factor = factor),
    by = c("region", "year")) |>
  rename(pfpr = pfpr_estimate, ft = ft_estimate) |>
  select(region, year, pfpr, pfpr_lower, pfpr_upper, pfpr_n_sources, pfpr_sources,
         ft, ft_lower, ft_upper, ft_model, ft_region_factor, ft_n_sources, ft_sources)

# 6. Kelch13 selection coefficients, sentinel district -> region containing it ----
paper_csv <- tempfile(fileext = ".csv")
download.file("https://raw.githubusercontent.com/bailey-lab/selmar/HEAD/analysis/figures/Figure3_selection_coefficient/Uganda/Uganda_selection_ceof_freq.csv",
              paper_csv, quiet = TRUE)
markers <- c("469Y", "675V", "K13", "469F", "441L") # K13 = all k13 mutations combined
sel <- read.csv(paper_csv) |>
  transmute(district = trimws(District), marker = trimws(mutation),
            estimate, lower = conf.low, upper = conf.high) |>
  filter(district != "Uganda", marker %in% markers)
# Sentinel district -> region, from a spatial join of district centroids onto the region polygons.
# Held as a table so the script needs no district shapefile. Rukiga was split from Kabale and sits
# in the same region. Kampala and South Buganda have no sentinel district, so their coefficients are NA.
dist_region <- tribble(
  ~district,  ~region,
  "Jinja",    "East Central",
  "Tororo",   "Eastern",
  "Kaabong",  "Karamoja",
  "Katakwi",  "Karamoja",
  "Mubende",  "North Buganda",
  "Agago",    "Northern",
  "Kole",     "Northern",
  "Lamwo",    "Northern",
  "Kanungu",  "South West",
  "Rukiga",   "South West",
  "Arua",     "West Nile",
  "Koboko",   "West Nile",
  "Hoima",    "Western",
  "Kasese",   "Western"
)
stopifnot(setequal(dist_region$district, unique(sel$district)),
          all(dist_region$region %in% regions$region))
# Several districts in one region: average the coefficients (and bounds) across them
sel_region <- sel |> left_join(dist_region, by = "district") |>
  group_by(region, marker) |>
  summarise(estimate = mean(estimate), lower = mean(lower), upper = mean(upper), .groups = "drop") |>
  pivot_wider(names_from = marker, values_from = c(estimate, lower, upper), names_glue = "sel_{marker}_{.value}") |>
  select(region, all_of(as.vector(t(outer(paste0("sel_", markers), c("_estimate", "_lower", "_upper"), paste0)))))
sel_region <- regions |> st_drop_geometry() |> left_join(sel_region, by = "region") |>
  left_join(dist_region |> group_by(region) |> summarise(sel_districts = paste(sort(district), collapse = ", ")),
            by = "region")

inputs <- consensus_wide |> left_join(sel_region, by = "region") |> arrange(region, year)
stopifnot(nrow(inputs) == 10 * length(years), !anyDuplicated(inputs[c("region", "year")]))

# 7. Per-source observations (for the plot) ----
sources <- bind_rows(
  dhs |> mutate(source = "DHS/MIS",
                role = if_else(variable == "ft", "calibrates the ft consensus (regional factor, not pooled)",
                               "observation only (different quantity, not pooled)")),
  map_est |> mutate(role = "pooled"),
  site_est |> mutate(role = "pooled")
) |>
  select(region, year, variable, source, role, estimate, lower, upper, spatial_p10, spatial_p90,
         interval_type, survey_id, n) |>
  arrange(variable, region, source, year)

dir.create(here::here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
saveRDS(inputs, here::here("data", "processed", "uganda_region_inputs.rds"))
write.csv(inputs, here::here("data", "processed", "uganda_region_inputs.csv"), row.names = FALSE)
write.csv(sources, here::here("data", "processed", "uganda_region_sources.csv"), row.names = FALSE)

cat("rows:", nrow(inputs), " pfpr consensus:", sum(!is.na(inputs$pfpr)), " ft consensus:", sum(!is.na(inputs$ft)),
    " pfpr one source:", sum(inputs$pfpr_n_sources == 1, na.rm = TRUE),
    " ft one source:", sum(inputs$ft_n_sources == 1, na.rm = TRUE), "\n")

# 8. Figure ----
lab <- c(pfpr = "Prevalence", ft = "Effective treatment (ft)")
cols <- c(Consensus = "black", "Site file" = "#1b9e77", MAP = "#d95f02", "DHS/MIS" = "#7570b3")
cons_long <- consensus |> mutate(source = "Consensus")
plot_src <- sources |> filter(!is.na(estimate))
fac <- function(d) mutate(d, variable = factor(lab[variable], levels = lab))
p <- ggplot() +
  geom_ribbon(data = fac(cons_long), aes(year, ymin = lower, ymax = upper), fill = "grey60", alpha = 0.35) +
  geom_line(data = fac(filter(plot_src, role == "pooled")), aes(year, estimate, colour = source),
            linewidth = 0.4, alpha = 0.7) +
  geom_line(data = fac(filter(cons_long, variable == "ft")), aes(year, ft_model), colour = "black",
            linetype = "dashed", linewidth = 0.3, alpha = 0.5) +
  geom_line(data = fac(cons_long), aes(year, estimate, colour = source), linewidth = 0.7) +
  geom_pointrange(data = fac(filter(plot_src, source == "DHS/MIS")),
                  aes(year, estimate, ymin = lower, ymax = upper, colour = source), size = 0.3) +
  facet_grid(region ~ variable, scales = "free_y") +
  scale_colour_manual(values = cols, breaks = names(cols)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = NULL, colour = NULL,
       caption = paste("Black line and grey band: consensus (mean of site and MAP, ft then calibrated; band spans both sources' bounds and their disagreement).",
                       "Light lines: pooled sources. DHS/MIS points (95% CI): 6-59 month microscopy prevalence (not pooled) and ACT use among febrile children.",
                       "ft: pooled curve (dashed) scaled per region to the DHS/MIS ACT surveys, assuming relative position to the national level is stable over time.",
                       sep = "\n")) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0), plot.caption = element_text(size = 6.5, hjust = 0), plot.caption.position = "plot")
dir.create(here::here("figures"), showWarnings = FALSE)
ggsave(here::here("figures", "uganda_region_inputs.png"), p, width = 7, height = 13, dpi = 150)
