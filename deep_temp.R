# Packages
suppressPackageStartupMessages({
  library(terra)
  library(ncdf4)
  library(purrr)
  library(tidyverse)
  library(stringr)
  library(future)
  library(furrr)
  library(parallelly)
})

# Settings and input data
# Load deep-marine occurrence records and define WOA extraction parameters.

deep_dat <- readRDS("data/gbif_coords.RDS") %>% 
  filter(new_hab == "marine_deep") %>% 
  filter(!is.na(depth)) %>% 
  mutate(id = 1:n()) %>% 
  rename(lat = decimalLatitude, lon = decimalLongitude) %>% 
  select(species, id, lat, lon, month, depth) %>% 
  mutate(month = as.integer(month)) 

woa_dir <- "data/woa"
woa_pattern <- "\\.nc$"

# WOA objectively analyzed mean temperature variable.
woa_var <- "t_an"

global_max_depth <- 1500
max_search_radius <- 25
max_distance_km <- 100
n_workers <- max(1, parallelly::availableCores() - 1)


# File and metadata helpers
# These functions locate monthly WOA files and read their depth, longitude,
# latitude, and variable metadata.

build_woa_file_index <- function(woa_dir, pattern = "\\.nc$") {
  ...
}

get_depth_levels_raw <- function(nc_file) {
  ...
}

get_lon_convention <- function(nc_file) {
  ...
}

inspect_woa_file <- function(nc_file) {
  ...
}


# WOA variable and depth helpers
# These functions isolate the requested WOA variable and ensure that the depth
# vector matches the number of raster layers available for that variable.

get_var_layer_idx <- function(r, var = "t_an") {
  ...
}

subset_woa_var <- function(r, var = "t_an") {
  ...
}

align_depth_levels <- function(nc_file, var = "t_an") {
  ...
}


# Coordinate, profile, and interpolation helpers
# These functions standardize longitude values, extract vertical temperature
# profiles, identify usable profile depth, and interpolate temperature at a
# target occurrence depth.

normalize_lon <- function(lon, convention = c("neg180_180", "0_360")) {
  ...
}

extract_profile <- function(r, lon, lat, var = "t_an") {
  ...
}

profile_max_valid_depth <- function(profile_vals, depth_levels) {
  ...
}

interp_temp_at_depth <- function(profile_vals, depth_levels, target_depth) {
  ...
}

haversine_km <- function(lon1, lat1, lon2, lat2) {
  ...
}


# Neighbor-search helper
# If the local WOA cell does not contain a profile deep enough for the occurrence,
# this function searches nearby cells and returns the nearest profile that reaches
# the target depth.

find_nearest_deep_profile <- function(r, lon, lat, target_depth, depth_levels,
                                      var = "t_an",
                                      max_radius = 25,
                                      max_distance_km = 100) {
  ...
}


# Single-occurrence prediction helper
# This function estimates temperature for one occurrence by first trying the local
# profile, then using the nearest suitable profile if the local profile is too
# shallow. Depths greater than global_max_depth are capped.

predict_woa_temp_one_month <- function(lat, lon, depth,
                                       r,
                                       depth_levels,
                                       lon_convention,
                                       var = "t_an",
                                       max_search_radius = 25,
                                       max_distance_km = 100,
                                       global_max_depth = 1500) {
  ...
}


# Local-profile first pass
# This faster first pass extracts and interpolates local profiles only, flagging
# records that require the neighbor-search step.

predict_local_only_month <- function(dat_m, r, depth_levels, lon_convention,
                                     var = "t_an",
                                     lat_col = "lat",
                                     lon_col = "lon",
                                     depth_col = "depth",
                                     global_max_depth = 1500) {
  ...
}


# Table-level prediction wrapper
# This function splits occurrences by month, loads the corresponding WOA file,
# applies the local-profile pass, and optionally resolves unresolved records with
# the neighbor-search step in parallel.

predict_woa_temp_tbl_parallel <- function(occ,
                                          woa_files,
                                          depth_levels,
                                          lon_convention,
                                          var = "t_an",
                                          lat_col = "lat",
                                          lon_col = "lon",
                                          month_col = "month",
                                          depth_col = "depth",
                                          max_search_radius = 25,
                                          max_distance_km = 100,
                                          global_max_depth = 1500,
                                          workers = max(1, parallelly::availableCores() - 1),
                                          two_stage = TRUE) {
  ...
}


# Diagnostic helper
# Extracts a full local depth-temperature profile for visual inspection or
# troubleshooting.

get_profile_tbl <- function(lat, lon, month,
                            woa_files,
                            depth_levels,
                            lon_convention,
                            var = "t_an") {
  ...
}


# Run WOA extraction
# Build the monthly file index, align metadata, and predict occurrence-level
# temperatures.

woa_files <- build_woa_file_index(woa_dir, woa_pattern)
depth_levels <- align_depth_levels(woa_files$file[1], var = woa_var)
lon_convention <- get_lon_convention(woa_files$file[1])

occ_pred <- predict_woa_temp_tbl_parallel(
  occ = deep_dat,
  woa_files = woa_files,
  depth_levels = depth_levels,
  lon_convention = lon_convention,
  var = woa_var,
  lat_col = "lat",
  lon_col = "lon",
  month_col = "month",
  depth_col = "depth",
  max_search_radius = max_search_radius,
  max_distance_km = max_distance_km,
  global_max_depth = global_max_depth,
  workers = n_workers,
  two_stage = TRUE
)


# Summarize and save species-level estimates
# Save occurrence-level WOA estimates, then summarize median and central 95%
# temperature range for each species.

saveRDS(occ_pred, "data/occurrences_with_woa.RDS")

deep_dat_sum <- deep_dat %>% 
  left_join(occ_pred %>% select(id, woa_temp), by = "id") %>%
  group_by(species) %>%
  summarize(
    med_C   = median(woa_temp, na.rm = TRUE),
    min_C   = quantile(woa_temp, 0.025, na.rm = TRUE),
    max_C   = quantile(woa_temp, 0.975, na.rm = TRUE),
    range_C = max_C - min_C,
    .groups = "drop"
  )

saveRDS(deep_dat_sum, "data/deep_sp_with_woa.RDS")