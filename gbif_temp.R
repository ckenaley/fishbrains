## Load packages
## -----------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(purrr)
  library(lubridate)
  library(terra)
  library(readxl)
  library(rgbif)
  library(parallel)
  library(rnaturalearth)
  library(sf)
  library(mapview)
  library(cowplot)
  library(caret)
  library(ranger)
  library(tidymv)
  library(mgcv)
  library(zoo)
  library(geosphere)
})

## -----------------------------
## GBIF occurrence helper
## -----------------------------
get_coord <- function(sp){
  rgbif::occ_data(
    scientificName = sp,
    hasCoordinate  = TRUE,
    basisOfRecord  = "PRESERVED_SPECIMEN",
    limit          = 2000,
    year           = "1900,2025",
    month          = "1,12"
  )$data
}

## -----------------------------
## Load trait, habitat, and environment data
## -----------------------------

brain_fec_dat <- readRDS("data/brain_data.RDS")
hab <- read_csv("data/all_habitat.csv") %>%
  filter(new_hab != "NA",Species %in% brain_fec_dat$Species) %>% 
  mutate(anad=ifelse(anad!="anad","nonanad","anad"))


sp <- brain_fec_dat$Species

env <- tibble(
  new_hab = c("marine_notdeep","marine_deep","reef","fresh"),
  env     = c("marine","marine","marine","fresh")
)


## -----------------------------
## Retrieve GBIF occurrence records
## This block is optional; saved coordinates can be loaded from gbif_coords.RDS.
## -----------------------------

if(F){
  coords_l <- mclapply(hab$Species, get_coord, mc.cores = 1)
  
  
  coords <- coords_l %>%
    bind_rows() %>%
    dplyr::select(
      scientificName, genus, species,
      decimalLatitude, decimalLongitude,
      eventDate, year, month, day,
      depth, depthAccuracy
    ) %>%
    mutate(
      Species = species,
      month   = sprintf("%02d", as.integer(month)),
      date    = as.Date(eventDate)
    ) %>%
    left_join(hab %>% left_join(env, by = "new_hab"), by = "Species")
  
  saveRDS(coords,"data/gbif_coords.RDS")
}

coords <- readRDS("data/gbif_coords.RDS")

## -----------------------------
## Classify occurrence points as marine or "terrestrial"
## -----------------------------
land <- ne_countries(scale = "medium", returnclass = "sf")

is_marine <- function(lon, lat, land_sf = land) {
  
  pt <- st_as_sf(
    data.frame(lon = lon, lat = lat),
    coords = c("lon","lat"),
    crs = 4326
  )
  
  on_land <- lengths(st_intersects(pt, land_sf)) > 0
  !on_land
}

coords <- coords %>%
  mutate(is_mar = is_marine(lat = decimalLatitude, lon = decimalLongitude))

mar   <- coords %>% filter(is_mar == TRUE  & env == "marine")
fresh <- coords %>% filter(is_mar == FALSE & env != "marine")

## -----------------------------
## Optional mapping helper
## -----------------------------
map_points <- function(.data,
                       lon = decimalLongitude,
                       lat = decimalLatitude,
                       pad = 1) {
  
  lon <- rlang::ensym(lon)
  lat <- rlang::ensym(lat)
  
  pts <- .data %>%
    transmute(.lon = !!lon, .lat = !!lat) %>%
    filter(!is.na(.lon), !is.na(.lat)) %>%
    st_as_sf(coords = c(".lon", ".lat"), crs = 4326)
  
  mapview(pts)
}

############################################################
## Extract monthly environmental temperatures at occurrence localities
## Marine records use COBE SST; freshwater records use ERA5-Land 2-m air temperature.
############################################################

## -----------------------------
## Load temperature rasters
## -----------------------------
era5_nc <- "data/era5land_t2m_monthly_1996_2026.nc"  # t2m in Kelvin from Copernicus ERA5-Land dataset 
sst_nc  <- "data/sst.mon.mean.nc"                    # COBE monthly SST (°C) from NOAA's Physical Sciences Library at https://psl.noaa.gov.

## -----------------------------
## Convert longitudes to the raster convention
## -----------------------------
lon_to_dataset <- function(lon) {
  ifelse(lon < 0, lon + 360, lon)
}

## -----------------------------
## Load ERA5-Land temperature layers and name them by year-month
## -----------------------------
load_era5_t2m <- function(nc_path) {
  if (!file.exists(nc_path)) stop("ERA5-Land NetCDF not found: ", nc_path)
  
  r <- terra::rast(nc_path)
  
  tvals <- gsub("t2m_valid_time=", "", names(r)) %>% suppressWarnings(as.numeric())
  if (all(!is.na(tvals))) {
    tvals <- as.POSIXct(as.numeric(tvals), origin = "1970-01-01", tz = "UTC")
    y <- year(as.Date(tvals))
    m <- month(as.Date(tvals))
    ym <- paste0(y, "-", sprintf("%02d", m))
  } else {
    stop("Could not determine time dimension for ERA5 raster; check NetCDF time metadata.")
  }
  
  names(r) <- ym
  r
}

t2m <- load_era5_t2m(era5_nc)
t2m_months <- names(t2m)
t2m_yrs <- unique(substr(t2m_months, 1, 4))

## -----------------------------
## Extract ERA5-Land temperature for a coordinate and month
## -----------------------------
get_era5_monthly_C <- function(lat, lon, month, yrs = t2m_yrs) {
  
  lon <- lon_to_dataset(lon)
  
  ym_candidates <- paste0(yrs, "-", month)
  idx <- match(ym_candidates, t2m_months)
  idx <- idx[!is.na(idx)][1]
  if (is.na(idx)) return(NA_real_)
  
  lyr <- t2m[[idx]]
  
  v <- terra::extract(
    lyr,
    terra::vect(
      data.frame(lon = lon, lat = lat),
      geom = c("lon", "lat"),
      crs  = "EPSG:4326"
    )
  )[,-1] %>%
    unlist() %>%
    mean(na.rm = TRUE)
  
  as.numeric(v) - 273.15
}

if (!file.exists(sst_nc)) stop("SST NetCDF not found: ", sst_nc)
sst <- terra::rast(sst_nc)

get_SST_monthly_C <- function(lat, lon, month) {
  
  lon <- lon_to_dataset(lon)
  yrs <- t2m_yrs
  
  ym_candidates <- paste0(yrs, "-", month, "-01")
  tt <- as.character(terra::time(sst))
  
  keep <- ym_candidates %in% tt
  if (!any(keep)) return(NA_real_)
  
  target <- ym_candidates[which(keep)[1]]
  lyr <- terra::subset(sst, tt == target)
  
  v <- terra::extract(
    lyr,
    terra::vect(
      data.frame(lon = lon, lat = lat),
      geom = c("lon", "lat"),
      crs  = "EPSG:4326"
    )
  )[,-1] %>%
    unlist() %>%
    mean(na.rm = TRUE)
  
  as.numeric(v)
}

############################################################
## Vectorized temperature extraction
############################################################

## Build unique coordinate-month lookup keys
keys_all <- coords %>%
  distinct(decimalLatitude, decimalLongitude, month, env,anad) %>%
  mutate(lon360 = lon_to_dataset(decimalLongitude))

## Create a single terra vector for unique occurrence points
keys_v <- terra::vect(
  keys_all %>% transmute(lon = lon360, lat = decimalLatitude),
  geom = c("lon","lat"),
  crs  = "EPSG:4326"
)

## Vectorized ERA5-Land extraction by month
extract_era5_month_vec <- function(month_vec, yrs = t2m_yrs) {
  # Process one month at a time to avoid repeated raster subsetting.
  out <- rep(NA_real_, length(month_vec))
  
  u_months <- unique(month_vec)
  for (mm in u_months) {
    ym_candidates <- paste0(yrs, "-", mm)
    idx <- match(ym_candidates, t2m_months)
    idx <- idx[!is.na(idx)][1]
    if (is.na(idx)) next
    
    lyr <- t2m[[idx]]
    v <- terra::extract(lyr, keys_v)[,2]
    out[month_vec == mm] <- as.numeric(v[month_vec == mm]) - 273.15
  }
  
  out
}

## Vectorized SST extraction by month
extract_sst_month_vec <- function(month_vec, yrs = t2m_yrs) {
  out <- rep(NA_real_, length(month_vec))
  
  tt <- as.character(terra::time(sst))
  u_months <- unique(month_vec)
  
  for (mm in u_months) {
    ym_candidates <- paste0(yrs, "-", mm, "-01")
    keep <- ym_candidates %in% tt
    if (!any(keep)) next
    
    target <- ym_candidates[which(keep)[1]]
    lyr <- terra::subset(sst, tt == target)
    
    v <- terra::extract(lyr, keys_v)[,2]
    out[month_vec == mm] <- as.numeric(v[month_vec == mm])
  }
  
  out
}

extract_both_month_vec <- function(month_vec, yrs = t2m_yrs) {
  
  out1 <- rep(NA_real_, length(month_vec))
  
  u_months <- unique(month_vec)
  for (mm in u_months) {
    ym_candidates <- paste0(yrs, "-", mm)
    idx <- match(ym_candidates, t2m_months)
    idx <- idx[!is.na(idx)][1]
    if (is.na(idx)) next
    
    lyr <- t2m[[idx]]
    v <- terra::extract(lyr, keys_v)[,2]
    out1[month_vec == mm] <- as.numeric(v[month_vec == mm]) - 273.15
  }
  
  
  out2 <- rep(NA_real_, length(month_vec))
  
  tt <- as.character(terra::time(sst))
  
  for (mm in u_months) {
    ym_candidates <- paste0(yrs, "-", mm, "-01")
    keep <- ym_candidates %in% tt
    if (!any(keep)) next
    
    target <- ym_candidates[which(keep)[1]]
    lyr <- terra::subset(sst, tt == target)
    
    v <- terra::extract(lyr, keys_v)[,2]
    out2[month_vec == mm] <- as.numeric(v[month_vec == mm])
  }
  
  mean(c(out1,out2),na.rm=T)
}

## Assign temperature estimates by environment type
keys_all <- keys_all %>%
  mutate(
    temp_month_C = case_when(
      env == "marine" ~ extract_sst_month_vec(month),
      env != "marine" ~ extract_era5_month_vec(month),
      anad == "anad" ~ extract_both_month_vec(month),
      TRUE            ~ NA_real_
    ),
    temp_source = if_else(env == "marine", "COBE_monthly_SST", "ERA5-Land_monthly_t2m"),
    temp_souce=if_else(anad=="anad","mean_of_SST_t2m",temp_source)
  )

## Join temperature estimates back to occurrence records
lookup <- keys_all %>%
  dplyr::select(decimalLatitude, decimalLongitude, month, env,anad, temp_month_C, temp_source)

coords <- coords %>%
  left_join(lookup, by = c("decimalLatitude","decimalLongitude","month","env","anad"))


## Split marine and freshwater records with temperature estimates
mar   <- coords %>% filter(is_mar == TRUE  & env == "marine")
fresh <- coords %>% filter(is_mar == FALSE & env != "marine")

## Summarize occurrence-level temperatures by species
mar_sum <- mar %>%
  group_by(Species,env,anad) %>%
  summarize(
    med_C   = median(temp_month_C, na.rm = TRUE),
    min_C   = quantile(temp_month_C, 0.025, na.rm = TRUE),
    max_C   = quantile(temp_month_C, 0.975, na.rm = TRUE),
    range_C = max_C - min_C,
    .groups = "drop"
  )

fresh_sum <- fresh %>%
  group_by(Species) %>%
  summarize(
    med_C   = median(temp_month_C, na.rm = TRUE),
    min_C   = quantile(temp_month_C, 0.025, na.rm = TRUE),
    max_C   = quantile(temp_month_C, 0.975, na.rm = TRUE),
    range_C = max_C - min_C,
    .groups = "drop"
  )


############################################################
## Freshwater air-to-water temperature correction
############################################################

global_airwater_temps_covs <- read.csv("data/global_airwater_temps_covs.csv")
global_airwater_temps_covs$month <- lubridate::month(global_airwater_temps_covs$month)
global_airwater_temps_covs$ID <- factor(global_airwater_temps_covs$ID)

globolakes_dat <- read.csv("data/GloboLakes_series.csv")
globolakes_dat$year  <- lubridate::year(as.Date(globolakes_dat$date))
globolakes_dat$dated <- zoo::as.Date(globolakes_dat$date)

# Restrict GloboLakes data to 2006 onward.
globolakes_dat <- dplyr::filter(globolakes_dat, year >= 2006)

# Exclude lakes with limited time-series data.
toremove <- names(which(table(globolakes_dat$ID) < 100))
globolakes_dat <- globolakes_dat[!(globolakes_dat$ID %in% toremove), ]

# Extract lake coordinates.
globolakes_coord <- globolakes_dat %>%
  dplyr::select(ID, lat, lon) %>%
  distinct()

# Maximum distance allowed between an occurrence and a lake centroid.
max_lake_center_km=500

## Assign each freshwater occurrence to the nearest lake
nearest_lakeid <- function(lat, lon, lk = globolakes_coord, max_km = max_lake_center_km) {
  d_m <- geosphere::distHaversine(
    p1 = cbind(lk$lon, lk$lat),
    p2 = c(lon, lat)
  )
  i <- which.min(d_m)
  if (length(i) == 0 || is.infinite(d_m[i]) || d_m[i] > max_km * 1000) return(NA_integer_)
  lk$ID[i]
}

fresh <- fresh %>%
  rowwise() %>%
  mutate(ID = nearest_lakeid(lat = decimalLatitude, lon = decimalLongitude)) %>%
  ungroup()

global_airwater_temps_covs_sub <- subset(global_airwater_temps_covs, measure == "mean")

## Fit or load the air-to-water temperature model
if(F){
  nc <- parallel::detectCores() - 1
  cl <- if (parallel::detectCores() > 1) parallel::makeCluster(nc) else NULL
  
  system.time(
    br_monthly <- mgcv::bam(
      watertemps ~ s(airtemps, k = 20) + s(ID, bs = "re"),
      method = "REML",
      data = global_airwater_temps_covs_sub,
      chunk.size = 5000,
      cluster = cl
    )
  )
  
  if (!is.null(cl)) parallel::stopCluster(cl)
  summary(br_monthly)
  
  
  saveRDS(br_monthly, "data/LSWT_monthly_bam.RDS")
}

br_monthly <- readRDS("data/LSWT_monthly_bam.RDS")

## Predict lake-surface water temperature
gam_pred <- function(mod = br_monthly, temp, id){
  if(!is.na(id)) pt <- predict_gam(mod, values = list(airtemps = temp, ID = id))$fit
  if(is.na(id)) pt <- predict_gam(mod, values = list(airtemps = temp, ID = NULL),exclude_terms = "s(ID)")$fit # If no nearby lake is available, use the global model without the lake random effect.
  return(pt)
}

fresh <- fresh%>%
  group_by(ID) %>% 
  rowwise() %>% 
  mutate(temp_pred = gam_pred(temp = temp_month_C, id = ID)) %>%
  ungroup()

# Diagnostic plot of air-temperature input versus predicted water temperature.
fresh %>%
  ggplot(aes(temp_month_C, temp_pred, group = factor(ID))) +
  geom_point(alpha = 0.1) +
  stat_smooth(
    geom = "line",
    method = "gam",
    formula = y ~ s(x),
    se = FALSE,
    linewidth = 0.5,
    alpha = 0.75,
    color = "gray95"
  ) +
  geom_abline(slope = 1, intercept = 0, lwd = 1, lty = "dashed", color = "gray50") +
  theme_classic()



fresh_sum <- fresh %>%
  group_by(Species,env,anad) %>%
  summarize(
    med_C   = median(temp_pred, na.rm = TRUE),
    min_C   = quantile(temp_pred, 0.025, na.rm = TRUE),
    max_C   = quantile(temp_pred, 0.975, na.rm = TRUE),
    range_C = max_C - min_C,
    .groups = "drop"
  )

all_sum <- bind_rows(fresh_sum,mar_sum)

saveRDS(all_sum,"data/temp_dat.RDS")

