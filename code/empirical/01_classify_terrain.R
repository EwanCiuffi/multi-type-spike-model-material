# Terrain ruggedness per language: 90th-percentile Vector Ruggedness Measure (VRM)
# within 25 km and 50 km buffers, discretised by optimal 1-D k-means (k = 2, 3).
# Input:  data/ie-languages.csv, data/raw/vrm_1KMmd_GMTEDmd.tif (EarthEnv)
# Output: data/ie_languages_terrain.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(terra)
  library(Ckmeans.1d.dp)
})

INPUT_CSV  <- "data/ie-languages.csv"
OUTPUT_CSV <- "data/ie_languages_terrain.csv"
VRM_RASTER <- Sys.getenv("VRM_RASTER", "data/raw/vrm_1KMmd_GMTEDmd.tif")
MOLLWEIDE  <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
BUFFERS_M  <- c(25000, 50000)
QUANTILE   <- 0.90

# Locations are the IE-CoR reference points except where these do not mark where the variety is
# or was spoken; the original IE-CoR coordinates are kept in Latitude_IECoR/Longitude_IECoR.
COORD_OVERRIDES <- tribble(
  ~Name,                   ~lon,   ~lat,  ~location_adjustment,
  "Portuguese: Brazilian", -46.63, -23.55, "IE-CoR point is in the Atlantic off Portugal (placed for map display); set on Sao Paulo",
  "Tocharian A",            86.57,  42.06, "IE-CoR point is midway between the two text-find areas, in the mountains between them; set on Karashahr (Agni), next to Shorchuk"
)

langs <- read_csv(INPUT_CSV, show_col_types = FALSE) |>
  filter(!is.na(Latitude), !is.na(Longitude)) |>
  mutate(Latitude_IECoR = Latitude, Longitude_IECoR = Longitude) |>
  left_join(COORD_OVERRIDES, by = "Name") |>
  mutate(Longitude = coalesce(lon, Longitude), Latitude = coalesce(lat, Latitude)) |>
  select(-lon, -lat)
stopifnot(all(COORD_OVERRIDES$Name %in% langs$Name))

langs_sf <- st_as_sf(langs, coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) |>
  st_transform(MOLLWEIDE)

vrm <- rast(VRM_RASTER) |>
  crop(ext(st_as_sf(langs, coords = c("Longitude", "Latitude"), crs = 4326))) |>
  project(MOLLWEIDE)

label_clusters <- function(values, k) {
  out <- rep(NA_character_, length(values))
  ok  <- !is.na(values)
  levels_k <- if (k == 2) c("low", "high") else c("low", "medium", "high")
  out[ok] <- levels_k[Ckmeans.1d.dp(values[ok], k = k)$cluster]
  out
}

for (buffer in BUFFERS_M) {
  tag  <- paste0(buffer / 1000, "km_q", QUANTILE * 100)
  vals <- terra::extract(vrm, buffer(vect(langs_sf), width = buffer),
                         fun = quantile, probs = QUANTILE, na.rm = TRUE)[[2]]
  langs[[paste0("vrm_", tag)]]             <- vals
  langs[[paste0("terrain_", tag, "_k2")]]  <- label_clusters(vals, 2)
  langs[[paste0("terrain_", tag, "_k3")]]  <- label_clusters(vals, 3)
  message(tag, ": k=2 ", paste(names(table(langs[[paste0("terrain_", tag, "_k2")]])),
                               table(langs[[paste0("terrain_", tag, "_k2")]]), collapse = " "))
}

write_csv(langs, OUTPUT_CSV)
message("Wrote ", OUTPUT_CSV)
