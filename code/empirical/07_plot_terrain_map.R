# Map of terrain ruggedness (VRM) with the sampled languages coloured by the
# terrain class used in the main analysis; inset for Brazilian Portuguese.
# Input:  data/ie_languages_terrain.csv, data/raw/vrm_1KMmd_GMTEDmd.tif
# Output: figures/empirical/terrain_map.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(tidyterra)
  library(rnaturalearth)
  library(patchwork)
  library(ggnewscale)
})
source("code/common.R")

VRM_RASTER <- Sys.getenv("VRM_RASTER", "data/raw/vrm_1KMmd_GMTEDmd.tif")
CLASS_COL  <- "terrain_25km_q90_k2"
MAIN_EXT   <- c(xmin = -25, xmax = 100, ymin = 5, ymax = 72)
INSET_EXT  <- c(xmin = -75, xmax = -35, ymin = -35, ymax = 6)
OUTLIER    <- "Portuguese: Brazilian"

SEA_COL    <- "#BACCD9"  # sea and panel background
LAND_COL   <- "#EBEBE8"  # land base
COAST_COL  <- "#728495"  # coastlines

langs <- read_csv("data/ie_languages_terrain.csv", show_col_types = FALSE) |>
  filter(!is.na(.data[[CLASS_COL]])) |>
  mutate(class  = factor(str_to_title(.data[[CLASS_COL]]), levels = c("Low", "High")),
         period = factor(if_else(historical, "Historical", "Extant"), levels = c("Extant", "Historical")))

land  <- ne_countries(scale = 50, returnclass = "sf")
coast <- ne_coastline(scale = 50, returnclass = "sf")

vrm   <- rast(VRM_RASTER)
crop_to <- function(e) mask(crop(vrm, ext(e)), vect(land))

vrm_scale <- function(guide) {
  scale_fill_gradient(name = "VRM", low = LAND_COL, high = "#2A2A2A", limits = c(0, 0.03),
                      oob = scales::squish, breaks = c(0, 0.01, 0.02, 0.03),
                      na.value = "transparent", guide = guide)
}

map_layer <- function(raster, points, ext, legend) {
  ggplot() +
    geom_sf(data = land, fill = LAND_COL, colour = NA) +
    geom_spatraster(data = raster, maxcell = 1.5e6) +
    vrm_scale(if (legend) guide_colourbar(barheight = unit(30, "pt"), barwidth = unit(5, "pt")) else "none") +
    geom_sf(data = coast, fill = NA, colour = COAST_COL, linewidth = 0.2) +
    new_scale_fill() +
    geom_point(data = points, aes(Longitude, Latitude, fill = class, shape = period),
               colour = "white", size = 1.6, stroke = 0.35) +
    scale_fill_manual(name = "Terrain class", values = TERRAIN_COLOURS, guide = if (legend) "legend" else "none") +
    scale_shape_manual(name = NULL, values = c(Extant = 21, Historical = 24), guide = if (legend) "legend" else "none") +
    guides(fill  = if (legend) guide_legend(override.aes = list(shape = 21, size = 2), order = 2) else "none",
           shape = if (legend) guide_legend(override.aes = list(fill = INK_SOFT, size = 2), order = 3) else "none") +
    coord_sf(xlim = ext[c("xmin", "xmax")], ylim = ext[c("ymin", "ymax")], expand = FALSE, crs = 4326) +
    labs(x = NULL, y = NULL)
}

main <- map_layer(crop_to(MAIN_EXT), filter(langs, Name != OUTLIER), MAIN_EXT, legend = TRUE) +
  theme_manuscript(legend_position = "right") +
  theme(panel.background = element_rect(fill = SEA_COL, colour = NA),
        axis.line = element_blank(), legend.key = element_rect(fill = "white", colour = NA),
        legend.box.just = "left", legend.spacing.y = unit(6, "pt"))

inset <- map_layer(crop_to(INSET_EXT), filter(langs, Name == OUTLIER), INSET_EXT, legend = FALSE) +
  theme_void() +
  theme(
    panel.background = element_rect(fill = SEA_COL, colour = NA),
    panel.border     = element_rect(fill = NA, colour = INK, linewidth = 0.5),
    plot.margin      = margin(0, 0, 0, 0)
  )

fig <- main + inset_element(
  inset, 
  left = 0.005, 
  bottom = 0.01, 
  right = 0.23, 
  top = 0.36, 
  align_to = "panel",
  clip = FALSE
)

save_figure("figures/empirical/terrain_map.png", fig, width = WIDTH_DOUBLE, height = 86)