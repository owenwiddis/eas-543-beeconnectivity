# Kent County: density maps of August bee records (records per km2)
# ------------------------------------------------------------------------------
# Run from the repository root:  source("R/pilots/Kent_Density_Maps.R")
# Same 6 km grid and point-to-cell assignment as Kent_BeeCount_LISA_2023_2025.R.
# Density = records / area of the cell INSIDE Kent, so edge cells that are only
# partly in the county are not understated. Counts are reports, not abundance.
#
# Writes to reports/kent_report/assets/:
#   density_annual_county.png     2023, 2024, 2025 side by side, shared scale
#   density_pooled_urban58.png    pooled 2023-2025, Urban58 outlined

needed <- c("sf", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

MONTH <- 8L
HEX_WIDTH_M <- 6000
INPUT_DIR <- "data/pilot_inputs"
ASSET_DIR <- "reports/kent_report/assets"
dir.create(ASSET_DIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(file.path(INPUT_DIR, "kent_2024.geojson"))) {
  stop("Run from the repository root with data/pilot_inputs/ in place.")
}

# ---- Grid (identical to the LISA scripts) -----------------------------------------
kent <- sf::st_read(file.path(INPUT_DIR, "kent_2024.geojson"), quiet = TRUE)
if ("GEOID" %in% names(kent)) kent <- kent[as.character(kent$GEOID) == "26081", ]
kent <- sf::st_transform(sf::st_make_valid(kent), 5070)
kent <- sf::st_sf(name = "Kent County", geometry = sf::st_union(sf::st_geometry(kent)))

grid_geom <- sf::st_make_grid(kent, cellsize = HEX_WIDTH_M, square = FALSE)
hex <- sf::st_sf(cell_id = seq_along(grid_geom), geometry = grid_geom)
hex <- hex[lengths(sf::st_intersects(hex, kent)) > 0L, , drop = FALSE]
hex$cell_id <- seq_len(nrow(hex))
stopifnot(nrow(hex) == 95L)

clipped <- suppressWarnings(sf::st_intersection(hex, sf::st_geometry(kent)))
clipped$area_km2 <- as.numeric(sf::st_area(clipped)) / 1e6

urban_ids <- as.integer(utils::read.csv(file.path(INPUT_DIR, "kent_urban_focus_58hex_ids.csv"))$cell_id)
urban_outline <- sf::st_union(clipped[clipped$cell_id %in% urban_ids, ])

# ---- Counts ------------------------------------------------------------------------
count_year <- function(year) {
  d <- utils::read.csv(file.path(INPUT_DIR, sprintf("kent_bees_%d_%02d.csv", year, MONTH)),
                       stringsAsFactors = FALSE)
  d <- d[!is.na(d$uuid) & nzchar(as.character(d$uuid)), , drop = FALSE]
  d <- d[!duplicated(as.character(d$uuid)), , drop = FALSE]
  date <- as.Date(gsub("-", "/", substr(trimws(d$observed_on), 1L, 10L), fixed = TRUE), "%Y/%m/%d")
  ok <- !is.na(date) & format(date, "%Y") == as.character(year) &
    format(date, "%m") == sprintf("%02d", MONTH) &
    is.finite(as.numeric(d$longitude)) & is.finite(as.numeric(d$latitude))
  pts <- sf::st_transform(sf::st_as_sf(d[ok, ], coords = c("longitude", "latitude"), crs = 4326), 5070)
  pts <- pts[lengths(sf::st_intersects(pts, kent)) > 0L, ]
  a <- vapply(sf::st_intersects(pts, hex), function(i) if (length(i)) i[1L] else NA_integer_, integer(1))
  tabulate(a, nbins = nrow(hex))
}
years <- 2023:2025
counts <- lapply(years, count_year)
totals <- vapply(counts, sum, numeric(1))
if (!all(totals == c(95, 116, 208))) stop("Annual totals differ from the report: ", paste(totals, collapse = ", "))

# ---- Shared map style ------------------------------------------------------------------
map_theme <- ggplot2::theme_void(base_size = 13) + ggplot2::theme(
  plot.title = ggplot2::element_text(face = "bold", size = 16),
  plot.subtitle = ggplot2::element_text(size = 11),
  plot.caption = ggplot2::element_text(size = 9, colour = "grey35", hjust = 0),
  strip.text = ggplot2::element_text(size = 13, face = "bold"),
  legend.position = "bottom", legend.key.width = grid::unit(1.6, "cm"))
fill_scale <- function(max_value) ggplot2::scale_fill_gradient(
  low = "#F2F5EF", high = "#0F5A32", trans = "sqrt", limits = c(0, max_value),
  name = "Records per km²", na.value = "#F2F5EF")

# ---- 1) Annual density, county-wide, shared scale --------------------------------------
annual <- do.call(rbind, lapply(seq_along(years), function(i) {
  d <- clipped
  d$records <- counts[[i]][d$cell_id]
  d$density <- d$records / d$area_km2
  d$panel <- sprintf("August %d\n%d records", years[i], totals[i])
  d
}))
annual$panel <- factor(annual$panel, levels = unique(annual$panel))
p1 <- ggplot2::ggplot(annual) +
  ggplot2::geom_sf(ggplot2::aes(fill = density), colour = "white", linewidth = 0.25) +
  ggplot2::geom_sf(data = kent, fill = NA, colour = "#202020", linewidth = 0.6) +
  fill_scale(max(annual$density)) +
  ggplot2::facet_wrap(~panel, nrow = 1) +
  ggplot2::labs(title = "Density of August bee records, Kent County",
                subtitle = "Records per km² in each 6 km hexagon (area inside the county); same colour scale for all years",
                caption = "iNaturalist research-grade records of three species. Reports, not abundance; the palest cells had no records.") +
  map_theme
ggplot2::ggsave(file.path(ASSET_DIR, "density_annual_county.png"), p1,
                width = 12, height = 6.5, dpi = 200, bg = "white")

# ---- 2) Pooled 2023-2025 density with Urban58 outlined -----------------------------------
pooled <- clipped
pooled$records <- Reduce(`+`, counts)[pooled$cell_id]
pooled$density <- pooled$records / pooled$area_km2
p2 <- ggplot2::ggplot(pooled) +
  ggplot2::geom_sf(ggplot2::aes(fill = density), colour = "white", linewidth = 0.25) +
  ggplot2::geom_sf(data = urban_outline, fill = NA, colour = "#C23B42", linewidth = 0.9) +
  ggplot2::geom_sf(data = kent, fill = NA, colour = "#202020", linewidth = 0.6) +
  fill_scale(max(pooled$density)) +
  ggplot2::labs(title = "Density of August bee records, 2023–2025 pooled",
                subtitle = sprintf("%d records; red outline = Urban58 study area", sum(pooled$records)),
                caption = "Records per km² of each hexagon's area inside Kent County. Reports, not abundance.") +
  map_theme
ggplot2::ggsave(file.path(ASSET_DIR, "density_pooled_urban58.png"), p2,
                width = 8, height = 8.5, dpi = 200, bg = "white")

cat("Saved density maps to", ASSET_DIR, "\n")
