# Kent County: global Moran's I for every map that has a LISA in the report
# ------------------------------------------------------------------------------
# Run from the repository root:  source("R/pilots/Kent_Global_Moran.R")
# Uses the same 6 km grid, point-to-cell assignment, Urban58 mask and queen
# weights as Kent_BeeCount_LISA_2023_2025.R, so results line up with the LISAs.
# Global Moran's I asks whether similar counts cluster anywhere in the study area;
# LISA then asks where. Counts are iNaturalist reports, not bee abundance.
#
# Writes:
#   outputs/figures/global_moran/global_moran_summary.csv
#   reports/kent_report/data/local_global_moran.csv   (read by Kent_Report.Rmd)

needed <- c("sf", "spdep")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

MONTH       <- 8L
HEX_WIDTH_M <- 6000
NSIM        <- 999L
SEED        <- 2026L
INPUT_DIR   <- "data/pilot_inputs"
FRESH_DIR   <- "data/pilot_inputs_aug2016_2026"   # optional; from Minhai
OUT_DIR     <- "outputs/figures/global_moran"
REPORT_DATA <- "reports/kent_report/data"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(file.path(INPUT_DIR, "kent_2024.geojson"))) {
  stop("Run from the repository root with data/pilot_inputs/ in place.")
}

# ---- Grid: identical to the annual LISA script --------------------------------
kent <- sf::st_read(file.path(INPUT_DIR, "kent_2024.geojson"), quiet = TRUE)
if ("GEOID" %in% names(kent)) kent <- kent[as.character(kent$GEOID) == "26081", ]
stopifnot(nrow(kent) == 1L)
kent <- sf::st_transform(sf::st_make_valid(kent), 5070)
kent <- sf::st_sf(name = "Kent County", geometry = sf::st_union(sf::st_geometry(kent)))

grid_geom <- sf::st_make_grid(kent, cellsize = HEX_WIDTH_M, square = FALSE)
hex_all <- sf::st_sf(cell_id = seq_along(grid_geom), geometry = grid_geom)
hex_all <- hex_all[lengths(sf::st_intersects(hex_all, kent)) > 0L, , drop = FALSE]
hex_all$cell_id <- seq_len(nrow(hex_all))
stopifnot(nrow(hex_all) == 95L)

# ---- Study areas ----------------------------------------------------------------
urban_ids <- as.integer(utils::read.csv(file.path(INPUT_DIR, "kent_urban_focus_58hex_ids.csv"))$cell_id)
stopifnot(length(urban_ids) == 58L, all(urban_ids %in% hex_all$cell_id))
urban_idx <- sort(match(urban_ids, hex_all$cell_id))

# Interior30: cells with all six queen neighbours inside Urban58, then the largest
# connected group of those (ties -> smallest cell ID). Geometry only.
urban_nb <- spdep::poly2nb(hex_all[urban_idx, ], queen = TRUE)
cand <- which(spdep::card(urban_nb) == 6L)
comp <- spdep::n.comp.nb(spdep::subset.nb(urban_nb, seq_along(urban_idx) %in% cand))$comp.id
sizes <- table(comp)
best <- as.integer(names(sizes)[sizes == max(sizes)])
best <- best[which.min(vapply(best, function(k) min(hex_all$cell_id[urban_idx[cand[comp == k]]]), numeric(1)))]
interior_idx <- sort(urban_idx[cand[comp == best]])
if (length(interior_idx) != 30L) warning("Interior mask has ", length(interior_idx), " cells, expected 30.")

areas <- list(County = seq_len(nrow(hex_all)), Urban58 = urban_idx, Interior30 = interior_idx)

# ---- Counts: same reading and assignment rules as the LISA scripts -----------------
count_year <- function(year, dir) {
  f <- file.path(dir, sprintf("kent_bees_%d_%02d.csv", year, MONTH))
  if (!file.exists(f)) return(NULL)
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  d <- d[!is.na(d$uuid) & nzchar(as.character(d$uuid)), , drop = FALSE]
  d <- d[!duplicated(as.character(d$uuid)), , drop = FALSE]
  date <- as.Date(gsub("-", "/", substr(trimws(d$observed_on), 1L, 10L), fixed = TRUE), "%Y/%m/%d")
  d$longitude <- suppressWarnings(as.numeric(d$longitude))
  d$latitude <- suppressWarnings(as.numeric(d$latitude))
  ok <- !is.na(date) & format(date, "%Y") == as.character(year) &
    format(date, "%m") == sprintf("%02d", MONTH) &
    is.finite(d$longitude) & is.finite(d$latitude)
  pts <- sf::st_transform(sf::st_as_sf(d[ok, ], coords = c("longitude", "latitude"), crs = 4326), 5070)
  pts <- pts[lengths(sf::st_intersects(pts, kent)) > 0L, ]
  a <- vapply(sf::st_intersects(pts, hex_all), function(i) if (length(i)) i[1L] else NA_integer_, integer(1))
  stopifnot(!anyNA(a))
  tabulate(a, nbins = nrow(hex_all))
}

# ---- Global Moran's I ------------------------------------------------------------
global_moran <- function(counts, idx, area, window, snapshot) {
  x <- as.numeric(counts[idx])
  nb <- spdep::poly2nb(hex_all[idx, ], queen = TRUE)
  w <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
  set.seed(SEED)
  mc <- spdep::moran.mc(x, w, nsim = NSIM, zero.policy = TRUE, alternative = "greater")
  data.frame(snapshot = snapshot, area = area, window = window,
             n_cells = length(x), reports = sum(x), zero_cells = sum(x == 0),
             moran_I = unname(mc$statistic), expected_I = -1 / (length(x) - 1),
             p_value = mc$p.value, nsim = NSIM)
}

results <- list()
annual <- lapply(2023:2025, count_year, dir = INPUT_DIR)
names(annual) <- 2023:2025
if (any(vapply(annual, is.null, logical(1)))) stop("Missing kent_bees_2023/2024/2025_08.csv in ", INPUT_DIR)
totals <- unname(vapply(annual, sum, numeric(1)))
if (!all(totals == c(95, 116, 208))) {
  stop("Annual totals (", paste(totals, collapse = ", "), ") differ from the report's 95, 116, 208.")
}

for (y in names(annual)) {
  results[[length(results) + 1]] <- global_moran(annual[[y]], areas$County, "County", y, "original")
  results[[length(results) + 1]] <- global_moran(annual[[y]], areas$Urban58, "Urban58", y, "original")
}
pooled <- Reduce(`+`, annual)
results[[length(results) + 1]] <- global_moran(pooled, areas$Urban58, "Urban58", "2023-2025", "original")
results[[length(results) + 1]] <- global_moran(pooled, areas$Interior30, "Interior30", "2023-2025", "original")

# Fresh 16 Nov 2026 download (2016-2026), if the folder is available locally.
if (dir.exists(FRESH_DIR)) {
  fresh <- lapply(2016:2026, count_year, dir = FRESH_DIR)
  names(fresh) <- 2016:2026
  if (all(!vapply(fresh, is.null, logical(1)))) {
    short <- Reduce(`+`, fresh[as.character(2023:2025)])
    long  <- Reduce(`+`, fresh)
    results[[length(results) + 1]] <- global_moran(short, areas$Interior30, "Interior30", "2023-2025", "fresh")
    results[[length(results) + 1]] <- global_moran(long,  areas$Interior30, "Interior30", "2016-2026", "fresh")
  } else warning("Some annual files are missing in ", FRESH_DIR, "; fresh windows skipped.")
} else {
  message("No ", FRESH_DIR, " folder; fresh 2016-2026 windows skipped.")
}

out <- do.call(rbind, results)
out$moran_I <- round(out$moran_I, 4)
out$expected_I <- round(out$expected_I, 4)
print(out, row.names = FALSE)

utils::write.csv(out, file.path(OUT_DIR, "global_moran_summary.csv"), row.names = FALSE)
if (dir.exists(REPORT_DATA)) {
  utils::write.csv(out, file.path(REPORT_DATA, "local_global_moran.csv"), row.names = FALSE)
}
cat("\nSaved global Moran's I table to", OUT_DIR, "and", REPORT_DATA, "\n")
