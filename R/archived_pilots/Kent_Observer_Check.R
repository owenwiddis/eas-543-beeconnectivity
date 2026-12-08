# Kent County: are Interior 30 LISA results driven by a few iNaturalist observers?
# ------------------------------------------------------------------------------
# Run from the repository root:  source("R/pilots/Kent_Observer_Check.R")
#
# The 16 Nov 2026 download (kent_bees_2016_2026_08.csv) has no observer or UUID
# columns, so this script re-downloads August 2016-2026 records of the three
# species from the iNaturalist API WITH the observer's login, using the same
# filters as python/download_kent_bees_2023_2024.py (research grade, photos,
# Kent bounding box, then clipped to the county polygon).
#
# It then:
#   1. summarises, for every Interior 30 cell, how many people made the reports
#      and how much the top observer(s) contributed;
#   2. re-runs the pooled 2016-2026 LISA (queen weights, 999 permutations, BH)
#      with four versions of the count:
#        reports            every record (should reproduce Table 6)
#        observer_days      one per person per day per cell
#        observers          number of distinct people in the cell
#        drop_top_cell38    reports, after removing cell 38's top observer(s)
#
# Outputs (observers are anonymised, e.g. "Observer 01"):
#   outputs/figures/observer_check/observer_by_cell.csv
#   outputs/figures/observer_check/cell38_observers.csv
#   outputs/figures/observer_check/lisa_sensitivity.csv
# Local only (Git-ignored folder; contains iNaturalist usernames):
#   data/pilot_inputs_aug2016_2026/kent_bees_2016_2026_08_observers.csv

needed <- c("sf", "spdep", "jsonlite")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

INPUT_DIR <- "data/pilot_inputs"
FRESH_DIR <- "data/pilot_inputs_aug2016_2026"
OUT_DIR   <- "outputs/figures/observer_check"
CACHE     <- file.path(FRESH_DIR, "kent_bees_2016_2026_08_observers.csv")
API       <- "https://api.inaturalist.org/v1/observations"
SPECIES   <- c("47219" = "Apis mellifera", "118970" = "Bombus impatiens", "51110" = "Xylocopa virginica")
YEARS     <- 2016:2026
NSIM      <- 999L
SEED      <- 2026L
TOP_N_DROP <- 1L   # how many of cell 38's top observers to remove in the last test

# The 30 Interior 30 cells used for Table 5/6 (from Aug_2016_2026_fresh_LISA.csv)
INTERIOR30 <- c(13, 18, 19, 24, 25, 26, 30, 31, 32, 33, 37, 38, 39, 40, 41, 43, 44, 45,
                46, 47, 50, 51, 52, 53, 56, 57, 58, 59, 63, 64)

if (!file.exists(file.path(INPUT_DIR, "kent_2024.geojson"))) {
  stop("Run from the repository root with data/pilot_inputs/ in place.")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FRESH_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- Geometry ----------------------------------------------------------------
kent <- sf::st_read(file.path(INPUT_DIR, "kent_2024.geojson"), quiet = TRUE)
if ("GEOID" %in% names(kent)) kent <- kent[as.character(kent$GEOID) == "26081", ]
kent_ll <- sf::st_make_valid(kent)
kent <- sf::st_union(sf::st_transform(kent_ll, 5070))

hex <- sf::st_read(file.path(INPUT_DIR, "kent_urban_focus_58hex.geojson"), quiet = TRUE)
hex <- sf::st_transform(hex, 5070)
hex <- hex[hex$cell_id %in% INTERIOR30, ]
hex <- hex[order(hex$cell_id), ]
stopifnot(nrow(hex) == 30L)

# ---- Download (cached) -----------------------------------------------------------
get_json <- function(query) {
  url <- paste0(API, "?", paste(names(query), vapply(query, function(v)
    utils::URLencode(as.character(v), reserved = TRUE), ""), sep = "=", collapse = "&"))
  for (attempt in 1:4) {
    out <- tryCatch(jsonlite::fromJSON(url, simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(out)) return(out)
    Sys.sleep(5 * attempt)
  }
  stop("iNaturalist API request failed: ", url)
}

download_taxon <- function(taxon_id) {
  bb <- sf::st_bbox(kent_ll)
  rows <- list(); id_above <- 0
  repeat {
    res <- get_json(list(taxon_id = taxon_id, month = 8, year = paste(YEARS, collapse = ","),
                         swlat = bb$ymin, swlng = bb$xmin, nelat = bb$ymax, nelng = bb$xmax,
                         quality_grade = "research", photos = "true",
                         per_page = 200, order_by = "id", order = "asc", id_above = id_above))
    obs <- res$results
    if (!length(obs)) break
    rows[[length(rows) + 1]] <- do.call(rbind, lapply(obs, function(o) {
      xy <- o$geojson$coordinates
      data.frame(uuid = o$uuid %||% NA, observed_on = o$observed_on %||% NA,
                 longitude = if (length(xy) == 2) xy[[1]] else NA,
                 latitude  = if (length(xy) == 2) xy[[2]] else NA,
                 obscured = isTRUE(o$obscured), user_login = o$user$login %||% NA,
                 species = SPECIES[[as.character(taxon_id)]], stringsAsFactors = FALSE)
    }))
    id_above <- obs[[length(obs)]]$id
    message(SPECIES[[as.character(taxon_id)]], ": ", sum(vapply(rows, nrow, 1L)), " records")
    Sys.sleep(1.1)   # stay well under iNaturalist's rate limit
  }
  do.call(rbind, rows)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

if (file.exists(CACHE)) {
  recs <- utils::read.csv(CACHE, stringsAsFactors = FALSE)
  message("Using cached download: ", CACHE)
} else {
  recs <- do.call(rbind, lapply(as.integer(names(SPECIES)), download_taxon))
  utils::write.csv(recs, CACHE, row.names = FALSE)
}

# ---- Clean and assign to cells -----------------------------------------------------
recs <- recs[!duplicated(recs$uuid) & is.finite(recs$longitude) & is.finite(recs$latitude), ]
recs$date <- as.Date(substr(recs$observed_on, 1, 10))
recs <- recs[!is.na(recs$date) & format(recs$date, "%m") == "08" &
               as.integer(format(recs$date, "%Y")) %in% YEARS, ]
pts <- sf::st_transform(sf::st_as_sf(recs, coords = c("longitude", "latitude"), crs = 4326), 5070)
pts <- pts[lengths(sf::st_intersects(pts, kent)) > 0, ]
cell_idx <- vapply(sf::st_intersects(pts, hex), function(i) if (length(i)) i[1] else NA_integer_, 1L)
pts$cell_id <- hex$cell_id[cell_idx]
int <- sf::st_drop_geometry(pts[!is.na(pts$cell_id), ])
cat(sprintf("\nCounty records: %d   Interior 30 records: %d   (Table 5 had 782 and 619; small\n",
            nrow(pts), nrow(int)),
    "differences are expected because iNaturalist records change after 16 Nov 2026)\n")

# Anonymise observers: Observer 01 = most Interior 30 reports
rank <- names(sort(table(int$user_login), decreasing = TRUE))
int$observer <- sprintf("Observer %02d", match(int$user_login, rank))

# ---- 1. Who reports in each cell ------------------------------------------------------
by_cell <- do.call(rbind, lapply(hex$cell_id, function(id) {
  d <- int[int$cell_id == id, ]
  tab <- sort(table(d$observer), decreasing = TRUE)
  data.frame(cell_id = id, reports = nrow(d), observers = length(tab),
             observer_days = nrow(unique(d[c("user_login", "date")])),
             top_observer = if (length(tab)) names(tab)[1] else NA,
             top_observer_reports = if (length(tab)) as.integer(tab[1]) else 0L,
             top_share = if (nrow(d)) round(as.integer(tab[1]) / nrow(d), 2) else NA,
             top3_share = if (nrow(d)) round(sum(head(tab, 3)) / nrow(d), 2) else NA,
             obscured_share = if (nrow(d)) round(mean(d$obscured), 2) else NA)
}))
utils::write.csv(by_cell, file.path(OUT_DIR, "observer_by_cell.csv"), row.names = FALSE)

c38 <- int[int$cell_id == 38, ]
c38_tab <- as.data.frame(sort(table(c38$observer), decreasing = TRUE), stringsAsFactors = FALSE)
names(c38_tab) <- c("observer", "reports")
c38_tab$share <- round(c38_tab$reports / nrow(c38), 3)
c38_tab$years_active <- vapply(c38_tab$observer, function(o)
  paste(sort(unique(format(c38$date[c38$observer == o], "%Y"))), collapse = ","), "")
c38_tab$days <- vapply(c38_tab$observer, function(o) length(unique(c38$date[c38$observer == o])), 1L)
utils::write.csv(c38_tab, file.path(OUT_DIR, "cell38_observers.csv"), row.names = FALSE)

# ---- 2. LISA with different counts ---------------------------------------------------------
nb <- spdep::poly2nb(hex, queen = TRUE, snap = 1)
stopifnot(all(spdep::card(nb) > 0))
w <- spdep::nb2listw(nb, style = "W")

run_lisa <- function(x, label) {
  set.seed(SEED)
  lm <- spdep::localmoran_perm(x, w, nsim = NSIM, alternative = "two.sided")
  p <- lm[, "Pr(z != E(Ii)) Sim"]
  p_bh <- p.adjust(p, "BH")
  quad <- as.character(attr(lm, "quadr")$mean)
  data.frame(test = label, cell_id = hex$cell_id, value = x, p = round(p, 4),
             p_BH = round(p_bh, 3), LISA_BH = ifelse(p_bh < 0.05, quad, "Not significant"))
}
count_by <- function(d) as.numeric(table(factor(d$cell_id, levels = hex$cell_id)))

drop_users <- unique(c38$user_login[c38$observer %in% head(c38_tab$observer, TOP_N_DROP)])
od <- unique(int[c("user_login", "date", "cell_id")])
ob <- unique(int[c("user_login", "cell_id")])

lisa <- rbind(
  run_lisa(count_by(int), "reports"),
  run_lisa(count_by(od), "observer_days"),
  run_lisa(count_by(ob), "observers"),
  run_lisa(count_by(int[!int$user_login %in% drop_users, ]), "drop_top_cell38"))
utils::write.csv(lisa, file.path(OUT_DIR, "lisa_sensitivity.csv"), row.names = FALSE)

# ---- Print summary ----------------------------------------------------------------
cat("\nCell 38:", nrow(c38), "reports from", nrow(c38_tab), "observers\n")
print(head(c38_tab, 10), row.names = FALSE)

cat("\nCells 38, 40, 46 under each version of the count:\n")
print(lisa[lisa$cell_id %in% c(38, 40, 46), ], row.names = FALSE)

cat("\nBH-significant cells per test:\n")
print(aggregate(LISA_BH ~ test, lisa, function(v) sum(v != "Not significant")), row.names = FALSE)

cat("\nCells where one observer made at least half the reports (min 5 reports):\n")
print(by_cell[by_cell$reports >= 5 & by_cell$top_share >= 0.5, ], row.names = FALSE)
cat("\nSaved to", OUT_DIR, "\n")
