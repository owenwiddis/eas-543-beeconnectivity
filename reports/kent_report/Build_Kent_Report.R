# Build the report from SAVED Kent results. No downloads or statistical reruns.
# In the existing project: source(file.choose()), then select this file.
# After collection, the whole package can be shared and rendered independently.
local({
 build_report <- function() {
  source_files <- vapply(sys.frames(), function(f) {
    if (is.null(f$ofile)) "" else as.character(f$ofile)[1L]
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  if (!length(source_files)) source_files <- sub("^--file=", "",
    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  package_dir <- if (length(source_files)) dirname(normalizePath(tail(source_files, 1L),
    winslash = "/", mustWork = TRUE)) else normalizePath(getwd(), winslash = "/")
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  report_file <- file.path(package_dir, "Kent_Report.Rmd")
  if (!file.exists(report_file)) stop("Keep this script beside Kent_Report.Rmd.")
  asset_dir <- file.path(package_dir, "assets")
  data_dir <- file.path(package_dir, "data")
  dir.create(asset_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  required_assets <- file.path(asset_dir, c("study_area.png", "temporal_lisa.png", "filter_comparison.png",
                                           "urban58_original_pooled.png"))
  required_tables <- file.path(data_dir, c("local_annual_counts.csv", "local_pooled_comparison.csv",
                                          "local_significant_cells.csv", "local_original_annual.csv"))
  ready <- all(file.exists(c(required_assets, required_tables)))
  need_packages <- function(pkgs) {
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Required R packages: ", paste(missing, collapse = ", "),
      ". Install them in the R version used by RStudio, then rerun this script.")
  }
  need_packages(c("knitr", "rmarkdown"))
  read_csv <- function(path) utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  write_csv <- function(x, name) utils::write.csv(x, file.path(data_dir, name), row.names = FALSE)
  validate_original_annual <- function(x) {
    fields <- c("year", "county_reports", "Urban58_reports", "Urban58_zero_cells",
                "county_BH_HH", "Urban58_BH_HH")
    if (!all(fields %in% names(x))) stop("Original annual summary columns are missing.")
    s <- x[match(2023:2025, x$year), fields, drop = FALSE]
    if (nrow(x) != 3L || anyNA(s) ||
        !identical(as.numeric(s$county_reports), c(95, 116, 208)) ||
        !identical(as.numeric(s$Urban58_reports), c(94, 115, 203)) ||
        !identical(as.numeric(s$Urban58_zero_cells), c(33, 38, 27)))
      stop("Original annual results differ from the frozen 2023-2025 snapshot. Do not mix them with fresh API results.")
    invisible(TRUE)
  }
  validate_report_results <- function(summary, significant) {
    keys <- c("Aug_2023_2025_fresh", "Aug_2016_2026_fresh")
    if (!all(c("window", "n_cells", "reports", "zero_cells", "BH_significant_cells") %in% names(summary)))
      stop("The saved comparison table does not have the expected columns.")
    s <- summary[match(keys, summary$window), , drop = FALSE]
    if (anyNA(s$window) || !identical(as.numeric(s$reports), c(353, 619)) ||
        any(s$n_cells != 30) || !identical(as.numeric(s$zero_cells), c(4, 0)) ||
        !identical(as.numeric(s$BH_significant_cells), c(0, 3)))
      stop("Saved results differ from the report's verified 353/619-record comparison. Update the narrative before rendering.")
    expected <- data.frame(cell_id = c(38, 40, 46), bee_count = c(122, 3, 1),
      p_perm = c(0.002, 0.004, 0.004), p_BH = c(0.04, 0.04, 0.04),
      LISA_BH = c("High-High", "Low-Low", "Low-Low"))
    if (!all(names(expected) %in% names(significant))) stop("Significant-cell columns are missing.")
    actual <- significant[order(significant$cell_id), names(expected), drop = FALSE]
    if (nrow(actual) != 3L || anyNA(actual) ||
        !isTRUE(all.equal(as.matrix(actual[1:4]), as.matrix(expected[1:4]), check.attributes = FALSE,
                         tolerance = 1e-8)) || !identical(actual$LISA_BH, expected$LISA_BH))
      stop("Saved significant cells differ from cells 38, 40 and 46 in the report.")
    invisible(TRUE)
  }

  if (!ready) {
    need_packages(c("sf", "ggplot2"))
    ancestors <- function(path) {
      path <- normalizePath(path, winslash = "/", mustWork = FALSE)
      result <- path
      while (!identical(dirname(path), path)) { path <- dirname(path); result <- c(result, path) }
      result
    }
    candidates <- unique(c(getOption("kent.project_root", character()), ancestors(old_wd), ancestors(package_dir)))
    hit <- vapply(candidates, function(x) file.exists(file.path(x,
      "data/pilot_inputs/kent_2024.geojson")), logical(1))
    if (!any(hit)) stop("Open the original Kent R project, keep its root as the working directory, and source this script again.\n",
      "Alternatively set options(kent.project_root = 'C:/path/to/project').")
    project <- candidates[which(hit)[1L]]
    old_dir <- file.path(project, "outputs/figures/kent_2023_2025")
    fresh_dir <- file.path(project, "outputs/figures/kent_aug2016_2026")
    inputs <- c(county = file.path(project, "data/pilot_inputs/kent_2024.geojson"),
      hex = file.path(project, "data/pilot_inputs/kent_urban_focus_58hex.geojson"),
      mask = file.path(old_dir, "aggressive_filter/filter_mask_audit.csv"),
      old_counts = file.path(old_dir, "per_hex_counts_and_changes.csv"),
      short = file.path(fresh_dir, "Aug_2023_2025_fresh_LISA.csv"),
      long = file.path(fresh_dir, "Aug_2016_2026_fresh_LISA.csv"),
      annual = file.path(fresh_dir, "annual_summary.csv"),
      comparison = file.path(fresh_dir, "pooled_LISA_comparison.csv"),
      old_pooled_map = file.path(old_dir, "Kent_Urban58_Pooled_AllLISA.png"))
    inputs <- c(inputs, file.path(old_dir, c(
      sprintf("Kent_6km_full_county_LISA_%d.csv", 2023:2025),
      sprintf("Kent_6km_urban_focus_58hex_LISA_%d.csv", 2023:2025))))
    if (any(!file.exists(inputs))) stop("Required saved output is missing:\n",
      paste(inputs[!file.exists(inputs)], collapse = "\n"))
    cat("Collecting saved results from: ", project, "\n", sep = "")
    short <- read_csv(inputs["short"]); long <- read_csv(inputs["long"])
    comparison <- read_csv(inputs["comparison"])
    significant <- long[!is.na(long$p_BH) & long$p_BH < 0.05, , drop = FALSE]
    validate_report_results(comparison, significant)
    annual <- read_csv(inputs["annual"])
    stopifnot(identical(as.integer(annual$year), 2016:2026),
      sum(annual$Interior30_reports) == 619, sum(annual$Interior30_obscured) == 230)
    original_annual <- do.call(rbind, lapply(2023:2025, function(y) {
      full <- read_csv(file.path(old_dir, sprintf("Kent_6km_full_county_LISA_%d.csv", y)))
      urban <- read_csv(file.path(old_dir, sprintf("Kent_6km_urban_focus_58hex_LISA_%d.csv", y)))
      for (x in list(full, urban)) stopifnot(
        all(c("cell_id", "bee_count", "p_BH", "LISA") %in% names(x)),
        !anyDuplicated(x$cell_id), all(is.finite(x$bee_count)), all(x$bee_count >= 0))
      stopifnot(nrow(urban) == 58L)
      data.frame(year = y, county_reports = sum(full$bee_count),
        Urban58_reports = sum(urban$bee_count), Urban58_zero_cells = sum(urban$bee_count == 0),
        county_BH_HH = sum(full$p_BH < 0.05 & full$LISA == "High-High", na.rm = TRUE),
        Urban58_BH_HH = sum(urban$p_BH < 0.05 & urban$LISA == "High-High", na.rm = TRUE))
    }))
    validate_original_annual(original_annual)
    county <- sf::st_read(inputs["county"], quiet = TRUE)
    if ("GEOID" %in% names(county)) county <- county[as.character(county$GEOID) == "26081", ]
    if (nrow(county) != 1L) stop("Expected one Kent County polygon (GEOID 26081).")
    county <- sf::st_transform(sf::st_make_valid(county), 5070)
    hex <- sf::st_transform(sf::st_read(inputs["hex"], quiet = TRUE), 5070)
    mask <- read_csv(inputs["mask"])
    stopifnot(nrow(hex) == 58L, !anyDuplicated(hex$cell_id), !anyDuplicated(mask$cell_id))
    mi <- match(hex$cell_id, mask$cell_id)
    keep <- as.logical(mask$retained_interior[mi])
    stopifnot(!anyNA(mi), !anyNA(keep), sum(keep) == 30L)
    fine <- hex[keep, "cell_id", drop = FALSE]
    for (result in list(short, long)) {
      stopifnot(nrow(result) == 30L, !anyDuplicated(result$cell_id),
        setequal(result$cell_id, fine$cell_id), all(is.finite(result$bee_count)),
        all(is.finite(result$p_BH)), all(result$bee_count >= 0))
    }
    stopifnot(sum(short$bee_count) == 353, sum(long$bee_count) == 619,
      sum(short$p_BH < 0.05) == 0L, sum(long$p_BH < 0.05) == 3L)
    write_csv(annual, "local_annual_counts.csv")
    write_csv(original_annual, "local_original_annual.csv")
    write_csv(comparison, "local_pooled_comparison.csv")
    write_csv(significant[, c("cell_id", "bee_count", "p_perm", "p_BH", "LISA_BH")],
      "local_significant_cells.csv")

    map_theme <- ggplot2::theme_void(base_size = 12) + ggplot2::theme(
      plot.title = ggplot2::element_text(size = 17, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 11),
      plot.caption = ggplot2::element_text(size = 9, colour = "grey35", hjust = 0),
      strip.text = ggplot2::element_text(size = 12, face = "bold"),
      legend.position = "bottom", plot.margin = ggplot2::margin(15, 18, 15, 18))
    save_map <- function(plot, filename, width = 11, height = 7) {
      ggplot2::ggsave(file.path(asset_dir, filename), plot, width = width, height = height,
        dpi = 180, bg = "white", limitsize = TRUE)
    }
    # The boundary comes from the user's original county file, not a replacement.
    study <- hex
    study$area <- factor(ifelse(keep, "Interior30 (30 cells)", "Urban58 outer cells (28)"),
      levels = c("Urban58 outer cells (28)", "Interior30 (30 cells)"))
    p_study <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = county, fill = "#FAFAF7", colour = NA) +
      ggplot2::geom_sf(data = study, ggplot2::aes(fill = area), colour = "white", linewidth = 0.35) +
      ggplot2::geom_sf(data = county, fill = NA, colour = "#202020", linewidth = 0.8) +
      ggplot2::scale_fill_manual(values = c("#D6D9DC", "#82A88B"), name = NULL) +
      ggplot2::coord_sf(crs = 4326, datum = NA) +
      ggplot2::labs(title = "Kent County, Michigan", subtitle = "County boundary and fixed 6-km study areas",
        caption = "Black outline: original 2024 county boundary. Urban58 includes both shaded groups.\nHexagons are shown in full; observations were clipped to the county. North is up.") + map_theme
    save_map(p_study, "study_area.png", width = 8, height = 8)

    periods <- c("August 2023-2025\n353 reports | BH: 0 cells", "August 2016-2026\n619 reports | BH: 3 cells")
    make_panel <- function(result, period) {
      panel <- fine; j <- match(panel$cell_id, result$cell_id)
      panel$bee_count <- result$bee_count[j]; panel$p_BH <- result$p_BH[j]
      panel$LISA_BH <- result$LISA_BH[j]; panel$period <- period; panel
    }
    panels <- rbind(make_panel(short, periods[1]), make_panel(long, periods[2]))
    panels$period <- factor(panels$period, levels = periods)
    sig <- panels[panels$p_BH < 0.05, ]
    colours <- c("High-High" = "#C23B42", "Low-Low" = "#2C7FB8")
    p_temporal <- ggplot2::ggplot(panels) +
      ggplot2::geom_sf(ggplot2::aes(fill = bee_count), colour = "grey75", linewidth = 0.35) +
      ggplot2::geom_sf(data = sig, ggplot2::aes(colour = LISA_BH), fill = NA, linewidth = 1.35) +
      ggplot2::geom_sf_label(data = sig, ggplot2::aes(label = cell_id), size = 3.4,
        fill = "white", colour = "#202020", label.padding = grid::unit(0.12, "lines"),
        fun.geometry = sf::st_point_on_surface) +
      ggplot2::scale_fill_gradient(low = "#EDF3ED", high = "#176B3A", trans = "sqrt",
        limits = c(0, max(panels$bee_count)), name = "Bee reports") +
      ggplot2::scale_colour_manual(values = colours, name = "BH-adjusted p < 0.05") +
      ggplot2::facet_wrap(~period, nrow = 1) + ggplot2::coord_sf(datum = NA) +
      ggplot2::labs(title = "Temporal comparison within the same 30 hexagons",
        caption = "Outlines show BH-significant cells; labels are cell IDs. Shared count colour scale.\nIncludes 122 and 230 obscured-coordinate reports, respectively. Counts are not adjusted for observation effort.") + map_theme
    save_map(p_temporal, "temporal_lisa.png", width = 11, height = 7)

    old_counts <- read_csv(inputs["old_counts"])
    columns <- paste0("count_", 2023:2025)
    j <- match(hex$cell_id, old_counts$cell_id)
    stopifnot(!anyNA(j), all(columns %in% names(old_counts)))
    old_values <- rowSums(old_counts[j, columns, drop = FALSE])
    stopifnot(sum(old_values) == 412, sum(old_values[keep]) == 338,
      sum(old_values == 0) == 24L, sum(old_values[keep] == 0) == 4L)
    left <- hex[, "cell_id", drop = FALSE]; left$bee_count <- old_values
    left$period <- "Urban58\n58 cells | 412 reports | 24 zero cells"
    right <- left[keep, ]; right$period <- "Interior30\n30 cells | 338 reports | 4 zero cells"
    filter_map <- rbind(left, right)
    filter_map$period <- factor(filter_map$period, levels = c(left$period[1], right$period[1]))
    bounds <- sf::st_bbox(hex)
    p_filter <- ggplot2::ggplot(filter_map) +
      ggplot2::geom_sf(ggplot2::aes(fill = bee_count), colour = "grey75", linewidth = 0.35) +
      ggplot2::scale_fill_gradient(low = "#EDF3ED", high = "#176B3A", trans = "sqrt",
        limits = c(0, max(old_values)), name = "Bee reports") +
      ggplot2::facet_wrap(~period, nrow = 1) +
      ggplot2::coord_sf(datum = NA, xlim = bounds[c("xmin", "xmax")],
        ylim = bounds[c("ymin", "ymax")], expand = FALSE) +
      ggplot2::labs(title = "Study-area sensitivity using the original three-year snapshot",
        caption = "Counts only; August 2023-2025, shared extent and colour scale.\nInterior30 retains 51.7% of Urban58's full-hexagon area. The Interior30 step used geometry;\nUrban58 was an exploratory, observation-informed area.") + map_theme
    save_map(p_filter, "filter_comparison.png", width = 11, height = 7)

    copy_if_present <- function(from, to) {
      if (file.exists(from) && !file.copy(from, to, overwrite = TRUE)) stop("Could not copy: ", from)
    }
    copy_if_present(file.path(old_dir, "aggressive_filter/counts_zero_comparison.csv"),
      file.path(data_dir, "local_filter_comparison.csv"))
    copy_if_present(inputs["old_pooled_map"],
      file.path(asset_dir, "urban58_original_pooled.png"))
    for (y in 2023:2025) copy_if_present(file.path(old_dir,
      sprintf("Kent_6km_urban_focus_58hex_LISA_%d.png", y)),
      file.path(asset_dir, sprintf("urban58_%d.png", y)))
    for (stem in c("Aug_2023_2025_fresh", "Aug_2016_2026_fresh"))
      copy_if_present(file.path(fresh_dir, paste0(stem, "_LISA.png")),
        file.path(asset_dir, paste0(stem, "_original_raw_map.png")))
    writeLines(c("Figures prepared from saved counts, p-values and frozen geometries.",
      "No API calls, LISA reruns or changes to original analysis files.",
      paste("Collected:", format(Sys.time(), tz = "UTC", usetz = TRUE))),
      file.path(data_dir, "collection_note.txt"))
  } else {
    cat("Using the collected figures and tables in this portable package.\n")
    validate_report_results(read_csv(required_tables[2]), read_csv(required_tables[3]))
    validate_original_annual(read_csv(required_tables[4]))
  }

  if (!rmarkdown::pandoc_available()) stop("Pandoc is required; run this script from RStudio.")
  setwd(package_dir)
  output <- rmarkdown::render("Kent_Report.Rmd", output_file = "Kent_Report.html",
    envir = new.env(parent = globalenv()), quiet = TRUE)
  cat("\nReport built: ", normalizePath(output, winslash = "/"), "\n", sep = "")
  share_zip <- file.path(dirname(package_dir), "Kent_Report_Share.zip")
  zipped <- FALSE
  if (.Platform$OS.type == "windows" && nzchar(Sys.which("powershell.exe"))) {
    ps_quote <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
    command <- paste("Compress-Archive -LiteralPath", ps_quote(package_dir),
      "-DestinationPath", ps_quote(share_zip), "-Force -ErrorAction Stop")
    result <- tryCatch(system2("powershell.exe", c("-NoProfile", "-NonInteractive", "-Command",
      shQuote(command)), stdout = TRUE, stderr = TRUE), error = function(e) e)
    zipped <- !inherits(result, "error") && is.null(attr(result, "status")) && file.exists(share_zip)
  } else if (nzchar(Sys.which("zip"))) {
    setwd(dirname(package_dir))
    if (file.exists(share_zip)) unlink(share_zip)
    result <- tryCatch(utils::zip(share_zip, files = basename(package_dir), flags = "-r9q"),
      error = function(e) e)
    zipped <- !inherits(result, "error") && isTRUE(result == 0L) && file.exists(share_zip)
  }
  if (zipped) cat("Share this package with teammates: ", share_zip, "\n", sep = "")
  else cat("Report completed. To share, zip this entire folder: ", package_dir, "\n", sep = "")
  invisible(output)
 }
 build_report()
})
