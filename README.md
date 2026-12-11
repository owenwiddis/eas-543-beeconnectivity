---
title: "Kent County Bee Reporting Patterns"
subtitle: "Project documentation · EAS 543 Environmental Spatial Analysis"
author: "Claire Ye, Minhai Li, and Owen Widdis"
date: "December 10, 2026"
---

# Abstract

Where do people report bees in Kent County, Michigan, and do the same places stand out in different Augusts? We analyzed research-grade, photo-supported iNaturalist records of *Apis mellifera*, *Bombus impatiens*, and *Xylocopa virginica*. We counted reports on a fixed 6 km hexagonal grid and tested for spatial autocorrelation with global and local Moran's I. The first download contained 95, 116, and 208 county reports in August 2023, 2024, and 2025, respectively. Only 2025 showed local High–High clusters after correction for multiple tests, with five cells countywide and three in the Grand Rapids urban study area. In a November snapshot covering eleven Augusts, one interior cell was High–High and two were Low–Low. The High–High classification was sensitive to the data snapshot. Uneven observer effort and the use of public, sometimes obscured coordinates limit ecological interpretation. These maps describe the geography of reported observations.

# Research Question

Where do high and low bee-report counts cluster? How do those locations change across August 2023–2025 and across the three- and eleven-August windows within the same 30 interior cells?

# Hypothesis

Bee observations show positive spatial autocorrelation, with higher observation counts concentrated in neighboring cells, especially in the urbanized areas near Grand Rapids.

## Unit of analysis and decision rules

One observation is one iNaturalist report. We aggregate the three species into counts per cell and time window. Keeping zero-count cells preserves the neighbor graph across years. A zero means no qualifying report. We built a 6km hexagonal grid across Kent County and used the same 95 cells across all years and analyses. Cells that have no records remain within the grid to avoid losing 1-1 comparability between time periods and tests. Additionally, we kept these cells for our future LISA analysis. Since LISA compares each cell with neighboring cells, removing cells across analyses would change our results across study windows.

We narrowed the 95-hexagon county grid in four steps. First, 36 cells had at least 30% cover of NLCD 2025 developed classes 21–24 (open space and low, medium, and high intensity). The largest queen-connected group of these formed a 33-cell developed core, and adding one ring of neighboring cells gave a 58-cell focal area, Urban 58, which keeps 98–99% of records while removing mostly agricultural cells. To test whether results depend on cells at the edge of the study area, we defined Interior 30: cells whose sixqueen neighbors all fall within Urban 58, keeping the largest connected group of these (ties broken by the smallest cell ID). Interior 30 was selected by geometry alone, without reference to counts or p-values, and it is the fixed area for the 2016–2026 comparison. Both subsets form a single connected component with no isolated cells.

1. Project the boundary and points to NAD83 / Conus Albers (EPSG:5070, meters). Construct full 6 km hexagons and retain the 95 that intersect Kent County. Assign a boundary point to its first intersecting cell.
2. Use the fixed Urban 58 mask for the urban area. Its 33-cell core is the largest connected group from 36 cells with at least 30% developed land. Adding one ring gives 58 cells. The largest connected set with all six neighbors inside Urban 58 gives Interior 30.
3. Build row-standardized queen weights on full hexagons within each extent. Test positive global autocorrelation and two-sided local Moran statistics with 999 permutations. Apply Benjamini–Hochberg (BH) correction within each local map at 0.05. The analysis sets seed 2026, and uses seed 543 for the pooled Urban 58 local test.

# Software List

| Software | Role |
|:---------|:-----|
| R | Statistical computing and spatial analysis |
| RStudio Desktop | Project, interactive execution, knitting |
| sf | Project points, build hexagons, assign reports to cells |
| spdep | Build queen weights and run global and local Moran tests |
| stats (bundled with R) | Apply BH correction with `p.adjust()` |
| dplyr | Filter, join, group, and count reports |
| tidyr | Reshape the species-by-year table |
| ggplot2 | Map point locations, counts, and local clusters |
| jsonlite | Parse API responses when rebuilding the observer cache |
| here / rprojroot | Resolve project paths (here uses rprojroot internally) |
| xfun | Attach analysis packages |
| knitr / rmarkdown | Execute chunks and render documents |
| kableExtra | Format analysis and report tables |
| patchwork | Combine maps in the supporting report |
| terra | Process land-cover rasters in earlier pilot work |
| ArcGIS Pro | Create the study-area map in poster Figure 1 |
| Pandoc / TeX Live | Convert Markdown and typeset PDFs |
| Python | Data preparation: download and clip annual inputs (already run; outputs included) |
| Requests / Shapely | Fetch observations and clip points to the county in Python |

**Table 1. Software and packages used, with versions and roles.**

# Data Description

All inputs are kept out of GitHub. A zipped copy of `data/pilot_inputs/` is on the team [Google Drive](https://drive.google.com/file/d/1wdEJ49d7pKM5xk0I4L9-hUy3slwpSxWJ/view?usp=drive_link)

**iNaturalist reports of three bee species.** iNaturalist is a community-based nonprofit platform where people record observations of plants, animals, fungi and other organisms. Every record is research grade, has a photo, is from August, and is clipped to Kent County, Michigan.

- `kent_bees_2023_08.csv`, `kent_bees_2024_08.csv`, `kent_bees_2025_08.csv` (`data/pilot_inputs/`): first download, used for the annual 2023–2025 analysis. Made by `python/download_kent_bees.py`, which downloads 2023 and 2024 from the iNaturalist API and builds 2025 from statewide species exports, then keeps only records inside `kent_2024.geojson`.
- `kent_bees_2016_2026_08.csv` (`data/pilot_inputs_aug2016_2026/`): second download (16 November 2026), used for the August 2016–2026 comparison.
- `kent_bees_2016_2026_08_observers.csv` (`data/pilot_inputs_aug2016_2026/`): the same August 2016–2026 records with observer usernames, made by section 7. Not shared, because it contains usernames.

**2024 TIGER/Line county shapefile (U.S. Census Bureau).** Used to make `kent_2024.geojson`, the Kent County boundary and study window.

**Annual NLCD 2025 (U.S. Geological Survey).** National land cover at 30 m resolution, used only to select the Urban 58 study area (cells with at least 30% developed land, classes 21–24). The result is saved as `kent_urban_focus_58hex_ids.csv` and `kent_urban_focus_58hex.geojson`.

# Project Description

**RStudio project name:** `eas-543-beeconnectivity.Rproj`. All paths in this guide start at that project's root.

`Kent_Bee_Analysis.Rmd` is the organized and primary source of analysis. Sections cover inputs and exploratory analysis, study areas, global and local tests, and observer sensitivity. This file was created and merged from previous R scripts to organize files and directory structure. These previous scripts can be found in `R/archived_pilots`.

`python/download_kent_bees.py` prepares or audits the first three annual inputs and the Urban 58 data archive.

## Earlier scripts and notebooks

All entries below are in `R/archived_pilots/`. Paired extensions identify an R script and its narrative notebook. The integrated notebook is the current entry point.

| Filename stem | Extensions | Original task |
|:--------------|:-----------|:--------------|
| `Kent_BeeCount_Grid_LISA` | .R, .Rmd | August 2025 scale diagnostics, count maps, and county LISA |
| `Kent_BeeCount_LISA_2023_2025` | .R, .Rmd | Annual counts and LISA in County 95 and Urban 58 |
| `Kent_Urban58_Pooled_LISA` | .R, .Rmd | Three-August pooled Urban 58 local statistics |
| `Kent_Global_Moran` | .R, .Rmd | Global autocorrelation across extents and years |
| `Kent_Density_Maps` | .R, .Rmd | Annual and pooled observation-density maps |
| `Kent_Observer_Check` | .R | Observer concentration and sensitivity tests |

**Naming.** `kent_bees_YYYY_08` identifies a county observation snapshot for August. In output names, 2023_2025 or 2016_2026 specifies the time window, Urban58 denotes the fixed urban extent, and LISA denotes local spatial association. The report's `data/local_*.csv` files are compact summaries for tables and figures.

## Data files

`data/pilot_inputs_aug2016_2026/kent_bees_2016_2026_08_observers.csv`: December observer data for the sensitivity analysis.

**Analysis output directories.** Under `outputs/figures/`, each folder preserves a distinct part of the analysis. Here YYYY stands for each of 2023, 2024, and 2025.

- `global_moran/global_moran_summary.csv` gives global tests by year, extent, and window.
- `kent_2023_2025/annual_LISA_results.csv` contains cell-level annual statistics. `Kent_6km_full_county_LISA_YYYY.csv` and `Kent_6km_urban_focus_58hex_LISA_YYYY.csv` contain earlier annual statistics by extent. `Kent_Urban58_LISA_Pooled_2023_2025.csv` contains pooled tests.
- In that folder, `year_summary.csv`, `per_hex_counts_and_changes.csv`, `high_high_by_year.csv`, and `urban_focus_high_high_by_year.csv` summarize totals, changes, or High–High classifications. `urban_focus_58hex_mask.csv` marks cell membership. `aggressive_filter/filter_mask_audit.csv` documents the extent comparison.
- In `kent_2025_08/`, `Kent_2_cells_counts.csv`, `Kent_4_cells_counts.csv`, and `Kent_9_cells_counts.csv` record early grid counts. `Kent_hex_4km_counts.csv`, `Kent_hex_6km_counts.csv`, and `Kent_hex_8km_counts.csv` compare hexagon widths. `Kent_hex_scale_diagnostics.csv` summarizes the scales and `Kent_hex_6km_LISA.csv` holds the 2025 local test.
- In `kent_aug2016_2026/`, `Aug_2023_2025_fresh_LISA.csv` and `Aug_2016_2026_fresh_LISA.csv` preserve November Interior 30 counts and local classifications.
- `outputs/figures/observer_check/observer_by_cell.csv`: Observer effort by cell.
- `outputs/figures/observer_check/cell38_observers.csv`: Individual contributions to cell 38.
- `outputs/figures/observer_check/lisa_sensitivity.csv`: Local Moran results for all four counting rules (Table 2).

**Report inputs.** Under `reports/kent_report/data/`, `local_original_annual.csv` holds annual baseline counts, `local_annual_counts.csv` holds the November series, and `local_global_moran.csv` holds global tests. `local_pooled_comparison.csv` compares time windows, `local_significant_cells.csv` lists significant cells, and `local_filter_comparison.csv` compares extents. `reports/kent_report/assets/` contains the figures used in that report.

# Research notes

## Observer sensitivity analysis

**Question.** Does the cluster classification change when repeat reports from the same observer receive less weight? We used the December observer data for August 2016–2026 and kept the same 30 interior hexagons, queen weights, and 999 permutations across all four tests. Of 123 reports in cell 38, one observer contributed 66 (53.7%).

**Counting rules.** We counted all reports, then counted each observer once per day per cell, and then once per cell over the full period. For the fourth test, we removed the most frequent observer in cell 38 from all 30 cells and counted the remaining reports. The four counts for cell 38 were 123 reports, 53 observer-days, 31 distinct observers, and 57 remaining reports, respectively.

**Interpretation.** Cell 38's BH-adjusted p ranged from 0.090 to 0.120 across the four rules, above the 0.05 threshold in every test. Cells 40 and 46 were both Low–Low when counting all reports (BH p = 0.030 for each) or observer-days (0.020 for each). Neither cell retained that classification when counting distinct observers or after removing the top observer. Across the full 30-cell area the four rules yielded 2, 3, 0, and 0 significant cells, respectively.

The table reads the final R output in `outputs/figures/observer_check/lisa_sensitivity.csv`. The November pooled comparison in the Data snapshots and result fields section uses a separate snapshot.

## Limitations

Urban 58 was partly informed by where records occur. A single 2025 land-cover layer describes all years. In the November interior data, 230 of 619 records had obscured public coordinates. Some may fall in a neighboring cell. Counts in edge cells can also be lower because only part of a hexagon lies inside the county. Counting observer-days or distinct observers tests sensitivity to repeated reporting. Survey effort and true population density remain unknown.

## AI Use Disclaimer

We used AI tools (ChatGPT, OpenAI; Claude, Anthropic) to support the coding in this project. They helped merge our separate analysis scripts into a single R Markdown workflow, debug R code, and recommend R functions and coding approaches. We reviewed, tested and edited all AI-assisted code before use. All interpretations of the results and all statistical analysis decisions, including the study areas, the grid, the spatial tests and the multiple-testing correction, were our own, and the team is responsible for the final work.

# References

## Methods and source data

Anselin, L. 1995. Local Indicators of Spatial Association—LISA. Geographical Analysis 27, 93–115. Journal article (<https://doi.org/10.1111/j.1538-4632.1995.tb00338.x>)

Benjamini, Y., and Y. Hochberg. 1995. Controlling the false discovery rate. Journal of the Royal Statistical Society, Series B 57, 289–300. Journal article (<https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>)

Moran, P. A. P. 1950. Notes on continuous stochastic phenomena. Biometrika 37, 17–23. Journal article (<https://doi.org/10.2307/2332142>)

iNaturalist contributors. Observations of three focal bee taxa in Kent County, Michigan, August 2016–2026. iNaturalist observations API v1, project snapshots. U.S. Census Bureau and U.S. Geological Survey data editions and links appear under Data.

## Statistical software and report tools

Table 1 lists software versions and roles. Links appear below under "Software links for Table 1."

- R Core Team. R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing. Posit Team. RStudio: Integrated Development Environment for R. Posit Software, PBC.
- Pebesma, E., and R. Bivand. 2023. Spatial Data Science: With Applications in R. Chapman & Hall/CRC. Companion to sf. Book (<https://doi.org/10.1201/9780429459016>)
- Bivand, R. 2022. R Packages for Analyzing Spatial Data: A Comparative Case Study with Areal Data. Geographical Analysis 54(3), 488–518. <https://doi.org/10.1111/gean.12319>
- Wickham, H., et al. dplyr: A Grammar of Data Manipulation and tidyr: Tidy Messy Data. Wickham, H. 2016. ggplot2: Elegant Graphics for Data Analysis. Springer. Book (<https://ggplot2-book.org/>)
- Ooms, J. 2014. The jsonlite Package: A Practical and Consistent Mapping Between JSON Data and R Objects. Article (<https://arxiv.org/abs/1403.2805>)
- Müller, K. here: A Simpler Way to Find Your Files and rprojroot: Finding Files in Project Subdirectories. Xie, Y. xfun: Supporting Functions for Packages Maintained by Yihui Xie and knitr: A General-Purpose Package for Dynamic Report Generation in R.
- Allaire, J. J., et al. rmarkdown: Dynamic Documents for R. Zhu, H. kableExtra: Construct Complex Table with 'kable' and Pipe Syntax. Pedersen, T. L. patchwork: The Composer of Plots. Hijmans, R. J. terra: Spatial Data Analysis.
- Python Software Foundation. Python. Requests contributors. Requests: HTTP for Humans. Shapely contributors. Shapely: Manipulation and Analysis of Geometric Objects. MacFarlane, J., and contributors. Pandoc. TeX Users Group. TeX Live.

## Software links for Table 1

- R <https://www.r-project.org/>
- RStudio Desktop <https://posit.co/products/open-source/rstudio/>
- sf <https://r-spatial.github.io/sf/>
- spdep <https://r-spatial.github.io/spdep/>
- dplyr <https://dplyr.tidyverse.org/>
- tidyr <https://tidyr.tidyverse.org/>
- ggplot2 <https://ggplot2.tidyverse.org/>
- jsonlite <https://jeroen.r-universe.dev/jsonlite>
- here <https://here.r-lib.org/>
- rprojroot <https://rprojroot.r-lib.org/>
- xfun <https://yihui.org/xfun/>
- knitr <https://yihui.org/knitr/>
- rmarkdown <https://rmarkdown.rstudio.com/>
- kableExtra <https://haozhu233.github.io/kableExtra/>
- patchwork <https://patchwork.data-imaginist.com/>
- terra <https://rspatial.github.io/terra/>
- ArcGIS Pro <https://doc.esri.com/en/arcgis-pro/latest/get-started/get-started.html>
- Pandoc <https://pandoc.org/>
- TeX Live <https://tug.org/texlive/>
- Python <https://www.python.org/>
- Requests <https://requests.readthedocs.io/>
- Shapely <https://shapely.readthedocs.io/>
