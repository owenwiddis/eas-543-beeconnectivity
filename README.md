# Kent County Bee Reporting Patterns

EAS 543: Environmental Spatial Analysis (Fall 2026), University of Michigan
Team: Claire Ye, Minhai Li, Owen Widdis

Where do relatively high and low counts of reported observations of three bee species
(*Apis mellifera*, *Bombus impatiens*, *Xylocopa virginica*) occur in Kent County, Michigan,
and how do August patterns compare across 2023, 2024 and 2025, and against August 2016–2026?

Methods: 6 km hexagons, fixed study areas (County 95, Urban 58, Interior 30), and Local Moran's I
with 999 permutations and Benjamini–Hochberg-adjusted p-values. Counts are iNaturalist reports,
not bee abundance; a zero means no report, not absence.

## Repository layout

```
python/
  download_kent_bees_2023_2024.py   Download and clip August 2023–2025 records; --zip-only packages team inputs
R/pilots/
  Kent_Bee_Analysis.Rmd              Main analysis: grid, 2025 baseline, annual and pooled LISA,
                                     global Moran's I, density maps (first download, 2023–2025)
  Kent_Observer_Check.Rmd            Re-downloads Aug 2016–2026 with observers; tests whether
                                     cell 38 is driven by a few people
reports/kent_report/
  Kent_Report.Rmd                    The report
  Build_Kent_Report.R                Collects saved outputs into assets/ and data/, then knits
  report.css                         Report styling
  assets/  data/                     Figures and summary tables the report reads
docs/                                Run notes for each analysis step
outputs/figures/                     Figures and tables from the analysis files (kent_aug2016_2026/ is from Minhai's 2016–2026 run)
data/pilot_inputs/                   Local input data only (ignored by Git, see below)
```

## Data (not on GitHub)

Input data stays on each person's computer. `data/pilot_inputs/` is ignored by Git because the files
contain bee observation locations. Get the team input ZIP from the restricted Google Drive folder
and unzip it so these files sit in `data/pilot_inputs/`:

```
kent_bees_2023_08.csv
kent_bees_2024_08.csv
kent_bees_2025_08.csv
kent_2024.geojson
kent_urban_focus_58hex.geojson
kent_urban_focus_58hex_ids.csv
```

The statewide species exports (`Apis_mellifera.csv` etc.) are no longer needed.

## How to run

Open the repository as an RStudio project, then knit:

1. `R/pilots/Kent_Bee_Analysis.Rmd`: writes `outputs/figures/kent_2025_08/`, `kent_2023_2025/` and
   `global_moran/`, plus the global Moran table and density maps the report uses
2. `R/pilots/Kent_Observer_Check.Rmd` (optional): downloads from iNaturalist the first time

Build the report from saved results (no downloads or statistical reruns):

```r
source("reports/kent_report/Build_Kent_Report.R")
```

This writes `reports/kent_report/Kent_Report.html`. Rendered HTML is not committed.

## Conventions

- Work on your own branch and open a pull request into `main`.
- Commit code, small summary tables and figures (not the knitted PDFs of the analysis files). Never commit observation CSVs, NLCD rasters or shapefiles.
- `Build_Kent_Report.R` checks the saved results against the numbers in the report. If a rerun changes
  any number, update the report text and those checks together.
