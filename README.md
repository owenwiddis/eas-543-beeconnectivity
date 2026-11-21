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
  Kent_BeeCount_Grid_LISA.R          Step 1: August 2025 single-year baseline (95 cells; 4/6/8 km checks)
  Kent_BeeCount_LISA_2023_2025.R     Step 2: annual LISA 2023–2025, full county + Urban 58
  Kent_Urban58_Pooled_LISA.R         Step 3: pooled August 2023–2025 LISA in Urban 58
  (TODO) Interior 30 mask and August 2016–2026 download + pooled LISA scripts
reports/kent_report/
  Kent_Report.Rmd                    The report
  Build_Kent_Report.R                Collects saved outputs into assets/ and data/, then knits
  report.css                         Report styling
  assets/  data/                     Figures and summary tables the report reads
docs/                                Run notes for each analysis step
outputs/figures/                     Figures and tables written by the R scripts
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

Step 1 also needs the three species exports (`Apis_mellifera.csv`, `Bombus_impatiens.csv`,
`Xylocopa_virginica.csv`). You can skip it: its output, `outputs/figures/kent_2025_08/`, is already
in the repository and is all Step 2 needs.

## How to run

Open the repository as an RStudio project so the working directory is the repository root, then:

```r
source("R/pilots/Kent_BeeCount_Grid_LISA.R")       # step 1 (optional, see above)
source("R/pilots/Kent_BeeCount_LISA_2023_2025.R")  # step 2
source("R/pilots/Kent_Urban58_Pooled_LISA.R")      # step 3
```

Build the report from saved results (no downloads or statistical reruns):

```r
source("reports/kent_report/Build_Kent_Report.R")
```

This writes `reports/kent_report/Kent_Report.html`. Rendered HTML is not committed.

## Conventions

- Work on your own branch and open a pull request into `main`.
- Commit code, small summary tables and figures. Never commit observation CSVs, NLCD rasters or shapefiles.
- `Build_Kent_Report.R` checks the saved results against the numbers in the report. If a rerun changes
  any number, update the report text and those checks together.
