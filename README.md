# Landmark Survival Tree Pipeline (Draft)

This private repo contains rough, work-in-progress code for my thesis/manuscript
on landmark survival trees in mechanically ventilated COVID-19 ICU patients.

**Status:** Draft. Not yet cleaned for public release.

## Structure

- `setup/` — environment setup, package loading, paths, and general initialization.
- `survival_trees/` — landmark dataset creation, clinical-only trees, clin→omics staged trees, pruning, and model fitting.
- `metrics/` — performance metrics (AUC, IBS, log-rank tests), leaf summaries, and evaluation utilities.
- `cohort_tables/` — scripts for Table 1, cohort summaries, and denominator counts across landmarks.
- `figures/` — code to reproduce manuscript figures (KM curves, heatmaps, Sankey diagrams, variable importance, etc.).
- `helpers/` — shared helper functions and small wrappers used across scripts.
- `data/` *(git-ignored)* — raw and intermediate data (contains PHI; not tracked in git).

## Running (for future me)

1. Place required raw data files into `data/raw/` (not part of the repo).
2. Run scripts in logical order:
   - `setup/*.R`
   - `cohort_tables/*.R`
   - `survival_trees/*.R`
   - `metrics/*.R`
   - `figures/*.R`
3. Within each folder, scripts are numbered to indicate order, e.g.:
   `00_*` (setup) → `01_*` (cohort/landmarks) → `02_*`–`04_*` (trees) → `05_*` (metrics) → `06_*` (figures).
