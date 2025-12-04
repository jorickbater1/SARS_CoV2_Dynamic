# Landmark Survival Tree Pipeline (Draft)

This private repo contains rough, work-in-progress code for my thesis / manuscript
on landmark survival trees in mechanically ventilated COVID-19 ICU patients.

**Status:** Draft. Not yet cleaned for public release.

## Structure

- `R/`: Analysis scripts for each pipeline step.
- `data/`: Local data (not tracked in git). Raw PHI data live only here.
- `figs/`: Generated figures.
- `misc/`: Helper functions, notes.

## Running (for future me)

1. Prepare data in `data/raw/` (see comments in `R/01_data_prep.R`).
2. Run scripts in order: `01_data_prep.R` → `06_figures.R`.
