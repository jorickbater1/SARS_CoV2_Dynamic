# SARS_CoV2_Dynamic

Analysis code for:

> Bater J, Pan Y, Wang C, Barnett C, Deshpande K, Sulaiman I, Segal LN, Li H.
> A Practical Dynamic Risk Stratification Framework for Integrating Clinical and
> Multi-Omics Data in Ventilated COVID-19 Patients. *Clinical and Translational Medicine* (under review).

Landmark survival trees that combine daily clinical data with sparse airway microbiome and
host transcriptome samples to stratify 60-day mortality risk in mechanically ventilated
COVID-19 patients. Patients without omics at a landmark are routed by surrogate splits.

## Repository structure

```
R/
├── 01_preprocessing/       decontam, landmark data sets, feature selection (BSV, MEFISTO, a priori)
├── 02_landmark_trees/      clinical, omics, parallel and staged trees; IDI bootstrap;
│                           permutation tests; Table 1
├── 03_figures/             Figures 1, 3, 4, 5 and 6
├── 04_revision/            analyses added in revision: repeated 10-fold cross validation,
│                           benchmarks, sensitivity analyses, external cohorts, simulation
└── 05_external_cohorts/    HMP2 and TEDDY data setup
```

## Requirements

R (≥ 4.3) with:

```r
install.packages(c("dplyr", "tidyr", "tibble", "purrr", "stringr", "ggplot2", "patchwork",
                   "cowplot", "ggrepel", "ggalluvial", "survival", "survminer", "rpart",
                   "rpart.plot", "partykit", "party", "randomForestSRC", "glmnet", "mboost",
                   "timeROC", "vegan", "compositions", "gt", "flextable", "officer",
                   "future.apply", "foreach", "doParallel", "DiagrammeR", "DiagrammeRsvg"))

BiocManager::install(c("phyloseq", "edgeR", "decontam", "MOFA2"))
```

MOFA2/MEFISTO also needs Python with `mofapy2` (via `reticulate`).

## Usage

Scripts are run in folder order from a single working directory that holds the data and
the saved `.rds` outputs. Set the path at the top of each script.

1. `01_preprocessing/` (numbered order). `03_landmark_sets_and_features.R` writes the
   landmark data sets used by everything else.
2. `02_landmark_trees/` (numbered order).
3. `03_figures/`
4. `05_external_cohorts/`, then `04_revision/` (numbered order). Some revision scripts
   `source()` earlier ones by file name, so keep the names unchanged.

| Output | Script |
|---|---|
| Table 1 | `02_landmark_trees/03_permutation_tests.R` – `05_table1.R` |
| Table 2 | `04_revision/30_clin_score_tables.R` |
| Figure 2 | `04_revision/38_fix_fig2.R` |
| Figures 1, 3–6 | `03_figures/` |
| Out-of-fold results | `04_revision/27_cv10_declared.R` |
| Supplementary Figs. 3 and 6 | `04_revision/39_supp_fig3.R`, `40_supp_fig6.R` |

## Data

Patient-level data are not included. Sequencing data are available from the NCBI Sequence
Read Archive (see the Data Availability statement in the paper). Clinical data contain
protected health information and are available from the authors on reasonable request.
HMP2 and TEDDY data are available from their respective repositories.

## Contact

Jorick Bater (jsb9762@nyu.edu)
