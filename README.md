# SARS_CoV2_Dynamic

R code for:

> Bater J, Pan Y, Wang C, Barnett C, Deshpande K, Sulaiman I, Segal LN, Li H.
> A Practical Dynamic Risk Stratification Framework for Integrating Clinical and
> Multi-Omics Data in Ventilated COVID-19 Patients. *Clinical and Translational Medicine* (under review).

Mortality risk in ventilated COVID-19 patients is not fixed at intubation and evolves over the
ICU stay. This framework combines landmark analysis, hybrid hypothesis and data-driven feature
selection, and survival trees to integrate daily clinical measurements with sparse, irregularly
sampled airway microbiome and host transcriptome data. Patients without omics at a landmark are
assigned to risk groups through surrogate splits.

## Structure

```
R/
├── 01_preprocessing/       decontam, landmark data sets, feature selection
├── 02_landmark_trees/      clinical, omics, parallel and staged trees, IDI, permutation tests, Table 1
├── 03_figures/             Figs. 1 and 3 to 6
├── 04_revision/            repeated 10-fold cross validation, benchmarks, sensitivity analyses,
│                           external cohorts (TEDDY, HMP2) and the plasmode simulation
└── 05_external_cohorts/    TEDDY and HMP2 data setup
```

## Requirements

R 4.3 or later.

```r
install.packages(c("dplyr", "tidyr", "tibble", "purrr", "stringr", "ggplot2", "patchwork",
                   "cowplot", "ggrepel", "ggalluvial", "survival", "survminer", "rpart",
                   "rpart.plot", "partykit", "party", "randomForestSRC", "glmnet", "mboost",
                   "timeROC", "vegan", "compositions", "gt", "flextable", "officer",
                   "future.apply", "foreach", "doParallel", "DiagrammeR", "DiagrammeRsvg"))

BiocManager::install(c("phyloseq", "edgeR", "decontam", "MOFA2"))
```

MEFISTO (through MOFA2) also needs Python with `mofapy2`.

## Running the code

All scripts are run from one working folder that holds the data and the saved `.rds` files.
Set the path at the top of each script.

1. `01_preprocessing/`, in order. `03_landmark_sets_and_features.R` builds the landmark data
   sets used by every later script.
2. `02_landmark_trees/`, in order.
3. `03_figures/`.
4. `05_external_cohorts/`, then `04_revision/` in order. Some scripts in `04_revision/` source
   earlier ones by file name, so the file names should not be changed.

| Result | Script |
|---|---|
| Table 1 | `02_landmark_trees/03_permutation_tests.R` to `05_table1.R` |
| Table 2 | `04_revision/30_clin_score_tables.R` |
| Fig. 2 | `04_revision/38_fix_fig2.R` |
| Figs. 1 and 3 to 6 | `03_figures/` |
| Out-of-fold results | `04_revision/27_cv10_declared.R` |
| Supplementary Figs. 3 and 6 | `04_revision/39_supp_fig3.R`, `04_revision/40_supp_fig6.R` |

## Data

Patient-level data are not included. Sequencing data are available from the NCBI Sequence Read
Archive (see the Data Availability statement in the paper). Clinical data contain protected
health information and are available from the authors on reasonable request. TEDDY and HMP2
data are available from their original repositories.

## Contact

Jorick Bater, jsb9762@nyu.edu
