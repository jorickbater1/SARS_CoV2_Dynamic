# SARS_CoV2_Dynamic

Code for "A Practical Dynamic Risk Stratification Framework for Integrating Clinical and
Multi-Omics Data in Ventilated COVID-19 Patients".

Data are not included. Sequencing data are on SRA (see the paper). Clinical data contain
PHI and are available from the authors.

R/01_preprocessing      decontam, landmark data sets, feature selection
R/02_landmark_trees     survival trees, IDI bootstrap, permutation tests, Table 1
R/03_figures            Figs 1 and 3-6
R/04_revision           analyses added in revision (cross validation, benchmarks,
                        sensitivity analyses, external cohorts)
R/05_external_cohorts   HMP2 and TEDDY setup

Run the folders in order (05 before 04/18). Scripts in 04 are numbered in the order
they were run, and some source earlier ones by name. Paths are set at the top of each
script.

Fig 2: 04_revision/38. Table 2: 04_revision/30. Supp Figs 3 and 6: 04_revision/39, 40.
