# Design-Based-Nested-IV

This repository contains code to (i) evaluate randomization-based inference and partly-biased-randomization inference for the **always-complier sample average treatment effect (ACO-SATE)** and **switcher sample average treatment effect (SW-SATE)** under nested instrumental variable (IV) designs, and (ii) apply the nested IV framework to a real-world case study in the **Prostate, Lung, Colorectal, and Ovarian (PLCO) Cancer Screening Trial**.

## Repository contents

- **`simulation_random_scheme.R`**  
  Verifies the **level** and assesses **power** of the hypothesis tests for the **ACO-SATE** and **SW-SATE** under a **randomization scheme**.

- **`simulation_biased_scheme.R`**  
  Evaluates the validity of the hypothesis tests for the **ACO-SATE** and **SW-SATE** under a **partly biased randomization scheme**.

- **`simulation_equal_effects.R`**  
  Level and power of the test of **equal effects** for always-compliers and switchers.

- **`PLCO_study_analysis.R`**  
  Case study: applies the nested IV framework to revisit the **PLCO Study**. Reads `dt_matched_ordered.csv`, which is not distributed here; de-identified PLCO data can be requested from the National Cancer Institute.

## Reproducing the tables

Every simulation uses **1000 replicates**. On a cluster, `simulation_random_scheme.R` and `simulation_biased_scheme.R` run one replicate per `SLURM_ARRAY_TASK_ID`, as before. Without `SLURM_ARRAY_TASK_ID`, `simulation_biased_scheme.R` runs all 1000 replicates of all 90 settings in one process and writes `biased_sim.csv`; `Rscript simulation_equal_effects.R` takes about 30 seconds.

