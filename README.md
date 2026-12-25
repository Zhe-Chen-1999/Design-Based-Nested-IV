# Design-Based-Nested-IV

This repository contains code to (i) evaluate randomization-based inference and partly-biased-randomization inference for the **always-complier sample average treatment effect (ACO-SATE)** and **switcher sample average treatment effect (SW-SATE)** under nested instrumental variable (IV) designs, and (ii) apply the nested IV framework to a real-world case study in the **Prostate, Lung, Colorectal, and Ovarian (PLCO) Cancer Screening Trial**.

## Repository contents

- **`simulation_random_scheme.R`**  
  Verifies the **level** and assesses **power** of the hypothesis tests for the **ACO-SATE** and **SW-SATE** under a **randomization scheme**.

- **`simulation_biased_scheme.R`**  
  Evaluates the validity of the hypothesis tests for the **ACO-SATE** and **SW-SATE** under a **partly biased randomization scheme**.

- **`biased_choice_simulation.py`**  
  Rejection probabilities under the **partly biased randomization scheme** (requires numpy).

- **`equal_effects_simulation.py`**  
  Level and power of the test of **equal effects** for always-compliers and switchers (requires numpy and pandas).

- **`PLCO_study_analysis.R`**  
  Case study: applies the nested IV framework to revisit the **PLCO Study**.

