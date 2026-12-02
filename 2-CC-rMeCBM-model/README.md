# CC-rMeCBM: Hybrid Boolean–Metabolic Model

## Overview

This directory contains Python and R scripts for simulating the **CC-rMeCBM hybrid model**, which integrates a Boolean regulatory network of the cassava meristematic cell cycle with a constraint-based metabolic model.

The hybrid model consists of 20 Boolean nodes, including 14 cell-cycle regulatory nodes and 6 carbon-metabolism-related nodes. COBRApy is used to perform flux balance analysis (FBA), while BoolNet is used to identify attractors under synchronous and asynchronous Boolean updating schemes.

The workflow evaluates four possible FBA constraint combinations based on the Boolean states of TRE1 and PFK2. The resulting sucrose and T6P activity states are incorporated into the Boolean network as metabolic feedback.

## Repository Contents

| File | Description |
|---|---|
| `1-CC-rMeCBM_synchronous.py` | Main Python driver for synchronous Boolean updating and metabolic simulations. |
| `1-CC-rMeCBM_synchronous.R` | Performs synchronous attractor identification using BoolNet. |
| `2-CC-rMeCBM_asynchronous.py` | Main Python driver for asynchronous Boolean updating and metabolic simulations. |
| `2-CC-rMeCBM_asynchronous.R` | Performs asynchronous attractor identification using BoolNet. |
| `3-CC-rMeCBM_perturbation.py` | Performs node-level loss-of-function (LoF) and gain-of-function (GoF) perturbation analyses. |
| `4-CC-rMeCBM_enzyme_LB_sensitivity.py` | Evaluates the sensitivity of model behaviour to the minimum flux constraint imposed on enzyme-ON reactions. |

**Required input file**

- `Model-rMeCBM_KU50_RBR3M.xml`: SBML file containing the cassava-root metabolic model. Place this file in the working directory or provide its path using `--sbml`.

## Requirements

### Python

The scripts require Python 3 and the following packages:

- COBRApy
- pandas
- NumPy
- Matplotlib

Install the required packages using:

```bash
pip install cobra pandas numpy matplotlib swiglpk
```

### R

Install R and the BoolNet package:

```r
install.packages("BoolNet")
```

The Python drivers automatically call `Rscript` to execute the corresponding R scripts. Therefore, ensure that `Rscript` is accessible from the system PATH.

### Solver

The default optimization solver is GLPK. Other COBRApy-compatible solvers may be specified using the `--solver` argument where supported.

## How to Run the Model

Run all commands from the directory containing the scripts and the SBML model, unless an alternative path is provided.

### 1. Synchronous Boolean Updating

Run the following command:

```bash
python 1-CC-rMeCBM_synchronous.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml
```

This workflow:

1. Loads the SBML metabolic model.
2. Calculates ATP maintenance requirements under the specified constraints.
3. Performs four FBA optimizations corresponding to the TRE1 and PFK2 Boolean states.
4. Generates the hybrid Boolean network with metabolic feedback.
5. Identifies synchronous attractors using exhaustive BoolNet analysis.
6. Calculates metabolic fluxes for attractor and initial-state trajectory states.
7. Generates summary tables and figures.

The default output directory is:

`1-CC-rMeCBM_synchronous_results/`

### 2. Asynchronous Boolean Updating

Run:

```bash
python 2-CC-rMeCBM_asynchronous.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml
```

This workflow follows the same metabolic feedback procedure but identifies attractors using asynchronous Boolean updating.

The asynchronous attractor search uses the BoolNet random-chain heuristic with 1,000 requested starting states and a random chain length of 10,000. Therefore, the search is heuristic rather than an exhaustive enumeration of the complete state space.

The default output directory is:

`2-CC-rMeCBM_asynchronous_results/`

### 3. Node-Level Perturbation Analysis

The perturbation script performs loss-of-function (LoF) and gain-of-function (GoF) simulations for all 20 Boolean nodes.

Run synchronous perturbation analysis:

```bash
python 3-CC-rMeCBM_perturbation.py \
    --update-mode synchronous \
    --sbml Model-rMeCBM_KU50_RBR3M.xml
```

Run asynchronous perturbation analysis:

```bash
python 3-CC-rMeCBM_perturbation.py \
    --update-mode asynchronous \
    --sbml Model-rMeCBM_KU50_RBR3M.xml
```

The script evaluates both perturbation conditions:

- **LoF (KO):** The selected Boolean node is fixed to 0.
- **GoF (OE):** The selected Boolean node is fixed to 1.

For each updating mode, the script runs KO and OE simulations for all 20 nodes (40 simulations in total).

Output directories:

- `results_synchronous_perturbation/`
- `results_asynchronous_perturbation/`

Use `--continue-on-error` to continue running the remaining perturbations if an individual simulation fails.

### 4. Enzyme Lower-Bound Sensitivity Analysis

This script investigates how different minimum flux constraints for TRE1- and PFK2-associated reactions affect the model's attractors and metabolic fluxes.

Run the default sensitivity analysis:

```bash
python 4-CC-rMeCBM_enzyme_LB_sensitivity.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml
```

The default enzyme-ON lower-bound values are:

```text
1e-4, 1e-3, 1e-2, 1e-1, 1
```

To specify alternative values:

```bash
python 4-CC-rMeCBM_enzyme_LB_sensitivity.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml \
    --lb-values 1e-4,1e-3,1e-2,1e-1,1
```

The default analysis evaluates the wild-type (WT) model across the selected lower-bound values.

To additionally perform KO and OE perturbation simulations for all 20 nodes at every lower-bound value, use:

```bash
python 4-CC-rMeCBM_enzyme_LB_sensitivity.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml \
    --all-mutants
```

The default output directory is:

`results_LB_sensitivity/`

## Main Model Parameters

The Python drivers provide default parameter values that can be modified through command-line arguments.

| Parameter | Default value | Description |
|---|---:|---|
| Sucrose uptake | 0.9395 | Fixed sucrose uptake constraint |
| Root growth rate | 0.0358 | Fixed root growth rate used for ATP maintenance calculation |
| Enzyme-ON lower bound | 0.01 | Minimum flux for TRE1/PFK2 when their Boolean states are ON (synchronous workflow) |
| T6P threshold | 1e-7 | Threshold used to define T6P activity |
| Sucrose threshold | 1e-7 | Threshold used to define sucrose activity |
| Solver | GLPK | Default FBA solver |

For example, to change the enzyme-ON lower bound:

```bash
python 1-CC-rMeCBM_synchronous.py \
    --sbml Model-rMeCBM_KU50_RBR3M.xml \
    --enzyme-on-lb 1e-3
```

## Main Outputs

Depending on the workflow, the output directories may contain:

| Output file | Description |
|---|---|
| `attractors.csv` | Boolean states of identified attractors |
| `attractor_summary.csv` | Attractor periods and basin-size summaries |
| `attractor_fluxes.csv` | Metabolic flux distributions associated with attractor states |
| `trajectory_from_initial.csv` | Synchronous trajectory from the specified initial state |
| `trajectory_fluxes.csv` | Metabolic fluxes along the initial-state trajectory |
| `fba_feedback_map.csv` | FBA results for the four TRE1/PFK2 combinations |
| `run_info.json` | Model parameters and simulation information |
| `*.bn` | Generated Boolean network file |
| `plots/` | Figures generated from the simulation results |

Additional outputs from the sensitivity analysis include:

- `sensitivity_summary.csv`
- `failed_runs.csv`
- `combined_WT_mean_flux_by_LB.csv`
- `combined_WT_all_fluxes_heatmap.png`
- `combined_WT_top_variable_fluxes_heatmap.png`
- `combined_WT_key_fluxes_vs_LB.png`
- `attractor1_flux.png`

## Important Notes

1. Keep the Python driver and its corresponding R script in the same directory because the Python workflow automatically locates and executes the R script.
2. Ensure that the SBML model file is available at the specified path.
3. The synchronous workflow uses exhaustive attractor identification, whereas the asynchronous workflow uses a random-chain heuristic. Their search strategies should be considered when interpreting the results.
4. The current FBA feedback formulation depends on TRE1 and PFK2 Boolean states under fixed metabolic parameters. Changes to the metabolic constraints or additional Boolean-dependent FBA constraints may require updating the feedback implementation.
5. The current sucrose uptake reaction is fixed during FBA. Therefore, the Boolean Sucrose activity output should not be interpreted as a dynamic sucrose-availability signal.
6. The enzyme lower-bound sensitivity analysis uses the synchronous model driver.

## Citation

If you use this model or the associated scripts, please cite the corresponding research article:

Ruengsang et al. (2026). *An integrative framework reveals that coordinating cell cycle with metabolism is required for the transition of cassava's fiber-rich to starchy root.*

