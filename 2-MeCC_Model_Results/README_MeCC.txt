MeCC MODEL
==================

OVERVIEW
--------

This repository contains scripts for analysis of the 14-node cassava cambial Cell Cycle (MeCC) Boolean regulatory network including:
 1) synchronous Boolean analysis
 2) robustness assessment
 3) mutant validation
 4) edge-sensitivity


The model was developed as part of:

Ruengsang et al., "An integrative framework reveals that coordinating cell
cycle with metabolism is required for the transition of cassava's fiber-rich
to starchy root."

REPOSITORY CONTENTS
-------------------

1. 1-MeCC_synchronous.R
   Synchronous Boolean analysis, attractor identification, basin calculation,
   and cell-cycle stage classification.

2. 2-MeCC_robustness_analysis.R
   Network robustness analysis using random Boolean networks, including
   function and transition perturbations. The single-bit attractor/basin
   analysis is not included in the current version.

3. 3-MeCC_mutant_validation.R
   In silico loss-of-function (LoF) and gain-of-function (GoF) perturbation
   analysis.

4. 4-1-MeCC_edge_sensitivity_model.py
   Generates the wild-type (WT) network and perturbed networks for the
   selected hypothetical regulatory edges.

5. 4-2-MeCC_edge_sensitivity_analysis.R
   Runs exhaustive synchronous attractor analysis for each generated network,
   exports attractor summaries and heatmaps, and compares the perturbed
   networks with WT.

REQUIREMENTS
------------

Software:
- Python 3
- R (preferably a native CRAN R installation on macOS)
- Terminal (zsh/bash)

Python:
- The Python standard library
- edge_boolean_utils.py (located beside the Python generator)

R packages:
- BoolNet
- ggplot2
- jsonlite


RUNNING THE ANALYSES FROM TERMINAL
----------------------------------

First, move to the project directory. For example:

    cd "$HOME/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model"

The commands below assume that MeCC.bnet, the Python generator,
edge_boolean_utils.py, and the R scripts are in this directory.

1. Synchronous MeCC analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Rscript 1-MeCC_synchronous.R


2. MeCC robustness analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Rscript 2-MeCC_robustness_analysis.R


3. Mutant validation (LoF/GoF)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Rscript 3-MeCC_mutant_validation.R


4. Edge-sensitivity analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This analysis has two stages: generate perturbed Boolean networks with Python,
then analyze those networks with R.

4.1 Generate WT and edge-perturbed .bnet files

Use the Python generator and the current MeCC.bnet file:

    python3 4-1-MeCC_edge_sensitivity_model.py --bnet MeCC.bnet --outdir MeCC_edge_sensitivity

The generator should create:
- WT.bnet
- edge-specific removal and sign-reversal .bnet files
- manifest.json

For the seven selected hypothetical interactions, the expected total is
15 networks: 1 WT + 7 edge-removal networks + 7 sign-reversal networks.

4.2 Run exhaustive synchronous attractor analysis in R

    Rscript 4-2-MeCC_edge_sensitivity_analysis.R "MeCC_edge_sensitivity"

The argument is the directory created in Step 4.1. 

    MeCC_edge_sensitivity/


    Rscript 4-2-MeCC_edge_sensitivity_analysis.R \
      "$HOME/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model/MeCC_edge_sensitivity"

NOTES
-----

- Update PROJECT_DIR in scripts that define a fixed project path.
- Run commands from the project directory unless a full path is supplied.
- The edge-sensitivity R script requires jsonlite in addition to BoolNet and
  ggplot2.
- The Python edge generator and edge_boolean_utils.py must be available in
  the same directory (unless the Python import path is configured otherwise).
- The exact Python and R filenames in your local folder should match the
  filenames used in the commands above.

CITATION
--------

Please cite the associated research article when using this code:

Ruengsang et al., "An integrative framework reveals that coordinating cell
cycle with metabolism is required for the transition of cassava's fiber-rich
to starchy root."
