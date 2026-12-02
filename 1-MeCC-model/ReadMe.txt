MeCC BOOLEAN MODEL
=================

OVERVIEW
--------

This repository contains R scripts for the construction, analysis, and validation of the 14-node cassava Meristematic Cell Cycle (MeCC) Boolean regulatory network.

The model was developed as part of the study:

Ruengsang et al., "An integrative framework reveals that coordinating cell cycle with metabolism is required for the transition of cassava's fiber-rich to starchy root."

REPOSITORY CONTENTS
-------------------

1. 1-MeCC_synchronous.R
   Synchronous Boolean analysis, attractor identification, basin calculation, and cell-cycle stage classification.

2. 2-MeCC_asynchronous.R
   Asynchronous attractor identification and basin analysis.

3. 3-MeCC_mutant_validation.R
   In silico loss-of-function (LoF) and gain-of-function (GoF) perturbation analysis.

4. 4-MeCC_robustness_analysis.R
   Network robustness analysis using random Boolean networks and perturbations.

REQUIREMENTS
------------

- R
- BoolNet
- ggplot2
- igraph

Install the required R packages using:

install.packages(c("BoolNet", "ggplot2", "igraph"))

USAGE
-----

Run the scripts in the following order:

Rscript 1-MeCC_synchronous.R
Rscript 2-MeCC_asynchronous.R
Rscript 3-MeCC_mutant_validation.R
Rscript 4-MeCC_robustness_analysis.R

NOTES
-----

- Script 1 generates the Boolean network file (MeCC.bnet) and transition table required by Script 2.
- Script 3 uses the network and helper functions from Script 1.
- Script 4 requires MeCC.bnet.
- Update the project directory paths in the scripts before execution.

OUTPUTS
-------

The scripts generate:

- Boolean network and attractor state files.
- Attractor basin summaries.
- Cell-cycle attractor heatmaps.
- Mutant validation results.
- Network robustness summaries and histograms.

Results are saved in separate output directories for each analysis.

CITATION
--------

Please cite the associated research article when using this code:

Ruengsang et al., "An integrative framework reveals that coordinating cell cycle with metabolism is required for the transition of cassava's fiber-rich to starchy root."