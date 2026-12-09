# ALICE Run 3 Pb–Pb Flow Analysis

C++ analysis tasks and ROOT macros for a master's project on multiparticle azimuthal correlations in ALICE Run 3 Pb–Pb collisions at a nucleon–nucleon centre-of-mass energy of 5.36 TeV. The workflow evaluates flow harmonics, symmetric cumulants, and normalized symmetric cumulants in data and Monte Carlo samples.

## Analysis workflow

1. Select events and tracks and apply analysis weights in the O2Physics workflow.
2. Fill correlation profiles for two-, four-, and six-particle observables, including two-particle correlations with pseudorapidity gaps.
3. Use ROOT macros to calculate observables, estimate statistical uncertainties by bootstrapping, evaluate systematic variations, and produce plots.

## Main files

| Path | Role |
| --- | --- |
| [multiparticleCumulants.cxx](multiparticleCumulants.cxx) | O2Physics analysis task for multiparticle correlations. |
| [config-3.json](config-3.json) and [wf-3.sh](wf-3.sh) | Example configuration and workflow for the 2023 Pb–Pb samples. |
| [analysis_config/](analysis_config/) | Analysis selection, binning, and correlation-cut settings. |
| [CalculateData_vnscVScent.C](CalculateData_vnscVScent.C) | Centrality-dependent observables and uncertainties. |
| [Plotting.C](Plotting.C) and [CalculateData.sh](CalculateData.sh) | ROOT plotting macros and the post-processing sequence. |

## Running the analysis

The event-processing workflow requires an O2Physics environment with the multiparticle cumulants task built. Configure the AO2D inputs, weights, and data or simulation settings in `config-3.json` before using the workflow in `wf-3.sh`.

The ROOT post-processing macros expect analysis output files and, for systematic studies, the corresponding variation files. Update the local input and output paths in the macros before running the sequence in `CalculateData.sh`. The [data/](data/) directory contains HEPData reference tables used for comparisons.

The related changes to the upstream multiparticle cumulants task are documented in [O2Physics PR #16619](https://github.com/AliceO2Group/O2Physics/pull/16619).
