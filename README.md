# Quantitative cytoarchitecture of the human thalamus – analysis code

Code and data to reproduce the cellular morphometric statistics of

> Uylings H.B.M., Bludau S., Devakuruparan S., Smeets W.J.A.J., Brandstetter A., Mohlberg H., Amunts K.
> **Three-dimensional probabilistic maps and quantitative cytoarchitecture of the human thalamus.**
> *Neuron* (submitted).

The repository contains the morphometric feature table of 29 thalamic nuclei from 10 postmortem
brains, the complete statistical analysis, and the plots of the paper. A single script recomputes
all results and checks every reported number against the paper.

---

## Contents

- [Quick start](#quick-start)
- [What is reproduced](#what-is-reproduced)
- [Repository structure](#repository-structure)
- [Data](#data)
- [Analysis](#analysis)
- [Requirements](#requirements)
- [Related resources](#related-resources)
- [Citation, license and contact](#citation-license-and-contact)

---

## Quick start

```matlab
>> run('path/to/julich-brain-thalamus-morphometry/run_all.m')
```

`run_all.m` runs the three steps below and writes everything to `output/` (not tracked by git):

| Step | Function | Output |
|---|---|---|
| 1. Statistics | `matlab/thalamus_morphometry_analysis.m` | `output/results/*.csv` |
| 2. Plots and Table 4 | `matlab/make_figures_and_tables.m` | `output/figures/*.png`, `output/results/table4_omnibus.csv` |
| 3. Verification | `tests/verify_results.m` | PASS/FAIL list in the command window |

The run ends with a list of all checks (excerpt):

```
Check                                         Paper                            Reproduced
Table 4: intensity_mean_mean                  log F=247.7 eta2=0.605 W=0.993   log F=247.7 eta2=0.605 W=0.993   PASS
Global PERMANOVA                              n=290 pseudo-F=9.1 p=0.0002      n=290 pseudo-F=9.1 p=0.0002      PASS
Figure 2: pairs different (FDR p < 0.05)      357                              357                              PASS
Figure 2: nominal only AM-CL                  p=0.045 FDR p=0.051              p=0.045 FDR p=0.051              PASS
Results: features differing VPL-VPM           7                                7                                PASS
Reference table: pairwise_multivariate.csv    identical                                                         PASS
...
49 of 49 checks passed.
```

Runtime is about 7 minutes on a desktop PC. The random seed is fixed, so the permutation
p-values (406 nucleus pairs × 4,999 permutations) are reproduced exactly.

## What is reproduced

| Paper | Content | Result file | Figure / table file |
|---|---|---|---|
| Table 4 | Omnibus linear mixed model per feature: transform, F, partial η², residual Shapiro–Wilk W, df | `omnibus_results.csv` | `table4_omnibus.csv` |
| Results, global test | PERMANOVA on subject × nucleus aggregates (n = 290): pseudo-F = 9.1, p = 0.0002; PERMDISP | `global_multivariate_all_nuclei.csv` | – |
| Figure 2 | Pairwise multivariate PERMANOVA of all 406 nucleus pairs (357 different, FDR p < 0.05) | `pairwise_multivariate.csv` | `figure2_pairwise_multivariate.png` |
| Results, non-distinct pairs | Per-feature contrasts of all pairs (e.g. VPL–VPM differ in 7, AV–AM in 8 features) | `pairwise_comparisons.csv` | `pairwise_feature_counts.png`, `pairwise_per_feature/*.png` |

Additional robustness analyses are written as well: variance components, slope homogeneity
(nucleus × area), cluster-robust omnibus tests, sensitivity models, PERMDISP per nucleus,
VIM/VLP/VPL contrasts and feature redundancy (see [`results/README.md`](results/README.md)).

The reference output of the verified run is included in [`results/`](results) and
[`figures/`](figures), so the results can be inspected without running the code.

## Repository structure

```
julich-brain-thalamus-morphometry/
├── run_all.m             one-click reproduction (analysis, plots, verification)
├── data/                 morphometric feature table and nucleus list
├── matlab/               analysis and plotting functions
├── tests/                verification against the numbers reported in the paper
├── results/              reference result tables (output of the verified run)
├── figures/              reference plots (output of the verified run)
├── CITATION.cff
└── LICENSE
```

Every folder has its own README describing its files.

## Data

[`data/thalamus_morphometric_features.csv`](data) – 4,830 rows, one area-weighted morphometric
feature set per subject × section × nucleus × hemisphere.

- **Subjects:** sub-05 … sub-13 and sub-21 (BigBrain2), identifiers as in the paper and in EBRAINS.
- **Nuclei:** the 29 nuclei of the paper, abbreviations as in the paper
  ([`data/nuclei.csv`](data/nuclei.csv) lists names, groups and plotting order).
- **Features:** the 14 morphometric features of Table S2 (cell density, soma size, soma shape,
  staining intensity, spatial arrangement) plus descriptive columns.

How the table was generated (cell-body segmentation with a Contour Proposal Network,
`regionprops` per cell, area-weighted pooling per section) is described in the STAR Methods and
in [`data/README.md`](data/README.md).

## Analysis

All models follow the STAR Methods of the paper:

1. **Omnibus test per feature** – linear mixed model fitted by REML
   `feature ~ nucleus + area_z + hemisphere + (1|subject) + (1|subject:section)`;
   Type-III F with Satterthwaite df; partial η²; variance-stabilising transform chosen per
   feature from a Box-Cox grid by residual normality.
2. **Pairwise contrasts per feature** – 406 linear contrasts of the mixed model per feature;
   Benjamini–Hochberg FDR within feature and, as a stricter check, across all 5,684 tests.
3. **Global multivariate test** – PERMANOVA (location) and PERMDISP (dispersion) on the 14
   features of the subject × nucleus aggregates (n = 290), subject and area residualised,
   nucleus labels permuted within subject (4,999 permutations).
4. **Pairwise multivariate tests** – the same PERMANOVA for each of the 406 nucleus pairs,
   Benjamini–Hochberg FDR across pairs.

## Requirements

- MATLAB R2025b or newer
- Statistics and Machine Learning Toolbox

No further toolboxes or external code are needed. The analysis of the paper was run with
MATLAB R2025b; the reference output in this repository was reproduced with MATLAB R2026b.

## Related resources

- Probabilistic maps and maximum probability map of the thalamic nuclei: Julich-Brain Atlas,
  [EBRAINS multilevel human brain atlas](https://ebrains.eu/data-tools-services/brain-atlases/human-brain)
- Cell-body segmentation: [celldetection](https://github.com/FZJ-INM1-BDA/celldetection)
  (Upschulte et al., 2022)

## Citation, license and contact

Please cite the paper above when using code or data from this repository
(machine-readable metadata in [`CITATION.cff`](CITATION.cff)).

Code and data are released under the [Apache License 2.0](LICENSE).

- Lead contact: Katrin Amunts (k.amunts@fz-juelich.de)
- Code: Sebastian Bludau, Institute of Neuroscience and Medicine (INM-1), Forschungszentrum Jülich
