# matlab

Analysis and plotting functions. Usually called through [`../run_all.m`](../run_all.m).

| File | Purpose |
|---|---|
| `thalamus_morphometry_analysis.m` | Complete statistical analysis; writes the result tables |
| `make_figures_and_tables.m` | Figure 2, Table 4 and additional plots from the result tables |

## thalamus_morphometry_analysis

```matlab
thalamus_morphometry_analysis(data_csv, out_dir)          % 4,999 permutations, as in the paper
thalamus_morphometry_analysis(data_csv, out_dir, nperm)   % custom number of permutations
```

Steps, in the order of the code:

1. Read the feature table, set the anatomical order of the nuclei (reference level AD).
2. Choose a variance-stabilising transform per feature (Box-Cox grid λ ∈ {−1, −0.5, 0, 0.33, 0.5, 1, 2},
   highest Shapiro–Wilk W of the model residuals; simple transforms preferred within ΔW ≤ 0.005).
3. Omnibus linear mixed model per feature (REML, Satterthwaite df), variance components,
   slope homogeneity test and cluster-robust omnibus test.
4. Sensitivity models: additional random effect subject × nucleus; OLS on subject-level means.
5. Pairwise contrasts of all 406 nucleus pairs per feature, FDR within feature and global.
6. Contrasts VIM / VLP / VPL.
7. Aggregation to subject × nucleus (n = 290); global PERMANOVA and PERMDISP.
8. Pairwise multivariate PERMANOVA of the 406 pairs, FDR across pairs.
9. Feature redundancy (correlations, PCA).

The random seed is fixed (`rng(20260529)`) so that all permutation p-values are reproduced exactly.

## make_figures_and_tables

```matlab
make_figures_and_tables(results_dir, fig_dir)
```

| Output | Content |
|---|---|
| `figure2_pairwise_multivariate.png` | Figure 2: pairwise multivariate tests; blue = different (FDR p < 0.05), olive = nominal only (p < 0.05), red = not different |
| `pairwise_feature_counts.png` | Number of features (of 14) in which each pair differs (FDR p < 0.05) |
| `pairwise_per_feature/<feature>.png` | −log10(FDR p) of the pairwise contrasts for each feature |
| `table4_omnibus.csv` (in `results_dir`) | Table 4, values rounded as in the paper |

Nuclei are shown in anatomical order with group separators (Anterior, Medial, Posterior,
Lateral, Intralaminar, sPf, Prethalamus). Only the plots are produced; layout and typesetting
of the final figures are not part of the code.
