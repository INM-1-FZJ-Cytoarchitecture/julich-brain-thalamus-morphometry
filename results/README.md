# results

Reference result tables of the verified run (`run_all.m`, 4,999 permutations, seed 20260529).
A new run writes the same files to `output/results/`; `tests/verify_results.m` compares both.

Nuclei are given by their abbreviations in the paper, features by the column names of
`data/thalamus_morphometric_features.csv`.

## Tables used in the paper

| File | Paper | Content |
|---|---|---|
| `table4_omnibus.csv` | Table 4 | Omnibus LMM per feature, rounded as in the paper, ordered by F |
| `omnibus_results.csv` | Table 4, Results | Per feature: group, transform, λ, F, df1, Satterthwaite df2, p, partial η², residual Shapiro–Wilk W, p of slope homogeneity, FDR p |
| `global_multivariate_all_nuclei.csv` | Results | Global PERMANOVA (pseudo-F, p) and PERMDISP (F, p) on subject × nucleus aggregates; MANOVA (Wilks) for comparison |
| `pairwise_multivariate.csv` | Figure 2 | 406 nucleus pairs: pseudo-F, permutation p, FDR p |
| `pairwise_comparisons.csv` | Results | 14 features × 406 pairs: contrast estimate on the transformed scale, SE, 95 % CI, ratio A/B for log-transformed features, p, FDR p within feature, FDR p across all 5,684 tests |

## Robustness and additional analyses

| File | Content |
|---|---|
| `variance_components.csv` | Variance of the random effects subject and section, residual variance, ICCs |
| `interaction_diagnostics.csv` | Nucleus × area interaction: partial η², p; number and fraction of FDR-significant pairs whose difference changes sign within the observed area range |
| `omnibus_robust_clusterSE.csv` | Omnibus Wald F with cluster-robust (CR1) standard errors, clusters = subject × section |
| `omnibus_sensitivity.csv` | Omnibus F with an additional random effect subject × nucleus (S1) and OLS on subject-level means (S2) |
| `permdisp_per_nucleus.csv` | Mean distance of the subject aggregates to the nucleus centroid (multivariate dispersion) |
| `vim_vlp_vpl_per_feature.csv` | VIM, VLP and VPL per feature: joint test and the three pairwise contrasts |
| `vim_vlp_vpl_global.csv` | PERMANOVA / PERMDISP restricted to VIM, VLP and VPL |
| `feature_redundancy.csv`, `feature_redundancy_summary.txt` | Mean absolute correlation of each feature with the others; PCA dimensionality |
