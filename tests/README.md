# tests

| File | Purpose |
|---|---|
| `verify_results.m` | Checks reproduced results against every number reported in the paper |

```matlab
ok = verify_results(results_dir)                  % checks against the paper
ok = verify_results(results_dir, reference_dir)   % plus comparison with ../results (rel. tol. 1e-4)
```

`run_all.m` calls it automatically with `output/results` and `results/`.

## Checks

| Group | Checked values |
|---|---|
| Data | 4,830 observations, 29 nuclei, 10 subjects |
| Table 4 | Transform, F, partial η², residual W of all 14 features (rounded as in the paper); df1 = 28; df2 range 4,490–4,580; largest FDR p < 10⁻¹⁵⁵ |
| Global test | PERMANOVA n = 290, pseudo-F = 9.1, p = 0.0002 |
| Figure 2 | 406 pairs, 357 different, 49 not different; nominal only AM–CL (p = 0.045, FDR p = 0.051) and VLa–VPi (p = 0.048, FDR p = 0.054) |
| Results text | Multivariate FDR p of VLP–VPL, AV–AM, VM–VLa, VPL–VPM; number of differing features of these pairs (3, 8, 5, 7); every non-distinct pair differs in ≥ 2 features; VLP–VPL cell density and nearest-neighbour distance |
| Reference tables | All `.csv` files in `results/` identical within relative tolerance 1e-4 (optional; absorbs optimiser differences between MATLAB releases) |

Each check prints the value of the paper, the reproduced value and PASS/FAIL; the function
returns `true` if all checks pass.
