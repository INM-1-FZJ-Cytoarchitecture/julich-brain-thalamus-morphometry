# data

Input data of the analysis.

| File | Content |
|---|---|
| `thalamus_morphometric_features.csv` | Morphometric feature table, 4,830 rows × 37 columns |
| `nuclei.csv` | The 29 nuclei: plotting order, abbreviation, name, group |

## thalamus_morphometric_features.csv

One row per **subject × section × nucleus × hemisphere**: the area-weighted mean of all
delineations of that nucleus in that section and hemisphere.

**Cohort:** 10 postmortem brains, sub-05 … sub-13 and sub-21 (BigBrain2). Subject identifiers
are those of the paper (Table 1) and of the Julich-Brain datasets in EBRAINS.

**Generation** (details in the STAR Methods of the paper):

1. Nuclei delineated on cell-body-stained 20 µm sections, scanned at 1 µm/pixel.
2. Cell bodies segmented with a Contour Proposal Network
   ([celldetection](https://github.com/FZJ-INM1-BDA/celldetection), model
   `vacumu_CpnResNeXt101UNet-f33b2634bb51f299`).
3. Per cell: area, perimeter, maximum Feret diameter, eccentricity, solidity, intensity and
   centroid (scikit-image `regionprops`).
4. Per delineation: density, size, shape, intensity and spatial-arrangement features.
5. Per subject × section × nucleus × hemisphere: mean weighted by the delineation area.

### Columns

| Column | Description |
|---|---|
| `subject` | Subject identifier (sub-05 … sub-21) |
| `section` | Section number |
| `nucleus` | Nucleus abbreviation as in the paper (see `nuclei.csv`) |
| `hemisphere` | `left` / `right` |
| `mask_area_px` | Delineated area in pixels (1 pixel = 1 µm²); covariate `area_z` of the models |
| `mask_area_mm2`, `mask_perim_mm`, `mask_compactness`, `mask_aspect_ratio` | Geometry of the delineation |
| `n_cells` | Number of segmented cell bodies |
| `n_annotations` | Number of delineations pooled into the row |

**The 14 features analysed in the paper** (Table S2). Column names use `um` for µm.

| Category | Columns |
|---|---|
| Density | `cell_density_per_mm2`, `total_cell_area_fraction` |
| Size | `area_median_um2`, `log_area_sd`, `feret_max_mean_um`, `area_skew` |
| Shape | `circularity_mean`, `eccentricity_mean`, `solidity_mean` |
| Intensity | `intensity_mean_mean`, `intensity_std_mean` |
| Spatial arrangement | `nn_dist_mean_um`, `clark_evans_R`, `voronoi_area_cv` |

Further descriptive columns (`area_mean_um2`, `area_sd_um2`, `area_p10_um2` … `area_p90_um2`,
`log_area_mean`, `*_sd` of shape and intensity, `nn_dist_sd_um`) are included for completeness and
not used in the models.

`voronoi_area_cv` is `NaN` in 96 rows (too few cells for a Voronoi tessellation); these rows are
excluded for this feature only.

### Nuclei

The 29 nuclei and their groups follow Table 2 of the paper. ILvp comprises the suprageniculate,
limitans and posterior nuclei. Habenula, lateral and medial geniculate nucleus were mapped in
separate studies and are not part of this table.
