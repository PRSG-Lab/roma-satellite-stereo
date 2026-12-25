# Elevation differences and reference agreement

This analysis pools observations from three 1 km squares per city. Each square contains one million 1 m cells. Independent airborne reference surfaces covered 2,999,551 cells in San Fernando (BUE) and 3,000,000 in Marseille (MRS). The Daejeon (DJN) and Seoul (SEL) comparisons measure agreement between reconstructions.

Run from the repository root with Python 3.10 or later and NumPy 1.24 or later.

```sh
python heights/reproduce.py --out results/heights
python -B -m unittest discover -s heights -p test_heights.py
```

Omitting `--out` runs the calculations in memory. The defaults reproduce the paired bootstrap. The options `--seed` and `--repetitions` support independent sensitivity analyses.

## Analysis

| Output | Quantity and sample |
|---|---|
| `table05_paired_changes.csv` | RoMa v2 minus SIFT elevation on the satellite footprint shared by both runs in each city. The Daejeon contrast includes the diagnostic SIFT replay. |
| `table06_errors.csv` | Vertical errors over the observed cells of each configuration and over the cells shared by all six configurations. |
| `table07_intersections.csv` | Changes in area and height agreement for five paired contrasts per reference city. |
| `table08_uncertainty.csv` | Paired block intervals for area changes and the sensitivity of paired RMSE to horizontal registration. |
| `figure11_tolerance.csv` | Cumulative reference area within 501 vertical tolerances from 0 to 5 m. |
| `figure12_area.csv` | Area changes for each square and matcher in panels a and b. The block counts in `data/area_changes.csv` supply the map values. |
| `local_relief.csv` | Area within 2 m for each relief class, square and city. |

### Reference heights and support

Each error equals the reconstructed height minus the airborne surface height. The San Fernando calculation assumes ellipsoidal heights for the reference. In Marseille, subtraction of local RAF20 values brought satellite elevations to NGF-IGN69. The first two columns of Table 5 for each matcher describe a different sample, since those contrasts use both reconstructed surfaces regardless of airborne coverage.

For each support set, bias and mean absolute error equal the pooled signed and absolute error sums divided by the pooled count. The square root of the pooled mean squared error gives RMSE. A normalisation factor of 1.4826 converts the pooled median absolute deviation to NMAD. The released quantiles summarise the original cell distributions. The script reads those estimates directly, pools the additive error statistics, and verifies the counts associated with each quantile.

Area within tolerance, A(t), equals 100 times the count of observed cells with absolute error at most t divided by the valid airborne reference count. Missing satellite observations remain in the denominator. Table 6 uses the configuration-specific footprint for A(1) and A(2). Each paired comparison in Table 7 reports the difference B minus A. The term `shared_a2_pp` measures the change in the count within 2 m on the intersection. The term `exclusive_a2_pp` accounts for cells gained or lost. Both terms use the full reference denominator.

### Spatial uncertainty and horizontal registration

The analysis divides each square into 100 blocks of 100 m by 100 m. Each of 10,000 replicates draws 100 blocks with replacement per square and uses the same draw for all six arms. Sampling proceeds by replicate, square and block, with PCG64 initialised to 20261223 in each city. The 2.5th and 97.5th percentiles of the pooled area contrasts describe spatial variation within the sampled areas. The camera adjustments and reference surfaces remain fixed during resampling.

For each rotation, the original registration analysis estimated a horizontal shift from two squares and evaluated it on the third. Both products and both reference registrations had to cover each retained cell. The release preserves the shared count and squared error totals recovered from each fold's unrounded RMSE. These quantities support a new pooled RMSE calculation under both registrations. The fit itself requires the protected surfaces.

## Data dictionary

The seven UTF-8 CSV files in `data/` contain counts, error summaries and quantiles. The smallest spatial units represented in the release are 100 m blocks. The fields `aoi` and `area` identify a square by its city code and two-digit index. A three-letter code denotes a city pool. C denotes Census-SGM and F denotes FoundationStereo. An arm combines the dense matcher with the base cameras (0), SIFT (1) or RoMa v2 (2). Suffixes `_m`, `_m2`, `_pct`, `_pp` and `_n` denote metres, square metres, percent, percentage points and counts.

| Input | Fields |
|---|---|
| `paired_changes.csv` | `shared_n` counts cells observed by both adjusted products. `gained_n` and `lost_n` count cells added and removed under RoMa v2. `sum_dz_m` and `sum_sq_dz_m2` accumulate signed and squared changes on the shared footprint. `median_dz_m` and `abs_p95_dz_m` give the signed median and the 95th percentile of absolute changes. |
| `error_sums.csv` | `reference_n` counts valid airborne cells. `support` selects one arm (`own`), all six (`common`) or a named pair, such as `C1_C2`. `n` counts evaluated cells. `sum_m`, `sum_abs_m` and `sum_sq_m2` accumulate signed, absolute and squared errors. `within_1m_n`, `within_2m_n` and `above_100m_n` use absolute errors. |
| `error_quantiles.csv` | For each city, support and arm, `median_m` is the signed median, `p95_abs_m` the 95th percentile of absolute errors, and `mad_m` the median absolute deviation from the signed median. |
| `area_changes.csv` | `block` runs from 0 to 99 by row within each square. `reference_n` counts valid airborne cells. `base_n`, `sift_n` and `roma_n` count cells within 2 m for one dense matcher. |
| `alignment.csv` | `aoi` identifies the held-out square and `phase` records the original or shifted reference. `n` counts fixed locations. `sift_sq_m2` and `roma_sq_m2` give squared error totals. |
| `tolerances.csv` | `tolerance_cm` gives the inclusive threshold. Each arm column records the cumulative count within this threshold. The counts recover integer numerators from archived full-precision area shares. |
| `relief.csv` | `range_lt3` and `range_ge3` group cells by the range of airborne heights in a 5 m by 5 m neighbourhood. The threshold is 3 m. `reference_n` and `within_2m_n` refer to the selected class. |

The archive preserves the pooled order statistics, the original spatial partition and the selected support sets. Recomputing cell quantiles, changing the block boundaries or defining new masks requires access to the source grids.
