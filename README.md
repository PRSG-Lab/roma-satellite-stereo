# Satellite stereo reconstruction across four sensors

**Evaluating RoMa v2 and SIFT for relative orientation and 3D reconstruction from satellite imagery**

[Namhoon Kim](https://orcid.org/0000-0001-8504-4245) · Jeonbuk National University  
[Suhong Yoo](https://orcid.org/0000-0002-2122-0534) · Namseoul University

[Interactive figures](https://prsg-lab.github.io/roma-satellite-stereo/) · [Download the repository](https://github.com/PRSG-Lab/roma-satellite-stereo/archive/refs/heads/main.zip) · [Table definitions](tables/README.md)

## Research question

How does the spatial distribution of image correspondences affect relative orientation and the subsequent reconstruction of terrain and buildings? We compared SIFT and RoMa v2 on five stereo pairs acquired with CAS-500-1, KOMPSAT-3A, WorldView-3 and Pléiades Neo. Census-SGM and FoundationStereo supplied the dense matches. Each city contributed three 1 km squares.

In Daejeon, SIFT ties occupied 3,163 blocks and RoMa v2 ties occupied 4,404. Of the 1,261 blocks sampled exclusively by RoMa v2, 800 contained a tie within four pixels under the SIFT correction. The same comparison in Seoul yielded 787 of 803 blocks. The [spatial support panel](https://prsg-lab.github.io/roma-satellite-stereo/#support) shows the underlying counts and the dependence of agreement on the scoring sample.

## Reproduction

[Reproducibility records](records/) document the spatial partition, sampling seeds, window counts and file comparisons. The verification script checks the withheld observations, fitting blocks and paired draws against the public geometry replay.

Open [docs/index.html](docs/index.html) in a browser after extracting the archive. The six panels use embedded statistics and run offline. Each panel provides the numerical observations behind its graphics.

The analysis runs on a CPU with Python 3.10 or later and NumPy. We tested Python 3.11.7 and NumPy 1.26.4. From the root of the extracted repository run

```sh
python -m pip install -r requirements.txt
python reproduce.py --verify
python -B -m unittest discover -s heights -p test_heights.py
```

The first analysis command checks the SHA-256 manifest and writes a new `results/` directory. Use `--out` to select a different destination. For the separate Zenodo archives, extract the data and software ZIP files into the same parent directory. Their paths share a common root, `roma-satellite-stereo/`. The data record also provides a standalone copy of the viewer.

### Level 1 · Numerical reproduction

| Output | Contents |
|---|---|
| `results/tables/` | Nine numerical tables and an audit of 504 entries against the reported precision |
| `results/plots/` | Six vector figures covering spatial sampling, coverage, acceptance, height agreement, sample size and fusion |
| `results/index.html` | Interactive graphs, block counts and downloadable records |

The figures plot intermediate statistics. The archive excludes satellite imagery, camera files, surface grids, point clouds and airborne reference products. Table 2 gives the reference and shared sample counts and fractions. Its 18 absolute elevation percentiles remain with the reference data. The numerical plots use a common design for comparing the sites.

### Level 2 · Reanalysis

| Analysis | Intermediate observations | Recomputed quantities |
|---|---|---|
| [Relative orientation](geometry/README.md) | Block medians, Huber score terms, residuals, terrain proposals and trial summaries | Transverse translations, terrain decisions, cross-scores, matched block allocations and perturbation responses |
| [Reconstruction](experiments/README.md) | Counts by area, imaging configuration, decision and matcher | Coverage, density, policy sensitivity, extent and fusion contrasts |
| [Height agreement](heights/README.md) | Residual sums, pooled quantiles, paired counts in 100 m blocks | Bias, MAE, RMSE, area within tolerance, paired changes and 95% bootstrap intervals |

Individual scripts accept a separate output directory. For example, the commands below compare acceptance at 60% and 65%.

```sh
python geometry/replay.py --threshold 0.60 --out results/rule60
python geometry/replay.py --threshold 0.65 --out results/rule65
```

The analysis reads archived estimates for Seoul's selected spatial correction, the fitted models in individual trials, the original registration shifts and the pooled order statistics. The underlying matching, reprojection, dense reconstruction and surface registration took place before aggregation. The release supports statistical reanalysis at the original block sizes and footprints.

## Experimental design

| Site | Sensor | Pair selection | Height comparison |
|---|---|---|---|
| Daejeon | CAS-500-1 | 18 and 12 November 2024 | Paired reconstructions |
| Seoul | KOMPSAT-3A | 14 and 6 February 2017 | Paired reconstructions |
| San Fernando | WorldView-3 | Middle and later acquisitions | Airborne LiDAR |
| Marseille | Pléiades Neo 3 | Two pairs sharing the middle image | Airborne surface model |

The [ledger](experiments/runs.csv) records 72 primary conditions and eight additional processing extents. The primary series produced 64 populated products and two empty products. Six Daejeon conditions stopped at the orientation decision. Six subsequent runs used the rejected SIFT correction. A further 36 Marseille runs tested the outer pair and three-pair fusion. The ledger retains the original decisions and links each replay to its area and configuration.

Across 24 area–matcher comparisons, mean coverage changed by 0.2573 percentage points from SIFT to RoMa v2 when each fitted correction entered dense matching. Assigning zero coverage to rejected configurations yielded 11.9743 points. Substituting the corresponding base result yielded 10.6082 points. The [acceptance panel](https://prsg-lab.github.io/roma-satellite-stereo/#gates) traces these estimates across the threshold range. The five pairs underlie all 24 contrasts.

The [height comparison](https://prsg-lab.github.io/roma-satellite-stereo/#accuracy) uses the full valid reference area for coverage within tolerance. Error statistics are available for each reconstructed footprint and the intersection of all six configurations. The paired spatial bootstrap draws blocks within each study area and preserves correspondence across configurations.

## Attribution and reuse

Cite Namhoon Kim and Suhong Yoo, *Evaluating RoMa v2 and SIFT for relative orientation and 3D reconstruction from satellite imagery*, intermediate statistics and analysis software, release 1.0. Include the repository revision with derived analyses. The [data licence](DATA_LICENSE.md) covers the statistics under CC BY 4.0. The [MIT licence](LICENSE) covers the analysis programs and viewer code. The authors retain the third-party inputs under their original terms.
