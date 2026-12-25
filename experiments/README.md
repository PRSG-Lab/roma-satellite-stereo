# Experimental design and reconstruction outcomes

The study compared three camera configurations and two dense matchers in twelve 1 km squares. The 24 paired contrasts share five stereo orientations across four image sets. Marseille pairs A and B share the middle acquisition. Each area contributes one comparison per dense matcher.

Run the following command from the repository root with Python 3.9 or later. The script uses the standard library.

```sh
python experiments/analyze.py --out results/experiments
```

Omit `--out` to run the numerical checks in memory. The program checks the experimental design, replay links, observation counts, density, geometry decisions, paired contrasts, extent checks and fusion counts. Discrepancies raise a Python exception.

## Sampling and identifiers

| Site | Sensor | Processing level | Pair selection |
|---|---|---|---|
| DJN · Daejeon | CAS-500-1 | Level 1R | 18 November 2024 reference and 12 November target |
| SEL · Seoul | KOMPSAT-3A | Level 1R | 14 February 2017 reference and 6 February target |
| BUE · San Fernando | WorldView-3 | Level 1B | Middle and later acquisitions |
| MRS · Marseille | Pléiades Neo 3 | SENSOR | Middle image paired with the earlier (A) and later (B) images |

The final two digits of each area identifier (`aoi`) index the three squares within a site. The first character of `arm` denotes Census-SGM (C) or FoundationStereo (F). The digit denotes the base cameras (0), SIFT adjustment (1) or RoMa v2 adjustment (2). Daejeon's base cameras include the four-parameter correction applied once to each generated RPC.

The authors moved BUE01 and BUE02 after examining the initial coverage maps. The airborne reference covered 34.83% and 0% of the initial squares, respectively. The revised locations reflect reference availability, surface relief and land cover. BUE03 retained its original location with 99.97% reference coverage. The ledger assigns the replacement measurements to BUE01 and BUE02. Each area contributes once to the primary analysis.

## Input files

### runs.csv

Each row represents a planned condition or a subsequent reconstruction. The key comprises `series`, `aoi`, `arm`, `edge_m` and `pairs`.

| Series | Rows | Interpretation |
|---|---:|---|
| primary | 72 | Twelve squares × six arms. The initial decisions yielded 64 products, six skipped conditions and two empty products. |
| extent | 8 | Two additional processing widths at SEL01 and MRS01 with C2 and F2. Together with the primary series these form the 80 planned conditions. |
| replay | 6 | Dense matching with the original SIFT estimate for the six skipped Daejeon conditions. Each replay links to a primary row by area and arm. |
| configuration | 36 | Outer and A+B+Outer products for three Marseille areas and six arms. The primary series supplies the 18 A+B products. |

The `origin` field identifies the original experiment (`original`), revised San Fernando areas (`BUE12`), Daejeon follow-up (`diagnostic_replay`) or Marseille extension (`outer_study`). The `pairs` field records a single stereo pair (`Single`), fusion of the two central pairs (`A+B`), the earliest and latest images (`Outer`), or fusion of all three pairs (`A+B+Outer`).

Each square has side length `edge_m` in metres. The 1 m grid contains `requested_cells = edge_m²` cells. The count of occupied cells is `observed_cells` and the retained point count is `points`. Coverage (`coverage_pct`) equals 100 times the occupied fraction. Density (`points_m2`) divides the retained point count by the requested area in square metres.

The `status` field distinguishes a positive count (`produced`), a completed reconstruction with zero observations (`empty`) and a decision to stop before dense matching (`skipped`). The last category has blank outcome fields. The paired analysis assigns a value according to the selected decision rule.

### pairs.csv and decisions.csv

`pairs.csv` gives the sensor, reference and target dates, acquisition interval (s), convergence and view angles (degrees), base-to-height ratio, local column and row sampling distances (m) and base camera source. Timing follows recorded image centres in Korea, first-line times in San Fernando and DIMAP times in Marseille. The Outer configuration uses the earliest image as reference.

`decisions.csv` records the primary adjustment for each pair and tie source. A qualifying tie has an absolute transverse residual of at most four native target pixels. The field `q` is the mean qualifying fraction over occupied fitting blocks with equal block weights. The field `p` is the fraction of blocks with at least one qualifying tie. The counts `qualifying_ties` and `supporting_blocks` enter the decision alongside both fractions. Acceptance (`accepted = 1`) requires Q and P of at least 0.60, 24 qualifying ties and four supporting blocks.

### extent.csv

Each observation refers to the central 500 m square within the specified processing extent. The shared denominator is 250,000 cells. Fields beginning with `centre500_` give occupied cells and retained points. The fields `centre_obs_pct` and `centre_points_m2` report the corresponding coverage and density. The four 1 km rows reuse primary products.

### marseille.csv and fusion_changes.csv

`marseille.csv` gives aggregate airborne comparisons by area, arm and pair configuration. The fields `reference_n`, `own_n` and `common_n` count valid reference cells, cells observed by each product, and cells observed across all three pair configurations for that arm. The suffixes `MAE_m` and `RMSE_m` denote mean absolute error and root mean squared error in metres. The field `area_2m_pct` expresses the area with absolute error up to 2 m as a percentage of the reference area.

`fusion_changes.csv` partitions cells by the transition from A+B to A+B+Outer. The field `area` matches `aoi`. Counts ending in `_n` identify gained, lost and retained cells. The gain and loss percentages use the full square. The two `le2_pct` values use gained and retained counts, respectively, and compare the fused heights with the airborne reference. A retained cell can draw observations from a different pair after fusion.

## Derived tables

| Output | Definition |
|---|---|
| `contrasts.csv` | Paired counts and differences by area and matcher. Suffixes 0, 1 and 2 follow the arm codes. Differences follow RoMa v2 minus SIFT. |
| `summary.csv` | Coverage, density, points per occupied cell and contrasts by site and matcher. Each AOI–matcher observation receives equal weight for coverage. Points per occupied cell use the ratio of pooled totals. |
| `thresholds.csv` | Sensitivity to equal Q and P cutoffs from 40% to 80% in one percentage point steps. Each adjustment stays fixed. Both Marseille pairs meet all cutoffs in this interval. |
| `centre_ranges.csv` | Largest minus smallest coverage across the three extents, in percentage points. |
| `marseille_pooled.csv` | Coverage, density, area within 2 m, and pooled own and common RMSE. The pooling procedure weights squared RMSE by the corresponding cell count before taking the square root. Rows C2 and F2 reproduce the six reported configurations. |

The `zero` policy assigns zero to rejected conditions. The `fallback` policy substitutes the matching base-camera product. The `replay` policy uses the measured products of all fitted corrections, including the six later runs. At the original cutoff the respective mean coverage differences are **11.9743**, **10.6082** and **0.2573** percentage points. Under replay, 16 of 24 contrasts are positive and the median is 0.0705 percentage points. The three policies describe the same set of areas and fitted corrections.
