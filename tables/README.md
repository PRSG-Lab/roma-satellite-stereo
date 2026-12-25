# Numerical tables

The table exporter reads the experiment, orientation and elevation analyses. It writes nine CSV files and a verification report under `results/tables/`. Run the commands from the repository root.

```sh
python experiments/analyze.py --out results/experiments
python geometry/replay.py --out results/geometry
python heights/reproduce.py --out results/heights
python paper_tables.py --results results
```

The checks use the default processing and resampling settings. For sensitivity analyses, choose a separate directory for the modified run.

## Source and interpretation

| File | Inputs and interpretation |
|---|---|
| `table01.csv` | Scene metadata from `experiments/pairs.csv`. Acquisition intervals use days across dates and seconds within a date. Viewing angles are in degrees. |
| `table02.csv` | Counts of airborne reference cells and cells shared by the six satellite configurations, derived from `heights/data/error_sums.csv`. The shared fraction uses the valid airborne area of the square. The release omits the 18 absolute reference height percentiles. |
| `table03.csv` | Fitting ties and blocks from the full support of each correspondence method. Q is the mean within-block agreement fraction and P is the fraction of occupied blocks with a qualifying tie. The transverse and along-parallax components give the target-image displacement in pixels. The estimated transverse shift applies to translation models. The Seoul correction uses the archived centre value of its spatial field. The last two columns summarise absolute residuals on the pooled diagnostic sample. |
| `table04.csv` | Mean coverage and point density across equal-area squares under the replay policy. The six Daejeon diagnostic products supply the SIFT values. The suffixes 20 and 21 denote RoMa v2 minus base and RoMa v2 minus SIFT. |
| `table05.csv` | Paired satellite height differences by city. Counts use the full intersection of reconstructed cells across the two adjustments for each matcher. |
| `table06.csv` | Error statistics for the intersection of all six products and for each product's own observed area. A(1) and A(2) use valid airborne cells as the denominator. |
| `table07.csv` | Height errors at paired locations. Area changes follow the order B minus A. |
| `table08.csv` | Changes in A(2) from the base and SIFT solutions to RoMa v2, with 95% intervals. The last two columns give the change in paired RMSE in millimetres from SIFT to RoMa v2 before and after horizontal registration. |
| `table09.csv` | Three Marseille pair combinations per dense matcher under RoMa v2 adjustment. The shared sample comprises locations observed in all three combinations for that matcher. |

The input dictionaries in the [experiment](../experiments/README.md), [orientation](../geometry/README.md) and [height](../heights/README.md) directories define the run codes, samples and units.

## Verification

`directions.csv` provides the two components of the transverse unit vector in the target image. The along-parallax vector follows a quarter turn from (column, row) to (−row, column). Positive image coordinates increase to the right and down.

`targets.csv` stores the 504 public numerical entries extracted from the manuscript at their printed precision. Each entry has a table number, a row key, a field name and its printed value. A vertical bar separates the components of a row key. The exporter computes the tables before loading these targets.

Counts require exact agreement. Decimal entries allow half a unit in the final reported place plus a floating-point allowance of 10⁻¹⁰. Values displayed below 0.001 must lie strictly between zero and 0.001. The file `verification.csv` records the row and verified field counts per table. A missing field, repeated key or discrepancy raises an exception before export.
