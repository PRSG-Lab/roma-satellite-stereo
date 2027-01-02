# Local alignment and DSM selection

These aggregate records accompany a post hoc check of local camera correction
in San Fernando (BUE). The [source release](https://github.com/PRSG-Lab/roma-satellite-stereo/tree/4a4462f90463282d4de7b6b01d783bf46e79f8b7)
provides the original 100 m ground-block counts. The new area medians make
the choice between two existing digital surface models (DSMs) explicit.

**The local field failed the slope test.** The largest change per pixel at a
scene-fallback boundary was 1.753983 px/px by the two-axis forward difference.
The limit was 0.01. The experiment stopped before generating locally corrected
DSMs. Whether local correction recovers lost heights remains unknown. The
selection gains below concern the original and scene-corrected DSMs.

## Recompute the 2 m completeness gain

Run this example from the repository root with Python 3.10+ and NumPy. The three
areas use one decision each for both matchers. Compare the absolute **signed
area medians** for the original and RoMa v2 scene cameras. Then use ground
counts to score the fixed choices before filling. C denotes Census-SGM and F
denotes FoundationStereo. The denominator includes every valid reference cell.

~~~python
import csv
from pathlib import Path
import numpy as np

def read(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

areas = ["BUE01", "BUE02", "BUE03"]
med = {r["aoi"]: r for r in read("local_correction/aoi_residuals.csv")
       if r["pair"] == "BUE"}
take_base = np.array([abs(float(med[a]["base_px"])) <
                      abs(float(med[a]["roma_px"])) for a in areas])[:, None]
print("Camera codes", np.where(take_base[:, 0], 0, 2).tolist())
data = read("heights/data/area_changes.csv")
rng = np.random.Generator(np.random.PCG64(20261223))
draws = rng.integers(0, 100, size=(10000, 3, 100), dtype=np.int64)

def total(x):
    return x[np.arange(3)[None, :, None], draws].sum(axis=(1, 2))

for m in "CF":
    records = {(r["aoi"], int(r["block"])): r for r in data
               if r["matcher"] == m and r["aoi"] in areas}
    assert len(records) == 300
    def grid(key):
        return np.array([[int(records[a, i][key]) for i in range(100)]
                         for a in areas], dtype=np.int64)
    ref, base, scene = map(grid, ["reference_n", "base_n", "roma_n"])
    selected = np.where(take_base, base, scene)
    gain = selected - scene
    lo, hi = np.percentile(100 * total(gain) / total(ref), [2.5, 97.5])
    print(m, ref.sum(), scene.sum(), selected.sum(),
          f"{100 * gain.sum() / ref.sum():+.2f} pp [{lo:.2f}, {hi:.2f}]")
~~~

Expected camera codes are 2, 2, 0. All 2,999,551 valid cells enter the
point estimates. Each replicate resamples 100 blocks per area with replacement.
The paired draws capture spatial variability within this stereo pair.

| Matcher | Scene passes | Selected passes | Gain in percentage points (95% interval) |
|---|---:|---:|---:|
| C | 1,910,919 | 2,065,370 | +5.15 [4.66, 5.68] |
| F | 1,865,759 | 1,979,774 | +3.80 [3.49, 4.11] |

To check filling at equal coverage, read [error_sums.csv](../heights/data/error_sums.csv).
In each area, use `within_2m_n` on the retained DSM's `own` support. Add the
donor's count on `own` minus its count on shared support (`C0_C2` or `F0_F2`).
Sum counts across areas before dividing by the same reference total. Selection
and scene priority differ in BUE03, where the original DSM has 46,128 more
shared passes for C and 24,622 more for F.

With the separate J-STARS v23 analysis scripts, put the two CSVs below
named `aoi_residuals.csv` and `author_diagnostics.csv` beside the scripts.
Copy the nine input files listed in the `FILES` mapping of `local_loss.py`
from this repository to that same directory. Run `python local_loss.py --out tables`
with assertions enabled. The root command `reproduce.py` covers the earlier
four-sensor release.

## Data dictionary

Image residuals and shifts use native target pixels. Codes 0, 1, 2 and 3
denote the original, SIFT scene, RoMa v2 scene and RoMa v2 local cameras.
The area choice uses 0 and 2. Signed residuals subtract the projected
correction from the original residual. Suffixes `_n` and `_pct` denote counts
and percentages. Blank cells denote checks that were outside the test design.

- [aoi_residuals.csv](aoi_residuals.csv) gives signed development medians
  recomputed from one SIFT and one RoMa v2 tie per shared image block, rounded
  to 0.001 px. Both ties had to project into the same area at all three
  reported heights. The two Marseille pairs (MRSA and MRSB) share a reference
  image and contribute to one fused DSM per configuration.
- [author_diagnostics.csv](author_diagnostics.csv) recomputes the BUE03
  development counts, signed medians and counts within 4 px. The historical
  label `withheld_ties` refers to development ties. These two CSVs can supply
  the corresponding numerical inputs for the J-STARS v23 analysis scripts.
- [central_windows.csv](central_windows.csv) counts all observed 1 m cells
  in the central 250 m crops of two 1 km DSMs per area. BUE03 also has an
  independent 250 m run for each camera. Its zero-field and constant-shift
  controls each matched their original processing path exactly. The crop
  counts are the ones used for the manuscript windows.
- [tile_selection.csv](tile_selection.csv) reports the median, 95th percentile
  and fraction above 1 px of within-block median absolute residuals. Of the
  widths within 0.02 px of the smallest selection median, choose the largest.
  The verification split is separate. The last seven values describe a
  reprojection check on `parent_n` sampled ties. They give sample size, valid
  intersection percentage, median RMS reduction, counts within 1 px for the
  scene and local models, percentage of blocks worsening by over 0.05 px, and
  change in the 90th percentile (local minus scene).
- [reserve_check.csv](reserve_check.csv) compares the same frozen 2,048 px
  field across two tie sources. Summaries use the median absolute residual
  within each block or one prespecified tie per block. `n_ties` counts all
  source ties. `n_blocks` is the denominator for the fraction above 1 px.
  The field was scored once on the reserve split. Earlier processing had
  recorded internal diagnostics for previous cameras on this split.
- [area_checks.csv](area_checks.csv) separates signed development and reserve
  medians (two ties per block) from absolute rectified row differences on
  fitting ties. For the latter, take the median across the two processing
  passes for each tie, then across ties.
- [field_check.csv](field_check.csv) gives the supported tile count, the
  number of target pixel centres using the scene shift, adjacent pairs crossing
  the fallback boundary and the peak stencil. The last four columns use px/px.
  Compute `hypot(peak_east_px - peak_centre_px, peak_south_px - peak_centre_px)`
  to verify the failed limit. The maximum over projected area envelopes is a
  diagnostic. The decision used all target pixels, including the margins.

Each target tile required four reference blocks and 24 ties. The estimator
used equal block weights and a Huber transition of 1 px. Bilinear interpolation
renormalized the weights of supported neighbours and used the scene shift
where their sum was at most 1e-9. This switch produced the large boundary step.

The aggregates support numerical checks. Reconstructing the camera field,
reassigning ties to areas, scanning the full image or rerunning dense matching
requires the original processing inputs. See the [data licence](../DATA_LICENSE.md).
