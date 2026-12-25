# Relative orientation and spatial support

The analysis covers five stereo pairs. DJN denotes Daejeon, SEL Seoul and BUE San Fernando. MRSA and MRSB share a reference image in Marseille. The codes `sift` and `roma` identify the source of image correspondences, SIFT and RoMa v2, respectively.

## Reproduction

From the repository root, run the following commands with Python 3.10 or later and NumPy.

```sh
python geometry/replay.py
python geometry/replay.py --out results/geometry
python geometry/replay.py --threshold 0.65 --out results/geometry65
```

The first command validates the archived experiment. The second writes the numerical results. The third applies a common acceptance threshold of 65% to the archived estimates. The 4 px tolerance for individual ties stays fixed. A threshold change alters the decisions in the output tables. All estimated displacements and dense products retain their original values.

The analysis recovers the transverse translation and the terrain displacement, scores both corrections on both correspondence samples, reconstructs the block allocations and evaluates the perturbation response. The archived records supply the camera transfer, spatial field selection, sampled model estimates and diagnostic residuals. The release omits original imagery, camera coefficients, individual tie locations and terrestrial coordinates.

## Transverse translation

Each reference block covers 256 by 256 pixels. Each retained tie has an initial signed transverse discrepancy y in target pixels and a projection factor a between the local and reference normals. The initial translation m is the median of the block medians of y/a. The refinement uses ties with |r| ≤ 4 px, where r = y − a m. A block with n such ties contributes a weight of 1/n per tie. The Huber transition is 1 px. The estimated increment d solves

    sum [(a/n) clip(r − a d, −1, 1)] = 0.

The published summaries preserve this equation over a bracket [−R, R]. For |r| ≤ 1 − aR the contribution is linear in d. For |r| ≥ 1 + aR it is constant. All remaining terms enter the score individually. The script brackets the root, evaluates the score by bisection and compares m + d with the archived iteratively reweighted estimate. The brackets reflect the range of the stored scores. The original estimation used the full sample. The acceptance tolerance for numerical agreement is 0.000001 px.

For translation models (M0), the final fit used all fitting blocks. In Seoul (M4), the translation used the training subset of the fitting blocks. The spatial correction included a quadratic component. Agreement scores for both models use the complete fitting sample.

## Terrain displacement

Each eligible block supplied the median target offset along parallax and the median displacement per metre from the terrain projection. Their medians across blocks give the proposal s and rate g. With B eligible blocks, the threshold is the larger of 10 m × g and 3 × NMAD / √B. NMAD equals 1.4826 times the median absolute deviation of the block offsets. At least 24 eligible observations in four blocks and 60% block agreement are required. A block agrees when its offset lies within 30 m times its own rate of s. The applied displacement equals s when |s| exceeds the threshold and zero otherwise.

## Spatial support and diagnostics

For each occupied block, the fraction of ties within 4 px receives equal weight in the mean Q. P is the fraction of occupied blocks with at least one such tie. The original acceptance rule required Q and P of at least 0.60, at least 24 qualifying ties and at least four supporting blocks. The script reports scores for each source under both corrections. Scores on shared and exclusive subsets describe the spatial distribution of support. The original decision used the complete fitting sample with its corresponding correction.

Each shared development block supplied one tie per method. The two methods sampled distinct features within the same blocks. These observations measure internal geometric agreement. Independent ground control would be required to measure absolute accuracy.

## Matched samples and offsets

For each block occupied by both methods the available quota equals the smaller of the two counts. A random order within each sampling round gives nested budgets of 500, 1,000, 2,500, 5,000 and 10,000 ties. NumPy PCG64 takes the entropy sequence [20261225, pair index, repetition, 3]. The pair index starts at zero in the order above. Repetitions run from 1 through 30. The program regenerates the block labels of every paired sample and compares their digests with the archive. Individual tie identities and field optimizations remain upstream of the released data. The budget tables report across-draw percentiles.

The 96 direct perturbations combine three target images, two correspondence sources, two axes and eight signed offsets. The transverse translation is fitted again in the archived trials. For a parallax offset e and fixed terrain support the expected remaining displacement equals e when |s − e| falls within the threshold and s otherwise. The script compares this prediction against the measured displacement and each terrain decision. A separate search experiment moved the target windows by 75 px in each direction and acquired fresh ties in 16 reference cores.

## Data dictionary

The input tables use comma-separated values with a header. Files ending in `.gz` use gzip compression. Quantities in image space use native pixels. Fractions range from 0 to 1. Binary flags use 1 for true and 0 for false. Each record relates to a stereo pair and, where applicable, a correspondence source.

| File stem | Row definition and fields |
|---|---|
| `blocks` | Union of occupied fitting blocks. Zero-based column and row indices increase to the right and down. The two method columns count ties. Fields such as `roma_sift` count RoMa v2 ties within 4 px under the SIFT correction. |
| `models` | Original field class, optical translation, along-parallax displacement, transverse displacement at the target centre, Q, P and approval for each method. |
| `medians` | One median y/a per block used in translation estimation. Rows are sorted by value. |
| `scores` | Radius R, counts in the full retained sample, linear core and constant tails. Ar and A2 sum a r/n and a²/n over the core. signed_A sums a sign(r)/n over the tails. |
| `transition` | Projection factor a, residual r and block support n for each remaining score term. |
| `terrain` | Eligible block counts n, median relative offsets in pixels and median rates in pixels per metre. The records are ordered by offset. |
| `development` | Anonymous paired block key and signed transverse residuals for the base, SIFT and RoMa v2 camera solutions. The key is local to this table and pair. |
| `draws` | Paired allocation by repetition and budget. The digest covers sorted signed little-endian 64-bit labels, with the column in the upper 32 bits and row in the lower 32 bits. The maximum is the largest sampled block count. |
| `budgets` | Per-draw model and fit summaries. n_fit and groups count ties and occupied blocks. consensus_fit and consensus_groups count supported ties and blocks. dev_med and dev_p95 describe absolute diagnostic residuals. dev_sift_med and dev_roma_med refer to each source. delta_med and delta_p95 describe displacement magnitudes relative to the unrestricted estimate. delta_cross and delta_along are signed median components. |
| `injections` | Same score and displacement fields as budgets. direction and error specify the axis and signed offset. The aster fields record the decision, eligible count, proposed displacement and threshold. |
| `seoul` | Seoul draws at 10,000 ties. Seed, candidate and selected diagnostic residuals, selection sample size, valid counts for each candidate, minimum valid count and verification indicator. |
| `search` | Zero-offset controls and shifted searches. Counts cover raw candidates, supported observations, retained ties, occupied blocks, windows, completed windows and moved windows. Q and the approval flag refer to the new estimate. |

## Numerical checks

The original 60% rule accepted nine of the ten unrestricted proposals and 1,338 of the 1,500 matched-budget estimates. All 750 paired block allocations are checked. The analysis compares 48 parallax and 48 transverse perturbations with their recorded outcomes. The terrain threshold activated in 34 parallax cases. In the 10,000-tie Seoul draws, SIFT retained the quadratic field three times and RoMa v2 retained it 30 times.

