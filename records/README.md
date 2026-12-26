# Reproducibility records for the satellite stereo comparison

These aggregate records cover five stereo pairs. In order, they are DJN (Daejeon), SEL (Seoul), BUE (San Fernando), MRSA and MRSB (Marseille). The Marseille pairs share the middle acquisition. The codes `sift` and `roma` denote SIFT and RoMa v2.

## Reproduce the tables

Use Python 3.10 or later with NumPy. From the root of the [public code repository](https://github.com/PRSG-Lab/roma-satellite-stereo), run the following commands with the records directory in place. Keep the default acceptance threshold of 0.60.

```sh
python geometry/replay.py --out results/geometry
python records/verify.py results/geometry
```

The first command recalculates the summaries from the public geometry data. The second reconstructs the archived rows in memory and checks every field at the printed precision.

| Record | Public replay output | Interpretation |
| --- | --- | --- |
| `withheld_agreement.csv` (Figure 5h) | `diagnostics.csv` | One withheld tie per source in each of 9,819 shared development blocks. In each column name the fitted correction comes first and the tie source second. Each percentage uses that pair's shared block count. |
| `fitting_blocks.csv` (Table S2) | `support.csv` | All retained RoMa v2 ties under the SIFT correction. Exclusive fitting blocks have no SIFT ties. Shared blocks have both sources. The count of blocks without a qualifying tie is reported separately from Q, the equally weighted mean of within-block qualifying fractions. |
| `paired_draws.csv` (Figure 6) | `budget_summary.csv` | Each count is out of 30 paired draws. Daejeon counts final acceptances and Seoul counts retained quadratic models. The last four columns give the median across draws of each draw's median absolute residual on the fixed development sample, including rejected fits. |

A tie qualifies when its absolute transverse residual is at most four native target pixels. The development comparison measures internal agreement. A shared block can contain ties on different features.

## Sampling

`seeds.csv` lists generator inputs. Bracketed lists are entropy sequences for NumPy's `Generator(PCG64(...))`. The pair index `p` is 0 through 4 in the order above. The paired draw index `r` runs from 1 to 30. For repeated intersections, `a` is the square number from 1 to 3 and `m` indexes C1, C2, F1, F2 from zero. C and F denote Census-SGM and FoundationStereo. The suffixes 1 and 2 denote SIFT and RoMa v2 adjustment.

For each 256 by 256 pixel reference block, `i` and `j` are its zero-based column and row. The first partition uses `(i + 3*j + 1729) % 5`, equivalent to adding 4. The reserved assessment blocks are excluded. For fitting blocks only, this Python function implements the second partition.

```python
def fitting_role(i, j):
    mask = (1 << 64) - 1
    z = ((i << 32) + j + 1729 + 0x9E3779B97F4A7C15) & mask
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
    k = (z ^ (z >> 31)) % 5
    return ("estimate", "estimate", "estimate", "select", "verify")[k]
```

For spatial model comparison, each subset keeps all ties up to its cap. Above the cap, the selected indices are sorted into original order. For the paired experiments, assign independent uniform ranks in original observation order within each source. Keep the lowest-ranked tie per shared development block. In shared fitting blocks use the smaller of the two available counts as the quota, taking one tie per block per round. The two sources share a random block order in each round. Prefixes of this sequence give nested samples of 500, 1,000, 2,500, 5,000 and 10,000 ties.

## Window and file checks

`window_counts.csv` compares match counts before and after the optional native-image review. The review required local sparse matches, which were withheld. The counts include overlapping windows and can count the same location more than once. `count_changes` counts windows whose two counts differ. Ready and empty refer to individual windows.

- `full_square` covers 72 runs on 1 km squares, including six diagnostic SIFT runs in Daejeon.
- `local_250m` covers 48 local controls and sample-size runs plus 40 imposed-offset runs.
- `outer_only` covers 18 separate runs using the earliest and latest Marseille images. These runs are outside the main comparison.

`equality.csv` compares the unperturbed local control (`All`) with a +75 pixel transverse target offset followed by refitting on fixed ties (`NormalP75`). In Marseille only pair A was perturbed. A value of 1 records identical file contents according to the archived checksums. DSM and point cloud comparisons are separate.

The public replay checks block allocation and recomputes the tables from archived summaries. Repeating the original tie selection and camera fitting requires the ordered observations, imagery and camera data. Independent checks of the window totals and file comparisons require the original processing logs and dense products. This folder contains aggregate results only.
