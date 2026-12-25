"""Reconstruct height contrasts from aggregate observations and matched blocks."""
from __future__ import annotations

import argparse
import csv
from math import isclose, sqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
SITES = ("BUE", "MRS")
ARMS = ("C0", "C1", "C2", "F0", "F1", "F2")
PAIRS = ("C1_C2", "F1_F2", "C0_C2", "F0_F2", "C2_F2")
SEED = 20261223
REPS = 10_000


def read(name):
    with (DATA / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def index(name, *fields):
    rows = read(name)
    keys = {tuple(r[k] for k in fields): r for r in rows}
    require(len(rows) == len(keys), f"Duplicated key in {name}")
    return keys


def squares(site):
    return [f"{site}0{j}" for j in (1, 2, 3)]


def total(rows, key, cast=int):
    return sum(cast(r[key]) for r in rows)


def paired_changes():
    """Table 5. The denominator is the paired satellite footprint."""
    records = index("paired_changes", "area", "matcher")
    output = []
    for site in ("DJN", "SEL", *SITES):
        for matcher in "CF":
            parts = [records[a, matcher] for a in squares(site)]
            pooled = records[site, matcher]
            counts = {k: total(parts, k) for k in ("shared_n", "gained_n", "lost_n")}
            require(all(n == int(pooled[k]) for k, n in counts.items()), "Support mismatch")
            n = counts["shared_n"]
            s = total(parts, "sum_dz_m", float)
            ss = total(parts, "sum_sq_dz_m2", float)
            for v, k in [(s, "sum_dz_m"), (ss, "sum_sq_dz_m2")]:
                require(isclose(v, float(pooled[k]), abs_tol=1e-7), f"Inconsistent {k}")
            output.append(dict(site=site, matcher=matcher, **counts,
                               mean_dz_m=s/n, rms_dz_m=sqrt(ss/n),
                               median_dz_m=float(pooled["median_dz_m"]),
                               abs_p95_dz_m=float(pooled["abs_p95_dz_m"])))
    return output


def reference_scores():
    """Tables 6 and 7. Pool counts and error sums over the three squares."""
    sums = index("error_sums", "aoi", "support", "arm")
    quantiles = index("error_quantiles", "site", "support", "arm")
    scores = {}
    for key, q in quantiles.items():
        site, support, arm = key
        rows = [sums[a, support, arm] for a in squares(site)]
        n = total(rows, "n")
        den = total(rows, "reference_n")
        require(n == int(q["n"]) and 0 < n <= den, f"Invalid support {key}")
        n1, n2 = (total(rows, k) for k in ("within_1m_n", "within_2m_n"))
        require(0 <= n1 <= n2 <= n, f"Inconsistent threshold counts {key}")
        scores[key] = dict(site=site, support=support, arm=arm, reference_n=den, n=n,
                           bias_m=total(rows, "sum_m", float)/n,
                           mae_m=total(rows, "sum_abs_m", float)/n,
                           rmse_m=sqrt(total(rows, "sum_sq_m2", float)/n),
                           nmad_m=1.4826*float(q["mad_m"]),
                           median_m=float(q["median_m"]), p95_abs_m=float(q["p95_abs_m"]),
                           above_100m_n=total(rows, "above_100m_n"),
                           within_1m_n=n1, within_2m_n=n2,
                           a1_pct=100*n1/den, a2_pct=100*n2/den)

    contrasts = []
    for site in SITES:
        require(len({scores[site, "common", k]["n"] for k in ARMS}) == 1, "Six-way count")
        for pair in PAIRS:
            a, b = pair.split("_")
            x, y = (scores[site, pair, k] for k in (a, b))
            u, v = (scores[site, "own", k] for k in (a, b))
            den = u["reference_n"]
            require(x["n"] == y["n"] and x["n"] <= min(u["n"], v["n"]), "Pair count")
            require(den == v["reference_n"] == x["reference_n"] == y["reference_n"],
                    "Reference area mismatch")
            # Area change splits into change on shared cells and net gain on exclusive cells.
            shared = y["within_2m_n"] - x["within_2m_n"]
            change = v["within_2m_n"] - u["within_2m_n"]
            contrasts.append(dict(site=site, arm_a=a, arm_b=b,
                                  shared_n=x["n"], shared_pct=100*x["n"]/den,
                                  delta_coverage_pp=100*(v["n"]-u["n"])/den,
                                  delta_a1_pp=v["a1_pct"]-u["a1_pct"],
                                  delta_a2_pp=100*change/den,
                                  shared_a2_pp=100*shared/den,
                                  exclusive_a2_pp=100*(change-shared)/den,
                                  rmse_a_m=x["rmse_m"], rmse_b_m=y["rmse_m"],
                                  nmad_a_m=x["nmad_m"], nmad_b_m=y["nmad_m"]))
    return scores, contrasts


def alignment(rows, site, matcher):
    """Pool squared errors over three folds with a fixed support in each fold."""
    record = {}
    for phase in ("before", "after"):
        vals = [rows[a, matcher, phase] for a in squares(site)]
        n = total(vals, "n")
        if phase == "after":
            require(all(r["n"] == rows[r["aoi"], matcher, "before"]["n"] for r in vals),
                    "Fold counts changed with alignment")
        record["common_n"] = n
        s, r = (sqrt(total(vals, f"{k}_sq_m2", float)/n) for k in ("sift", "roma"))
        record[f"{phase}_sift_m"] = s
        record[f"{phase}_roma_m"] = r
        record[f"{phase}_mm"] = (r-s)*1000
    return record


def intervals(scores, repetitions=REPS, seed=SEED):
    """Table 8 and Figure 12. Draw the same blocks for all arms in each square."""
    rows = index("area_changes", "aoi", "block", "matcher")
    folds = index("alignment", "aoi", "matcher", "phase")
    require(len(rows) == 1200, "Expected 600 spatial blocks per matcher")
    stats, regions = [], []
    for site in SITES:
        gen = np.random.Generator(np.random.PCG64(seed))
        strata = []
        sim = np.zeros((repetitions, 5), dtype=np.int64)
        for aoi in squares(site):
            cols = []
            den = None
            for m in "CF":
                group = [rows[aoi, str(i), m] for i in range(100)]
                ref, base, sift, roma = np.array(
                    [[int(r[k]) for r in group]
                     for k in ("reference_n", "base_n", "sift_n", "roma_n")], dtype=np.int64)
                require(den is None or np.array_equal(ref, den), "Block denominator mismatch")
                require(np.all((ref >= 0) & (ref <= 10000)), "Invalid block area")
                den = ref
                for run in (base, sift, roma):
                    require(np.all((run >= 0) & (run <= ref)), "Invalid block count")
                cols.extend([roma-base, roma-sift])
                regions.append(dict(aoi=aoi, matcher=m, reference_n=int(ref.sum()),
                                    delta_base_pp=100*(roma-base).sum()/ref.sum(),
                                    delta_sift_pp=100*(roma-sift).sum()/ref.sum(),
                                    gain_blocks_vs_base=int((roma > base).sum()),
                                    loss_blocks_vs_base=int((roma < base).sum())))
            cols.append(den)
            strata.append(np.column_stack(cols))
        blocks = np.stack(strata)
        obs = blocks.sum(axis=(0, 1))
        # Draw order follows replicate, square, then block within square.
        for start in range(0, repetitions, 100):
            batch = min(100, repetitions-start)
            ix = gen.integers(0, 100, size=(batch, 3, 100), dtype=np.int64)
            sim[start:start+batch] = blocks[np.arange(3)[None, :, None], ix].sum(axis=(1, 2))
        require(np.all(sim[:, 4] > 0), "A replicate has zero reference cells")
        for j, m in enumerate("CF"):
            row = dict(site=site, matcher=m)
            for suffix, name in enumerate(("base", "sift")):
                k = 2*j + suffix
                point = 100*obs[k]/obs[4]
                old = scores[site, "own", m+str(suffix)]
                new = scores[site, "own", m+"2"]
                require(obs[4] == old["reference_n"] and
                        obs[k] == new["within_2m_n"] - old["within_2m_n"],
                        "Block sums differ from error counts")
                lo, hi = np.percentile(100*sim[:, k]/sim[:, 4], [2.5, 97.5], method="linear")
                row.update({name+"_pp":point, name+"_lo":lo, name+"_hi":hi})
            row.update(alignment(folds, site, m))
            stats.append(row)
    return stats, regions


def tolerance_curves(scores):
    """Figure 11. Recover the percentage of eligible reference cells at 501 tolerances."""
    rows = index("tolerances", "site", "tolerance_cm")
    output = []
    for site in SITES:
        last = {k: 0 for k in ARMS}
        for t in range(501):
            row = rows[site, str(t)]
            den = int(row["reference_n"])
            record = dict(site=site, tolerance_m=t/100)
            for k in ARMS:
                score = scores[site, "own", k]
                n = int(row[k])
                require(den == score["reference_n"] and last[k] <= n <= score["n"],
                        "Invalid cumulative counts")
                if t in (100, 200):
                    require(n == score[f"within_{t//100}m_n"], "Threshold count mismatch")
                record[k+"_pct"] = 100*n/den
                last[k] = n
            record["C2_minus_F2_pp"] = record["C2_pct"] - record["F2_pct"]
            output.append(record)
    return output


def relief_scores(scores):
    """Weight local contrasts by valid reference area within each relief class."""
    rows = index("relief", "aoi", "relief", "arm")
    output = []
    for site in SITES:
        for arm in ("C2", "F2"):
            group = [r for r in rows.values() if r["aoi"].startswith(site) and r["arm"] == arm]
            for key in ("reference_n", "within_2m_n"):
                require(total(group, key) == scores[site, "own", arm][key], "Relief total")
        for loc in squares(site) + [site]:
            for band in ("range_lt3", "range_ge3"):
                units = [loc] if loc != site else squares(site)
                stats = {}
                for arm in ("C2", "F2"):
                    group = [rows[a, band, arm] for a in units]
                    den = total(group, "reference_n")
                    stats[arm] = 100*total(group, "within_2m_n")/den
                output.append(dict(area=loc, relief=band, reference_n=den, C2_pct=stats["C2"],
                                   F2_pct=stats["F2"], C2_minus_F2_pp=stats["C2"]-stats["F2"]))
    return output


def compute(repetitions=REPS, seed=SEED):
    pairs = paired_changes()
    scores, comparisons = reference_scores()
    intervals_95, regions = intervals(scores, repetitions, seed)
    return {
        "table05_paired_changes": pairs,
        "table06_errors": [v for (_, support, _), v in scores.items() if support in ("own", "common")],
        "table07_intersections": comparisons,
        "table08_uncertainty": intervals_95,
        "figure11_tolerance": tolerance_curves(scores),
        "figure12_area": regions,
        "local_relief": relief_scores(scores),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", "--out", type=Path, help="Destination for seven CSV files")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--repetitions", type=int, default=REPS)
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("--repetitions must be positive")
    tables = compute(args.repetitions, args.seed)
    print(f"{args.repetitions:,} paired block resamples, seed {args.seed}")
    for r in tables["table08_uncertainty"]:
        print(f"{r['site']} {r['matcher']}  A(2) change vs SIFT  {r['sift_pp']:+.3f} pp "
              f"[{r['sift_lo']:+.3f}, {r['sift_hi']:+.3f}]")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        for name, rows in tables.items():
            with (args.output / (name+".csv")).open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            print(f"{name}.csv  {len(rows)} rows")


if __name__ == "__main__":
    main()
