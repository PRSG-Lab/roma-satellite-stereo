"""Recompute optical shifts, terrain decisions, paired scores and control outcomes."""
import argparse
import csv
import gzip
import hashlib
from collections import defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
PAIRS = ("DJN", "SEL", "BUE", "MRSA", "MRSB")
METHODS = ("sift", "roma")
SIZES = (500, 1000, 2500, 5000, 10000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(name, keys=("pair", "source")):
    """Index records by pair and method, retaining the order in each stratum."""
    path = DATA / (name + ".csv")
    if not path.exists():
        path = path.with_suffix(".csv.gz")
    opener = gzip.open if path.suffix == ".gz" else open
    rows = defaultdict(list)
    with opener(path, "rt", encoding="ascii", newline="") as f:
        for row in csv.DictReader(f):
            rows[tuple(row[k] for k in keys)].append(row)
    return rows


def col(records, key, dtype=float):
    return np.array([r[key] for r in records], dtype=dtype)


def huber(blocks, scores, transition):
    """Solve the block-weighted clipped score over a verified local interval."""
    centre = np.median(col(blocks, "median_px"))
    radius = float(scores["radius"])
    a, r, n = (col(transition, k) for k in ("a", "r", "n"))
    require(int(scores["n_core"]) + int(scores["n_tail"]) + len(a)
            == int(scores["n_in"]), "Huber partition")
    require(np.all((a >= .9) & (a <= 1.000000001) & (n >= 1) & (n <= 32)), "Huber factors")
    intercept = float(scores["Ar"]) + float(scores["signed_A"])
    slope = float(scores["A2"])

    def score(x):
        return intercept - slope*x + np.sum((a/n)*np.clip(r - a*x, -1, 1))

    lo, hi = -radius, radius
    require(score(lo) > 0 and score(hi) < 0, "Huber root outside stored interval")
    for _ in range(45):
        x = (lo + hi)/2
        if score(x) > 0:
            lo = x
        else:
            hi = x
    return centre, centre + (lo + hi)/2


def terrain(blocks):
    """Estimate displacement along parallax from archived per-block medians."""
    y, rate = col(blocks, "offset_px"), col(blocks, "rate_px_m")
    require(len(y) >= 4 and col(blocks, "n").sum() >= 24 and np.all(rate > 0), "Terrain support")
    s = np.median(y)
    nmad = 1.4826*np.median(abs(y - s))
    guard = max(10*np.median(rate), 3*nmad/np.sqrt(len(y)))
    agreement = np.mean(abs(y - s) <= 30*rate)
    require(agreement >= .6, "Terrain agreement")
    return dict(proposed_px=s, guard_px=guard, agreement=agreement,
                applied_px=s if abs(s) > guard else 0.)


def accept(q, p, hits, blocks, cutoff=.6):
    return int(q >= cutoff and p >= cutoff and hits >= 24 and blocks >= 4)


def support(rows, pair, source, model, threshold):
    total = col(rows, source, int)
    hit = col(rows, source + "_" + model, int)
    other = col(rows, METHODS[1 - METHODS.index(source)], int)
    require(np.all((hit >= 0) & (hit <= total) & (total <= 32)), "Block support")
    for name, use in (("all", total > 0), ("shared", (total > 0) & (other > 0)),
                      ("exclusive", (total > 0) & (other == 0))):
        n, z = total[use], hit[use]
        q, p = np.mean(z/n), np.mean(z > 0)
        yield dict(pair=pair, source=source, model=model, domain=name,
                   ties=n.sum(), blocks=len(n), hits=z.sum(), supported=np.count_nonzero(z),
                   Q=q, P=p, passes_score_rule=accept(q, p, z.sum(), np.count_nonzero(z), threshold))


def dev(records, pair, source, model):
    r = abs(col(records, model))
    return dict(pair=pair, source=source, model=model, ties=len(r),
                median_px=np.median(r), p95_px=np.percentile(r, 95),
                within4=np.sum(r <= 4), fraction=np.mean(r <= 4))


def draw_order(counts, pair, expected):
    """Replay shared block allocation and verify each arm's nested sample design."""
    labels = (col(counts, "col", np.int64) << 32) + col(counts, "row", np.int64)
    counts = np.minimum(col(counts, "sift", int), col(counts, "roma", int))
    require(np.all(np.diff(labels) > 0), "Reference grid order")
    ordered = np.repeat(labels, counts)
    rank = np.arange(len(ordered)) - np.repeat(np.cumsum(counts)-counts, counts)
    for rep in range(1, 31):
        rng = np.random.Generator(np.random.PCG64([20261225, PAIRS.index(pair), rep, 3]))
        sample = ordered[np.lexsort((rng.random(len(ordered)), rank))]
        for size in SIZES:
            seq = np.sort(sample[:size]).astype("<i8")
            h = hashlib.sha256(seq.tobytes()).hexdigest()
            row, = expected[pair, str(rep), str(size)]
            _, n = np.unique(seq, return_counts=True)
            require(h == row["block_hash"] and len(n) == int(row["blocks"])
                    and n.max() == int(row["maximum"]), "Block allocation")


def approved(row, threshold):
    q = float(row["q"])
    hits = int(row["consensus_fit"])
    b = int(row["consensus_groups"])
    p = b/int(row["groups"])
    require(abs(p - float(row["p"])) < 1e-12, "Trial block score")
    require(accept(q, p, hits, b) == int(row["approved"]), "Archived trial decision")
    return accept(q, p, hits, b, threshold)


def field_and_search(out, draws):
    """Reconcile the Seoul selection subset and the fresh search-window results."""
    for (method,), records in read("seoul", ("source",)).items():
        selected = {r["rep"]: r for r in draws["SEL", method] if int(r["budget"]) == 10000}
        require(len(selected) == len(records) == 30, "Seoul repetitions")
        valid = np.minimum(col(records,"base_valid",int), col(records,"candidate_valid",int))
        minimum = (95*col(records,"selection",int) + 99)//100
        require(np.all(minimum == col(records,"required",int)), "Convergence rule")
        for row in records:
            original = selected[row["rep"]]
            require(original["field"] == row["field"] and
                    abs(float(original["dev_med"])-float(row["decision_med_px"])) < 1e-8,
                    "Seoul draw")
        out["selection"].append(dict(source=method, draws=len(records),
            below_minimum=np.sum(valid < minimum), quadratic=sum(r["field"] == "M4" for r in records),
            median_candidate_px=np.median(col(records,"candidate_med_px")),
            median_selected_px=np.median(col(records,"decision_med_px"))))
    for (pair, method), rows in read("search").items():
        control, = [x for x in rows if x["direction"] == "zero"]
        require(len(rows) == 5 and all(int(r["completed"]) == int(r["windows"]) == 32 for r in rows),
                "Search control")
        for r in rows:
            if r["direction"] == "zero":
                continue
            out["search_change"].append(dict(pair=pair, source=method, direction=r["direction"],
                error_px=int(r["error"]), fit_ratio=int(r["n_fit"])/int(control["n_fit"]),
                change_median_px=float(r["dev_med"])-float(control["dev_med"])))
    require(len(out["selection"]) == 2 and len(out["search_change"]) == 24, "Control counts")


def korean_strips(rows, pair):
    width = {"DJN":24264, "SEL":24060}[pair]
    left = 256*col(rows,"col",int)
    strip = np.floor(6*(left+np.minimum(width,left+256))/width).astype(int)
    exclusive = (col(rows,"roma",int)>0) & (col(rows,"sift",int)==0)
    valid = col(rows,"roma_sift",int)>0
    for number in range(12):
        mask = exclusive & (strip == number)
        yield dict(pair=pair, strip=number, roma_only=sum(mask), supported=sum(mask & valid),
                   unsupported=sum(mask & ~valid))


def run(threshold=.60):
    require(0 <= threshold <= 1, "Threshold must be a fraction from zero to one")
    grids = read("blocks", ("pair",))
    nominal, scores, medians, near, offsets, paired, draws, errors = (
        read(n) for n in ("models", "scores", "medians", "transition",
                          "terrain", "development", "budgets", "injections"))
    expected = read("draws", ("pair", "rep", "budget"))
    out = defaultdict(list)
    for pair in PAIRS:
        grid = grids[pair,]
        draw_order(grid, pair, expected)
        if pair in ("DJN", "SEL"):
            out["strips"].extend(korean_strips(grid, pair))
        require([x["block"] for x in paired[pair, "sift"]] ==
                [x["block"] for x in paired[pair, "roma"]], "Paired diagnostic blocks")
        for model in ("base", *METHODS):
            both = paired[pair, "sift"] + paired[pair, "roma"]
            out["diagnostics"].append(dev(both, pair, "pooled", model))
        for method in METHODS:
            key = pair, method
            obs, = nominal[key]
            coarse, shift = huber(medians[key], scores[key][0], near[key])
            t = terrain(offsets[key])
            delta = shift - float(obs["translation_px"])
            require(abs(delta) < 1e-6, f"Optical shift mismatch {pair} {method} {delta}")
            require(abs(t["applied_px"]-float(obs["along_px"])) < 1e-7, "Terrain displacement")
            out["shifts"].append(dict(pair=pair, source=method, coarse_px=coarse,
                                      transverse_px=shift, fit_delta_px=delta, **t))
            counts = col(grid, method, int)
            for k in range(1, 33):
                out["availability"].append(dict(pair=pair, source=method, min_ties=k,
                                                 blocks=np.sum(counts >= k), union=len(counts)))
            for model in METHODS:
                test = list(support(grid, pair, method, model, threshold))
                out["support"].extend(test)
                if model == method:
                    all_rows = test[0]
                    q, p = all_rows["Q"], all_rows["P"]
                    require(abs(q-float(obs["Q"])) < 1e-10 and abs(p-float(obs["P"])) < 1e-10,
                            "Agreement")
                    require(accept(q,p,all_rows["hits"],all_rows["supported"]) ==
                            int(obs["approved"]), "Nominal decision")
            for model in ("base", *METHODS):
                out["diagnostics"].append(dev(paired[key], pair, method, model))
            for size in SIZES:
                sample = [r for r in draws[key] if int(r["budget"]) == size]
                require(sorted(col(sample, "rep", int)) == list(range(1, 31)), "Draw identifiers")
                for row in sample:
                    ref, = expected[pair, row["rep"], str(size)]
                    require(row["groups"] == ref["blocks"] and int(row["n_fit"]) == size, "Budget")
                digest = dict(pair=pair, source=method, budget=size,
                              passed=sum(approved(r, threshold) for r in sample),
                              quadratic=sum(r["field"] == "M4" for r in sample))
                for field in ("q", "dev_med", "dev_p95", "delta_p95"):
                    for k, v in zip(("p05","p50","p95"),np.percentile(col(sample,field),[5,50,95])):
                        digest[field+"_"+k] = v
                out["budget_summary"].append(digest)
            for r in errors[key]:
                e = int(r["error"])
                along = r["direction"] == "parallax"
                on = along and abs(t["proposed_px"]-e) > t["guard_px"]
                predicted = t["proposed_px"] if on else (e if along else 0.)
                actual = float(r["delta_along"])
                require(on == (r["aster_state"] == "applied"), "Terrain branch")
                out["perturbations"].append(dict(pair=pair, source=method, direction=r["direction"],
                    error_px=e, predicted_activation=int(on), predicted_along_px=predicted,
                    measured_along_px=actual, discrepancy_px=actual-predicted,
                    transverse_px=float(r["delta_cross"]), passed=approved(r,threshold)))
    field_and_search(out, draws)
    p = out["perturbations"]
    require(len(p) == 96 and sum(x["predicted_activation"] for x in p) == 34, "Perturbations")
    require(max(abs(x["discrepancy_px"]) for x in p) < .0012, "Displacement response")
    if threshold == .6:
        require(sum(x["passed"] for x in out["budget_summary"]) == 1338, "Budget decisions")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Directory for recalculated CSV tables")
    parser.add_argument("--threshold", type=float, default=.60, help="Common Q and P cutoff")
    args = parser.parse_args()
    tables = run(args.threshold)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for name, rows in tables.items():
            with (args.out / (name+".csv")).open("w", encoding="ascii", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    print("Pair  Source  Shift (px)   Q (%)   P (%)   Decision")
    for row, shift in zip((r for r in tables["support"]
                           if r["model"] == r["source"] and r["domain"] == "all"), tables["shifts"]):
        print(f"{row['pair']:5} {row['source']:6} {shift['transverse_px']:10.5f} "
              f"{100*row['Q']:7.3f} {100*row['P']:7.3f}   {row['passes_score_rule']}")
    passed = sum(row["passed"] for row in tables["budget_summary"])
    print(f"Q and P >= {args.threshold:.3f}   {passed}/1500 budget fits passed")
    print("Verified 750 block allocations and 96 projection shifts.")


if __name__ == "__main__":
    main()
