"""Reconstruct coverage, point density and the sensitivity of paired contrasts."""

import argparse
import csv
import math
import statistics
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITES = ("DJN", "SEL", "BUE", "MRS")
SOURCES = ("Base", "SIFT", "RoMa v2")
CONFIGS = ("A+B", "Outer", "A+B+Outer")
ARMS = tuple(m + k for m in "CF" for k in "012")


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def read(file):
    with (HERE / file).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def counts(row):
    return int(row["observed_cells"]), int(row["points"])


def passes(row, cutoff):
    return (min(float(row["q"]), float(row["p"])) >= cutoff
            and int(row["qualifying_ties"]) >= 24 and int(row["supporting_blocks"]) >= 4)


def verify_input(runs, decisions):
    key = {(r["aoi"], r["arm"], r["edge_m"], r["pairs"], r["series"]) for r in runs}
    require(len(key) == len(runs), "Duplicate run")
    require(Counter(r["series"] for r in runs) ==
            dict(primary=72, replay=6, extent=8, configuration=36), "Series counts")
    main = [r for r in runs if r["series"] == "primary"]
    require(Counter(r["status"] for r in main) ==
            dict(produced=64, skipped=6, empty=2), "Initial decisions")
    skipped = {(r["aoi"], r["arm"]) for r in main if r["status"] == "skipped"}
    replay = {(r["aoi"], r["arm"]) for r in runs if r["series"] == "replay"}
    require(skipped == replay, "Replay linkage")
    for r in runs:
        label = (r["series"], r["aoi"], r["arm"])
        denominator = int(r["requested_cells"])
        require(denominator == int(r["edge_m"]) ** 2, label)
        require(r["site"] in SITES and r["aoi"].startswith(r["site"]) and r["arm"] in ARMS, label)
        if r["status"] == "skipped":
            require(all(r[k] == "" for k in ("observed_cells", "points", "coverage_pct", "points_m2")), label)
            continue
        obs, points = counts(r)
        require(0 <= obs <= denominator and obs <= points, label)
        require(r["status"] == ("produced" if obs else "empty") and bool(obs) == bool(points), label)
        require(math.isclose(100 * obs / denominator, float(r["coverage_pct"])), label)
        require(math.isclose(points / denominator, float(r["points_m2"])), label)
    expected = {(r["pair"], s) for r in read("pairs.csv")
                if r["pair"] != "MRS Outer" for s in SOURCES[1:]}
    require(len(decisions) == 10 and {(r["pair"], r["source"]) for r in decisions} == expected,
            "Pair decisions")
    for r in decisions:
        require(passes(r, .6) == bool(int(r["accepted"])), r["pair"])
    for r in main:
        source = SOURCES[int(r["arm"][1])]
        accepted = all(passes(d, .6) for d in decisions
                       if d["site"] == r["site"] and d["source"] == source)
        require(accepted == (r["status"] != "skipped"), r["aoi"])


def paired_rows(runs, decisions, policy, cutoff=.6):
    # The replay supplies the measured count for each initially skipped condition.
    measured = {(r["aoi"], r["arm"]): counts(r) for r in runs
                if r["series"] in ("primary", "replay") and r["status"] != "skipped"}
    rejected = {(d["site"], d["source"]) for d in decisions if not passes(d, cutoff)}
    for aoi, arm in sorted(measured):
        if arm[1] != "0":
            continue
        row = dict(aoi=aoi, matcher=arm[0])
        for k, source in enumerate(SOURCES):
            value = measured[aoi, arm[0] + str(k)]
            if (aoi[:3], source) in rejected:
                if policy == "zero":
                    value = (0, 0)
                elif policy == "fallback":
                    value = measured[aoi, arm]
            row[f"cells{k}"], row[f"points{k}"] = value
        row["delta_pp"] = (row["cells2"] - row["cells1"]) / 10000
        row["delta_points_m2"] = (row["points2"] - row["points1"]) / 1000000
        yield row


def pool(rows, policy, region, matcher):
    chosen = [r for r in rows if (region == "All" or r["aoi"][:3] == region)
              and (matcher == "both" or r["matcher"] == matcher)]
    n = len(chosen)
    require(n > 0, (policy, region, matcher))
    out = dict(policy=policy, region=region, matcher=matcher, n=n)
    for k in range(3):
        cells = sum(r[f"cells{k}"] for r in chosen)
        points = sum(r[f"points{k}"] for r in chosen)
        out[f"coverage{k}_pct"] = cells / (10000 * n)
        out[f"density{k}_m2"] = points / (1000000 * n)
        out[f"points_per_occupied_cell{k}"] = points / cells if cells else ""
    out["mean_delta_pp"] = statistics.mean(r["delta_pp"] for r in chosen)
    out["median_delta_pp"] = statistics.median(r["delta_pp"] for r in chosen)
    out["n_positive"] = sum(r["delta_pp"] > 0 for r in chosen)
    return out


def sensitivity(runs, decisions):
    for pct in range(40, 81):
        row = dict(threshold_pct=pct)
        for source, label in zip(SOURCES[1:], ("sift", "roma")):
            row[label + "_pairs"] = sum(passes(d, pct / 100) for d in decisions if d["source"] == source)
        for policy in ("zero", "fallback", "replay"):
            values = list(paired_rows(runs, decisions, policy, pct / 100))
            row[policy + "_delta_pp"] = statistics.mean(r["delta_pp"] for r in values)
        yield row


def centre_ranges(runs):
    windows = read("extent.csv")
    require(len(windows) == 12, "Extent sample size")
    for aoi in ("SEL01", "MRS01"):
        for arm in ("C2", "F2"):
            sub = [r for r in windows if r["aoi"] == aoi and r["arm"] == arm]
            require({int(r["edge_m"]) for r in sub} == {500, 1000, 2000}, aoi)
            ratios = []
            for r in sub:
                window = next(x for x in runs if x["aoi"] == aoi and x["arm"] == arm
                              and x["edge_m"] == r["edge_m"] and x["series"] in ("extent", "primary"))
                c, p = counts(window)
                obs, pts = int(r["centre500_cells"]), int(r["centre500_points"])
                require(obs <= c and pts <= p and obs <= 250000, aoi)
                require(r["edge_m"] != "500" or (c, p) == (obs, pts), aoi)
                require(math.isclose(float(r["centre_obs_pct"]), obs / 2500), aoi)
                require(math.isclose(float(r["centre_points_m2"]), pts / 250000), aoi)
                ratios.append(obs / 2500)
            yield dict(aoi=aoi, arm=arm, range_pp=max(ratios) - min(ratios))


def marseille(runs):
    products = {(r["aoi"], r["arm"], r["pairs"]): r for r in runs
                if r["site"] == "MRS" and r["edge_m"] == "1000"}
    samples = read("marseille.csv")
    require(len(samples) == len(products) == 54, "Marseille configurations")
    merged = {}
    for s in samples:
        key = (s["aoi"], s["arm"], s["pairs"])
        r = products[key]
        require(int(s["own_n"]) == counts(r)[0] and int(s["common_n"]) <= int(s["own_n"]), key)
        require(int(s["reference_n"]) == int(r["requested_cells"]), key)
        merged[key] = dict(s, points=int(r["points"]))
    changes = read("fusion_changes.csv")
    require(len(changes) == 6, "Fusion change count")
    for r in changes:
        key = r["area"], r["arm"]
        retained = int(r["retained_n"])
        for pair, name in (("A+B", "lost"), ("A+B+Outer", "gained")):
            require(retained + int(r[name + "_n"]) == int(merged[key + (pair,)]["own_n"]), key)
    for arm in ARMS:
        for aoi in ("MRS01", "MRS02", "MRS03"):
            require(len({merged[aoi, arm, p]["common_n"] for p in CONFIGS}) == 1, (aoi, arm))
        for pair in CONFIGS:
            group = [merged[a, arm, pair] for a in ("MRS01", "MRS02", "MRS03")]
            ref = sum(int(r["reference_n"]) for r in group)
            points = sum(r["points"] for r in group)
            obs = sum(int(r["own_n"]) for r in group)
            out = dict(arm=arm, pairs=pair, observed_cells=obs, points=points,
                       coverage_pct=100 * obs / ref, points_m2=points / ref)
            for support in ("own", "common"):
                n = sum(int(r[support + "_n"]) for r in group)
                residual_sum = sum(int(r[support + "_n"]) * float(r[support + "_RMSE_m"]) ** 2 for r in group)
                out[support + "_n"] = n
                out[support + "_RMSE_m"] = math.sqrt(residual_sum / n)
            out["area_2m_pct"] = sum(float(r["area_2m_pct"]) * int(r["reference_n"]) for r in group) / ref
            yield out


def analyze():
    runs = read("runs.csv")
    decisions = read("decisions.csv")
    verify_input(runs, decisions)
    pairs, pooled = [], []
    for policy in ("zero", "fallback", "replay"):
        rows = list(paired_rows(runs, decisions, policy))
        require(len(rows) == 24, "Matched comparison count")
        pairs.extend(dict(policy=policy, **r) for r in rows)
        for region in SITES + ("All",):
            for matcher in ("C", "F", "both"):
                pooled.append(pool(rows, policy, region, matcher))
    thresholds = list(sensitivity(runs, decisions))
    extent = list(centre_ranges(runs))
    fusion = list(marseille(runs))
    overall = [r for r in pooled if r["region"] == "All" and r["matcher"] == "both"]
    require([round(r["mean_delta_pp"], 3) for r in overall] == [11.974, 10.608, .257], "Policy effects")
    require([round(overall[-1][f"coverage{k}_pct"], 2) for k in range(3)] ==
            [31.49, 53.79, 54.04], "Coverage")
    require(overall[-1]["n_positive"] == 16 and math.isclose(overall[-1]["median_delta_pp"], .0705),
            "Paired contrasts")
    require(round(thresholds[25]["zero_delta_pp"], 3) == .239, "65 percent cutoff")
    require(math.isclose(max(r["range_pp"] for r in extent), .028), "Extent range")
    require([r["observed_cells"] for r in fusion if r["arm"] in ("C2", "F2")] ==
            [1666828, 1584264, 1869679, 1538747, 1327813, 1721154], "Marseille cells")
    return {"contrasts": pairs, "summary": pooled, "thresholds": thresholds,
            "centre_ranges": extent, "marseille_pooled": fusion}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Directory for derived tables")
    args = parser.parse_args()
    tables = analyze()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for name, table in tables.items():
            write(args.out / (name + ".csv"), table)
    print("Validated 72 primary conditions, 8 extent checks, 6 replays and 36 additional configurations.")
    for row in tables["summary"]:
        if row["region"] == "All" and row["matcher"] == "both":
            print(f"{row['policy']:9}  RoMa v2 minus SIFT   {row['mean_delta_pp']:+.4f} pp")


if __name__ == "__main__":
    main()
