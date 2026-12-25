"""Assemble Tables 1–9 and check the numerical entries at manuscript precision."""
import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
KEYS = {
    1: ("pair",), 2: ("aoi",), 3: ("pair", "source"), 4: ("site", "matcher"),
    5: ("site",), 6: ("site", "arm"), 7: ("site", "arm_a", "arm_b"),
    8: ("site", "matcher"), 9: ("arm", "pairs"),
}
SITES = ("DJN", "SEL", "BUE", "MRS")
ARMS = ("C0", "C1", "C2", "F0", "F1", "F2")


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def pick(row, keys):
    return {k: row[k] for k in keys.split()}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table1():
    for row in read(HERE / "experiments/pairs.csv"):
        days = row["ref_date"] != row["target_date"]
        yield dict(**pick(row, "pair sensor ref_date target_date"),
                   gap=float(row["acquisition_gap_s"])/(86400 if days else 1),
                   gap_unit="d" if days else "s",
                   **pick(row, "ref_view_deg target_view_deg convergence_deg base_to_height"))


def table2():
    rows = read(HERE / "heights/data/error_sums.csv")
    for aoi in sorted({r["aoi"] for r in rows}):
        common = [r for r in rows if r["aoi"] == aoi and r["support"] == "common"]
        counts = {(int(r["reference_n"]), int(r["n"])) for r in common}
        require(len(counts) == 1 and {r["arm"] for r in common} == set(ARMS), aoi)
        ref, n = counts.pop()
        yield dict(aoi=aoi, reference_n=ref, common_n=n, common_pct=100*n/ref)


def table3(folder):
    diagnostics = {(r["pair"], r["model"]): r for r in read(folder / "diagnostics.csv")
                   if r["source"] == "pooled"}
    support = {(r["pair"], r["source"]): r for r in read(folder / "support.csv")
               if r["domain"] == "all" and r["model"] == r["source"]}
    shifts = {(r["pair"], r["source"]): r for r in read(folder / "shifts.csv")}
    models = {(r["pair"], r["source"]): r for r in read(HERE / "geometry/data/models.csv")}
    for direction in read(HERE / "tables/directions.csv"):
        pair = direction["pair"]
        c, r = float(direction["column_component"]), float(direction["row_component"])
        require(math.isclose(math.hypot(c, r), 1, abs_tol=1e-10), pair)
        for src, label in [("sift", "SIFT"), ("roma", "RoMa v2")]:
            row = support[pair, src]
            shift = shifts[pair, src]
            model = models[pair, src]
            along = float(shift["applied_px"])
            normal = float(model["centre_normal_px"])
            if model["field"] == "M0":
                normal = float(shift["transverse_px"])
            yield dict(pair=pair.replace("MRS", "MRS "), source=label,
                       ties=row["ties"], blocks=row["blocks"],
                       Q_pct=100*float(row["Q"]), P_pct=100*float(row["P"]),
                       column_px=normal*c-along*r, row_px=normal*r+along*c,
                       **pick(diagnostics[pair, src], "median_px p95_px"))


def table4(folder):
    rows = read(folder / "summary.csv")
    for row in rows:
        if row["policy"] == "replay" and row["matcher"] in ("C", "F"):
            x, y, z = (float(row[f"coverage{i}_pct"]) for i in range(3))
            yield dict(site=row["region"], matcher=row["matcher"],
                       coverage0_pct=x, coverage1_pct=y, coverage2_pct=z,
                       delta20_pp=z-x, delta21_pp=z-y,
                       **pick(row, "density0_m2 density1_m2 density2_m2"))


def table5(folder):
    data = {(r["site"], r["matcher"]): r for r in read(folder / "table05_paired_changes.csv")}
    for site in SITES:
        row = dict(site=site)
        for m in "CF":
            for k in ("shared_n", "median_dz_m", "abs_p95_dz_m"):
                row[m+"_"+k] = data[site, m][k]
        yield row


def table6(folder):
    scores = {(r["site"], r["arm"], r["support"]): r
              for r in read(folder / "table06_errors.csv")}
    for site in ("BUE", "MRS"):
        for arm in ARMS:
            row = dict(site=site, arm=arm)
            for name, keys in (("common", "bias_m mae_m rmse_m nmad_m p95_abs_m"),
                               ("own", "n mae_m rmse_m")):
                vals = scores[site, arm, name]
                row.update({name+"_"+k: vals[k] for k in keys.split()})
            row.update(pick(scores[site, arm, "own"], "a1_pct a2_pct"))
            yield row


def assemble(results):
    g, e, h = (results / s for s in ("geometry", "experiments", "heights"))
    return {
        1: list(table1()), 2: list(table2()), 3: list(table3(g)),
        4: list(table4(e)), 5: list(table5(h)), 6: list(table6(h)),
        7: [pick(z, "site arm_a arm_b shared_n shared_pct delta_coverage_pp delta_a1_pp "
                    "rmse_a_m rmse_b_m nmad_a_m nmad_b_m")
            for z in read(h / "table07_intersections.csv")],
        8: [pick(z, "site matcher base_pp base_lo base_hi sift_pp sift_lo sift_hi "
                    "common_n before_mm after_mm")
            for z in read(h / "table08_uncertainty.csv")],
        9: [pick(z, "arm pairs observed_cells coverage_pct points_m2 own_RMSE_m "
                    "common_RMSE_m area_2m_pct")
            for z in read(e / "marseille_pooled.csv") if z["arm"] in ("C2", "F2")],
    }


def verify(tables):
    """Compare raw estimates against the interval implied by each printed value."""
    targets = read(HERE / "tables/targets.csv")
    expected = {(int(t["table"]), t["row_key"], t["field"]): t["printed"] for t in targets}
    require(len(expected) == len(targets) == 504, "Expected 504 public entries")
    report = []
    for number, rows in tables.items():
        count = 0
        for row in rows:
            label = "|".join(row[k] for k in KEYS[number])
            for field, value in row.items():
                if field in KEYS[number] or field in ("sensor", "ref_date", "target_date", "gap_unit"):
                    continue
                key = (number, label, field)
                require(key in expected, f"Unexpected entry {key}")
                token = expected.pop(key)
                x = float(value)
                if token.startswith("<"):
                    ok = 0 < x < float(token[1:])
                elif "." in token:
                    places = len(token.split(".")[1])
                    ok = abs(x-float(token)) <= 0.5*10**(-places) + 1e-10
                else:
                    ok = x == int(token)
                require(ok, f"Discrepancy {key}, computed {x}, expected {token}")
                count += 1
        report.append(dict(table=number, rows=len(rows), verified_entries=count))
    require(not expected, f"Missing entries {list(expected)[:3]}")
    return report


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"),
                        help="Parent directory of experiments, geometry and heights outputs")
    args = parser.parse_args()
    tables = assemble(args.results)
    report = verify(tables)
    destination = args.results / "tables"
    destination.mkdir(parents=True, exist_ok=True)
    for number, rows in tables.items():
        write(destination / f"table{number:02d}.csv", rows)
    write(destination / "verification.csv", report)
    print(f"Verified 504 public numerical entries across nine tables in {destination}.")
    print("Table 2 reports sample sizes and fractions. Source elevation percentiles are withheld.")


if __name__ == "__main__":
    main()
