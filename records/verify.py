"""Reconstruct the three diagnostic tables from the public geometry replay."""
import argparse
import csv
from pathlib import Path

PAIRS = ("DJN", "SEL", "BUE", "MRSA", "MRSB")
METHODS = ("sift", "roma")


def tables(diagnostics, support, budget_summary):
    dev = {(r["pair"], r["model"], r["source"]): r for r in diagnostics}
    withheld = []
    for pair in PAIRS:
        n = int(dev[pair, "sift", "sift"]["ties"])
        line = dict(pair=pair, shared_blocks=n)
        for model in METHODS:
            for source in METHODS:
                data = dev[pair, model, source]
                if int(data["ties"]) != n:
                    raise ValueError("Development block counts disagree")
                k = int(data["within4"])
                key = model + "_fit_" + source + "_ties"
                line[key] = k
                line[key + "_pct"] = f"{100*k/n:.2f}"
        withheld.append(line)

    fit = {(r["pair"], r["domain"]): r for r in support
           if r["source"] == "roma" and r["model"] == "sift"}
    blocks = []
    for pair in PAIRS:
        for domain in ("exclusive", "shared"):
            data = fit[pair, domain]
            n = int(data["blocks"])
            empty = n - int(data["supported"])
            blocks.append(dict(pair=pair, sampling=domain, blocks=n,
                           ties_per_block=f"{int(data['ties'])/n:.1f}",
                           no_qualifying_tie=empty, no_qualifying_tie_pct=f"{100*empty/n:.1f}",
                           Q_pct=f"{100*float(data['Q']):.1f}"))

    draws = {(r["pair"], r["source"], int(r["budget"])): r for r in budget_summary}
    paired = []
    for size in (500, 1000, 2500, 5000, 10000):
        line = dict(ties_per_source=size)
        for pair, field in (("DJN", "passed"), ("SEL", "quadratic")):
            for source in METHODS:
                line[f"{pair}_{source}_{field}"] = int(draws[pair, source, size][field])
        for pair in ("DJN", "SEL"):
            for source in METHODS:
                x = float(draws[pair, source, size]["dev_med_p50"])
                line[f"{pair}_{source}_median_px"] = f"{x:.3f}"
        paired.append(line)
    return {"withheld_agreement.csv": withheld, "fitting_blocks.csv": blocks, "paired_draws.csv": paired}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path, help="Output folder of the default geometry replay")
    args = parser.parse_args()
    inputs = [read(args.replay / (name + ".csv"))
              for name in ("diagnostics", "support", "budget_summary")]
    for name, rows in tables(*inputs).items():
        expected = read(Path(__file__).with_name(name))
        actual = [{k: str(v) for k, v in row.items()} for row in rows]
        if actual != expected:
            raise SystemExit(f"Mismatch in {name}")
        print(f"{name} matched ({len(rows)} rows)")
