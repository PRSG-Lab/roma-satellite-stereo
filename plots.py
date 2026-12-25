"""Export six vector charts from the published counts and diagnostic summaries."""

import argparse
import csv
import gzip
import statistics
from pathlib import Path
from xml.etree import ElementTree as ET

from experiments.analyze import analyze, paired_rows, read


ROOT = Path(__file__).resolve().parent
INK = "#16191b"
GRAY = "#556066"
LINE = "#ccd1d4"
LIGHT = "#f1f3f4"
WHITE = "#ffffff"
PAIRS = ["DJN", "SEL", "BUE", "MRSA", "MRSB"]
NAMES = ["Daejeon", "Seoul", "San Fernando", "Marseille A", "Marseille B"]
DENSE = {"C": "Census-SGM", "F": "FoundationStereo"}


def csv_rows(name):
    path = ROOT / name
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def fmt(value):
    return f"{value:+.3f}".replace("-", "−")


class Panel:
    """A fixed drawing grid with scalable type, marks and axis labels."""

    def __init__(self, title, note, height):
        self.root = ET.Element("svg", {
            "xmlns": "http://www.w3.org/2000/svg", "width": "1120", "height": str(height),
            "viewBox": f"0 0 1120 {height}", "role": "img", "aria-labelledby": "title desc"
        })
        ET.SubElement(self.root, "title", id="title").text = title
        ET.SubElement(self.root, "desc", id="desc").text = note
        self.rect(0, 0, 1120, height, WHITE)
        self.label(34, 43, title, 27, bold=True)
        self.label(34, 75, note, 17, colour=GRAY)
        self.line(34, 95, 1086, 95, INK, 1.5)

    def label(self, x, y, text, size=16, anchor="start", colour=INK, bold=False):
        attrs = {"x": str(x), "y": str(y), "font-size": str(size), "text-anchor": anchor,
                 "font-weight": "bold" if bold else "normal",
                 "font-family": "Arial, Helvetica, sans-serif", "fill": colour}
        ET.SubElement(self.root, "text", attrs).text = str(text)

    def rect(self, x, y, w, h, colour, border="none"):
        ET.SubElement(self.root, "rect", x=str(x), y=str(y), width=str(w), height=str(h),
                      fill=colour, stroke=border)

    def line(self, x, y, x2, y2, colour=LINE, width=1, dash="none"):
        ET.SubElement(self.root, "line", {"x1": str(x), "x2": str(x2), "y1": str(y),
                      "y2": str(y2), "stroke": colour, "stroke-width": str(width),
                      "stroke-dasharray": dash})

    def dot(self, x, y, filled=True, size=5):
        ET.SubElement(self.root, "circle", {"cx": str(x), "cy": str(y), "r": str(size),
                      "stroke": INK, "stroke-width": "1.7", "fill": INK if filled else WHITE})

    def footer(self, y, line):
        self.line(34, y, 1086, y)
        self.label(34, y + 27, line, 15, colour=GRAY)

    def save(self, path):
        ET.ElementTree(self.root).write(path, encoding="utf-8", xml_declaration=True)


def spatial_support():
    rows = csv_rows("geometry/data/blocks.csv.gz")
    fig = Panel("Spatial support for relative orientation",
                "Each bar spans the union of occupied 256 × 256 pixel fitting blocks in one pair.", 574)
    legend = [(40, "SIFT alone", WHITE), (244, "Shared", "#c7cdd0"), (427, "RoMa v2 alone", INK)]
    for x, title, colour in legend:
        fig.rect(x, 118, 20, 15, colour, INK)
        fig.label(x + 31, 132, title)
    fig.label(848, 132, "Occupied blocks", 16, "middle", bold=True)
    fig.label(1026, 132, "Change", 16, "middle", bold=True)
    for x, title in [(797, "SIFT"), (900, "RoMa v2"), (1026, "relative to SIFT")]:
        fig.label(x, 157, title, 15, "middle", GRAY)
    for i, (pair, label) in enumerate(zip(PAIRS, NAMES)):
        sub = [r for r in rows if r["pair"] == pair]
        sift = sum(int(r["sift"]) > 0 for r in sub)
        roma = sum(int(r["roma"]) > 0 for r in sub)
        shared = sift + roma - len(sub)
        y = 192 + i * 62
        fig.label(40, y + 6, label, 17, bold=True)
        x = 190
        for n, colour in [(sift - shared, WHITE), (shared, "#c7cdd0"), (roma - shared, INK)]:
            w = 518 * n / len(sub)
            fig.rect(x, y - 10, w, 20, colour)
            x += w
        fig.rect(190, y - 10, 518, 20, "none", INK)
        for xpos, value in [(797, f"{sift:,}"), (900, f"{roma:,}"),
                            (1026, f"{100 * (roma / sift - 1):+.1f}%")]:
            fig.label(xpos, y + 6, value, 18, "middle", bold=xpos == 1026)
    for tick in range(0, 101, 20):
        x = 190 + 518 * tick / 100
        fig.line(x, 465, x, 472, INK)
        fig.label(x, 493, str(tick) + "%", 15, "middle")
    fig.line(190, 465, 708, 465, INK)
    fig.footer(520, "A block enters a count when it contains at least one fitting tie. A shared block can contain different features in the two samples.")
    return fig


def coverage_contrasts(tables):
    rows = [r for r in tables["contrasts"] if r["policy"] == "replay"]
    fig = Panel("Change in observed area across twelve squares",
                "RoMa v2 minus SIFT in percentage points. Both adjustments entered dense matching in each comparison.", 744)
    for m, x in zip("CF", (169, 656)):
        fig.label(x + 158, 136, DENSE[m], 20, "middle", bold=True)
        scale = lambda v: x + 96 * (v + .5)
        for tick in (-.5, 0, .5, 1, 1.5, 2, 2.5):
            tx = scale(tick)
            fig.line(tx, 172, tx, 658, INK if tick == 0 else LINE, 1.5 if tick == 0 else 1)
            fig.label(tx, 162, str(tick).replace("-", "−"), 15, "middle", GRAY)
        for j, site in enumerate(PAIRS[:3] + ["MRS"]):
            for k in range(3):
                aoi = f"{site}0{k + 1}"
                value = next(r["delta_pp"] for r in rows if r["matcher"] == m and r["aoi"] == aoi)
                y = 192 + j * 126 + k * 35
                if m == "C":
                    fig.label(40, y + 6, aoi, 17, bold=True)
                if j and k == 0:
                    fig.line(x, y - 28, x + 414, y - 28)
                fig.line(scale(0), y, scale(value), y, INK, 2)
                fig.dot(scale(value), y, value > 0)
                fig.label(x + 412, y + 6, fmt(value), 17, "end")
    mean = statistics.mean(r["delta_pp"] for r in rows)
    med = statistics.median(r["delta_pp"] for r in rows)
    fig.footer(687, f"Filled circles indicate gains. Daejeon includes the six SIFT replays. Mean change {fmt(mean)} pp. Median change {med:+.4f} pp.")
    return fig


def sensitivity():
    decisions, runs = read("decisions.csv"), read("runs.csv")
    changes = sorted({min(float(r["q"]), float(r["p"])) * 100 for r in decisions
                      if .4 < min(float(r["q"]), float(r["p"])) < .8})
    bounds = [40] + changes + [80]
    fig = Panel("Sensitivity to the agreement threshold",
                "Mean change in coverage across 24 AOI–matcher combinations. The contrast is RoMa v2 minus SIFT.", 554)
    for j, (policy, title) in enumerate([("zero", "Zero after rejection"),
                                        ("fallback", "Base camera fallback"), ("replay", "All estimates applied")]):
        x0 = 77 + j * 349
        x = lambda v: x0 + (v - 40) * 7.2
        y = lambda v: 413 - v * 19
        fig.label(x(60), 136, title, 18, "middle", bold=True)
        for tick in (0, 3, 6, 9, 12):
            fig.line(x(40), y(tick), x(80), y(tick))
            fig.label(x(40) - 10, y(tick) + 5, str(tick), 15, "end", GRAY)
        for tick in (40, 50, 60, 70, 80):
            fig.label(x(tick), 440, str(tick), 15, "middle", bold=tick == 60)
        fig.line(x(60), y(13), x(60), y(0), GRAY, 1.5, "5 4")
        previous = None
        for lo, hi in zip(bounds, bounds[1:]):
            rows = paired_rows(runs, decisions, policy, (lo + hi) / 200)
            value = statistics.mean(r["delta_pp"] for r in rows)
            fig.line(x(lo), y(value), x(hi), y(value), INK, 2.5)
            if previous is not None and previous != value:
                fig.line(x(lo), y(value), x(lo), y(previous), INK, 2)
            if lo < 60 <= hi:
                fig.dot(x(60), y(value))
                fig.rect(x(60) - 48, y(value) - 30, 96, 19, WHITE)
                fig.label(x(60), y(value) - 15, fmt(value) + " pp", 16, "middle", bold=True)
            previous = value
    fig.label(568, 474, "Common threshold for Q and P (%)", 17, "middle")
    fig.footer(497, "Dots mark the 60% rule. The Daejeon decisions diverge above 53.152% through 60.819% (rounded). Camera estimates remain fixed.")
    return fig


def height_agreement():
    data = csv_rows("heights/data/tolerances.csv")
    fig = Panel("Area recovered within the airborne height tolerance",
                "Each percentage uses all valid airborne reference cells across the three squares in a city.", 592)
    for i, (site, city) in enumerate([("BUE", "San Fernando"), ("MRS", "Marseille")]):
        x0 = 38 + 543 * i
        fig.label(x0, 136, city, 22, bold=True)
        for j, tolerance in enumerate((100, 200)):
            r = next(a for a in data if a["site"] == site and int(a["tolerance_cm"]) == tolerance)
            x = x0 + 120 + j * 194
            fig.label(x + 83, 168, f"Within {tolerance // 100} m", 16, "middle", bold=True)
            for k, m in enumerate("CF"):
                y = 193 + 151 * k
                if j == 0:
                    fig.label(x0, y + 4, DENSE[m], 16, bold=True)
                fig.line(x + (29 if j == 0 else 0), y - 3, x + 169, y - 3)
                for h, name in enumerate(("Base", "SIFT", "RoMa v2")):
                    pct = 100 * int(r[m + str(h)]) / int(r["reference_n"])
                    cy = y + 29 + 33 * h
                    if j == 0:
                        fig.label(x0, cy + 5, name, 16)
                    fig.rect(x, cy - 7, 96, 14, LIGHT)
                    fig.rect(x, cy - 7, 96 * pct / 75, 14, ["#a4acb0", GRAY, INK][h])
                    fig.label(x + 169, cy + 5, f"{pct:.2f}%", 15, "end")
        fig.label(x0, 497, f"{int(r['reference_n']):,} valid reference cells", 15, colour=GRAY)
    fig.footer(536, "The bars share a scale from 0 to 75%. An observation qualifies when its absolute height error falls within the stated tolerance.")
    return fig


def budget():
    data = csv_rows("geometry/data/budgets.csv.gz")
    fig = Panel("Relative orientation at matched correspondence counts",
                "Each point summarises 30 paired draws. The two sources share the block allocation in every draw.", 750)
    for j, (filled, name) in enumerate([(False, "SIFT"), (True, "RoMa v2")]):
        fig.dot(44 + 121 * j, 126, filled)
        fig.label(60 + 121 * j, 132, name)
    fig.label(394, 132, "Accepted draws out of 30", 18, "middle", bold=True)
    fig.label(874, 132, "Median diagnostic residual (px)", 18, "middle", bold=True)
    sizes = [500, 1000, 2500, 5000, 10000]
    for j, start in enumerate([234, 698]):
        for i, (pair, name) in enumerate(zip(PAIRS, NAMES)):
            y = 165 + i * 93
            if j == 0:
                fig.label(40, y + 35, name, 17, bold=True)
            high = 30 if j == 0 else 1.6
            for value in (0, high / 2, high):
                ypos = y + 60 * (1 - value / high)
                fig.line(start - 18, ypos, start + 358, ypos)
                fig.label(start - 31, ypos + 5, f"{value:g}", 14, "end", GRAY)
            for m, source in enumerate(("sift", "roma")):
                prev = None
                for k, size in enumerate(sizes):
                    group = [r for r in data if r["pair"] == pair and r["source"] == source
                             and int(r["budget"]) == size]
                    if len(group) != 30:
                        raise ValueError((pair, source, size))
                    val = (sum(int(r["approved"]) for r in group) if j == 0
                           else statistics.median(float(r["dev_med"]) for r in group))
                    xpos, ypos = start + k * 85 + (5 if m else -5), y + 60 * (1 - val / high)
                    if prev:
                        fig.line(*prev, xpos, ypos, INK, 1.6, "none" if m else "4 4")
                    fig.dot(xpos, ypos, m == 1, 4.3)
                    prev = (xpos, ypos)
        for k, size in enumerate(sizes):
            fig.label(start + k * 85, 628, f"{size:,}", 15, "middle")
    fig.label(628, 663, "Fitting ties per draw", 17, "middle")
    fig.footer(689, "Horizontal offsets separate observations at the same budget. Residuals summarise the absolute transverse discrepancy on diagnostic ties.")
    return fig


def fusion(tables):
    rows = tables["marseille_pooled"]
    fig = Panel("Effect of the outer pair in Marseille",
                "RoMa v2 adjustment. Each estimate pools three 1 km squares. The earliest and latest images form the outer pair.", 570)
    stats = [("coverage_pct", "Coverage (%)", 70), ("points_m2", "Points per m²", 6),
             ("own_RMSE_m", "Own RMSE (m)", 4), ("common_RMSE_m", "Shared RMSE (m)", 4),
             ("area_2m_pct", "Within 2 m (%)", 60)]
    for j, (key, title, limit) in enumerate(stats):
        x = 213 + j * 180
        fig.label(x + 72, 137, title, 16, "middle", bold=True)
        for i, matcher in enumerate("CF"):
            cy = 174 + i * 164
            if j == 0:
                fig.label(36, cy, DENSE[matcher], 18, bold=True)
            fig.line(x, cy - 5, x + 145, cy - 5)
            for k, pairs in enumerate(("A+B", "Outer", "A+B+Outer")):
                y = cy + 29 + 37 * k
                value = next(r[key] for r in rows if r["arm"] == matcher + "2" and r["pairs"] == pairs)
                if j == 0:
                    fig.label(36, y + 5, pairs, 16)
                fig.rect(x, y - 7, 80, 14, LIGHT)
                fig.rect(x, y - 7, 80 * value / limit, 14, INK if k == 2 else GRAY)
                fig.label(x + 145, y + 5, f"{value:.2f}" if key.endswith("pct") else f"{value:.3f}", 16, "end")
        fig.label(x + 39, 490, f"0–{limit}", 14, "middle", GRAY)
    fig.footer(516, "Own RMSE uses each observed footprint. Shared RMSE uses the intersection of all three footprints for a given matcher.")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/plots"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    tables = analyze()
    plots = {"spatial_support": spatial_support(), "coverage_contrasts": coverage_contrasts(tables),
             "acceptance_sensitivity": sensitivity(), "height_agreement": height_agreement(),
             "correspondence_budget": budget(), "marseille_fusion": fusion(tables)}
    for stem, figure in plots.items():
        path = out / f"{stem}.svg"
        figure.save(path)
        print(path)


if __name__ == "__main__":
    main()
