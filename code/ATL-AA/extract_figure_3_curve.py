"""Recover the displayed curve and confidence limits from the arXiv v1 Figure 3 PDF."""

import argparse
import csv
import hashlib
from pathlib import Path
from statistics import linear_regression

import pymupdf


ARCHIVE = Path(__file__).resolve().parents[2] / "results/ATL-AA/arxiv_v1"
FIGURE = ARCHIVE / "figures/ers_causal_no_title_main_paper.pdf"
FIGURE_SHA256 = "3c37869061314a2b55f71585e0fbe71d07a2d26e71cd395f45d28e34a46e517b"


def extract_rows():
    # The path selectors and tick labels below describe this specific vector graphic.
    if hashlib.sha256(FIGURE.read_bytes()).hexdigest() != FIGURE_SHA256:
        raise ValueError("Expected the archived arXiv v1 Figure 3 PDF.")
    with pymupdf.open(FIGURE) as document:
        paths = document[0].get_drawings()
    line, = (p["items"] for p in paths if p["type"] == "s"
             and p["width"] > 2 and len(p["items"]) > 10)
    ribbon, = (p["items"] for p in paths if p["type"] == "f" and len(p["items"]) > 10)
    curve = [line[0][1], *(segment[2] for segment in line)]
    bounds = {}
    for kind, start, end in ribbon:
        if kind != "l":
            raise ValueError("Unexpected confidence ribbon geometry.")
        for point in (start, end):
            bounds.setdefault(point.x, set()).add(point.y)

    ticks = [p["rect"] for p in paths if p["type"] == "s" and len(p["items"]) == 1
             and p["color"] and 0.19 < p["color"][0] < 0.21
             and p["rect"].width + p["rect"].height < 3]
    x_ticks = sorted(t.x0 for t in ticks if t.width == 0)
    y_ticks = sorted((t.y0 for t in ticks if t.height == 0), reverse=True)
    x_axis = linear_regression(x_ticks, [-2, -1, 0, 1, 2])
    y_axis = linear_regression(y_ticks, [3000, 3200, 3400, 3600])

    def grams(y):
        return y_axis.slope * y + y_axis.intercept

    rows = []
    for point in curve:
        z = x_axis.slope * point.x + x_axis.intercept
        estimate = grams(point.y)
        lower, upper = sorted(grams(y) for y in bounds[point.x])
        if not lower <= estimate <= upper:
            raise ValueError(f"Curve falls outside the ribbon at displayed Z = {z}.")
        rows.append([f"{z:.4f}", f"{estimate:.1f}", f"{lower:.1f}", f"{upper:.1f}"])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_csv", type=Path)
    args = parser.parse_args()
    rows = extract_rows()
    with args.output_csv.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["displayed_z", "birthweight_g", "lower95_g", "upper95_g"])
        writer.writerows(rows)
