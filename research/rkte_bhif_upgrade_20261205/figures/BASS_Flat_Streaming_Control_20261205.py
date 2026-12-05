#!/usr/bin/env python3
"""Plot recorded BASS flat-streaming controls; no model calculation is rerun.

Usage:
  python BASS_Flat_Streaming_Control_20261205.py
  python BASS_Flat_Streaming_Control_20261205.py --source FINAL_FLAT_BENCHMARK.log

Requires Python 3 and matplotlib. All scientific values come from the supplied
log, whose byte identity is checked. CSV preserves the recorded numeric strings.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, LogFormatterMathtext, MultipleLocator


STEM = "BASS_Flat_Streaming_Control_20261205"
SOURCE_SHA256 = "b8ef45d94a3b4ce1009674107a8225f00a0207aeac741c90da023be59526ae05"
FIELDS = [
    "s", "m", "l0", "L", "x", "projected_l2", "tail_l2", "whole_l2",
    "finite_norm", "projected_bound_estimate", "tail_bound_estimate",
    "whole_bound_estimate", "evaluation",
]
BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#009E73"
PURPLE = "#A75B94"
GREY = "#69717A"
INK = "#17212B"


def load_log(path: Path) -> tuple[bytes, list[dict[str, str]], list[str]]:
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != SOURCE_SHA256:
        raise ValueError(f"Source identity changed: {digest}; expected {SOURCE_SHA256}")
    lines = raw.decode("utf-8").splitlines()
    comments = [line for line in lines if line.startswith("#")]
    reader = csv.DictReader(line for line in lines if line and not line.startswith("#"))
    if reader.fieldnames != FIELDS:
        raise ValueError("Unexpected benchmark columns")
    rows = list(reader)
    if len(rows) != 8:
        raise ValueError("Expected the eight recorded benchmark rows")
    for row in rows:
        if row["evaluation"] not in {"SeriesEstimate", "UnitaryFallback"}:
            raise ValueError("Unexpected evaluation classification")
        if any(not math.isfinite(float(row[key])) for key in FIELDS[:-1]):
            raise ValueError("Nonfinite recorded value")
    return raw, rows, comments


def select(rows: list[dict[str, str]], x: float) -> list[dict[str, str]]:
    return sorted(
        [r for r in rows if (r["s"], r["m"], r["l0"]) == ("2", "2", "2") and float(r["x"]) == x],
        key=lambda r: int(r["L"]),
    )


def figure(rows: list[dict[str, str]], out: Path) -> None:
    ten = select(rows, 10.0)
    fourteen = select(rows, 14.0)
    if [int(r["L"]) for r in ten] != [6, 14, 20, 28, 40] or len(fourteen) != 1:
        raise ValueError("Recorded panel selections changed")
    coarse = fourteen[0]
    if coarse["L"] != "6":
        raise ValueError("Panel (b) requires L=6")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "mathtext.fontset": "stix",
        "axes.labelsize": 10.5,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#66717B",
        "axes.linewidth": 0.7,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
    })
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.2, 6.9), gridspec_kw={"width_ratios": [1.13, 1.0]}
    )
    fig.subplots_adjust(left=0.085, right=0.975, bottom=0.305, top=0.785, wspace=0.33)
    fig.suptitle("Flat streaming: truncation error and norm conservation", x=0.53, y=0.965,
                 fontsize=15, fontweight="bold")
    fig.text(0.53, 0.912,
             r"BASS native SHT characteristic control  |  $s=m=\ell_0=2$, $\|f_0\|_2=1$",
             ha="center", fontsize=11, color="#43505B")

    ranks = [int(r["L"]) for r in ten]
    observed = [float(r["projected_l2"]) for r in ten]
    series = [r for r in ten if r["evaluation"] == "SeriesEstimate"]
    fallback = [r for r in ten if r["evaluation"] == "UnitaryFallback"]
    left.set_yscale("log")
    left.plot(ranks, observed, "o-", color=BLUE, lw=1.7, ms=5.7, zorder=3,
              label=r"Measured projected $L^2$ error")
    left.plot([int(r["L"]) for r in series],
              [float(r["projected_bound_estimate"]) for r in series],
              "s--", color=ORANGE, lw=1.45, ms=5.1, zorder=3,
              label="Operator bound: f64 series estimate")
    left.scatter([int(r["L"]) for r in fallback],
                 [float(r["projected_bound_estimate"]) for r in fallback],
                 marker="^", s=57, facecolors="white", edgecolors=GREY,
                 linewidths=1.4, zorder=4, label="Unitary fallback bound (2)")
    left.set(xlim=(3.5, 42.5), ylim=(3e-18, 8), xlabel=r"Retained angular rank $L$",
             ylabel=r"Projected $L^2$ state error / bound")
    left.set_title(r"(a) Angular refinement at $x=10$", loc="left", pad=12)
    left.set_xticks(ranks)
    left.yaxis.set_major_locator(FixedLocator([1e0, 1e-4, 1e-8, 1e-12, 1e-16]))
    left.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    left.minorticks_off()
    left.grid(axis="y", color="#DCE2E7", lw=0.65)
    handles, labels = left.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.53, 0.875),
               ncol=3, frameon=False, fontsize=9.15, handlelength=2.2,
               columnspacing=2.0, borderaxespad=0.0)
    floor = ten[-1]
    left.annotate(
        r"$L=40$: numerical-floor regime" + "\n"
        + r"$1.41\!\times\!10^{-14}>2.10\!\times\!10^{-17}$",
        xy=(40, float(floor["projected_l2"])), xycoords="data",
        xytext=(0.07, 0.13), textcoords="axes fraction", fontsize=9.0,
        ha="left", va="bottom", color=INK,
        bbox={"boxstyle": "round,pad=0.45", "fc": "white", "ec": "#B7C4CE", "lw": 0.8},
        arrowprops={"arrowstyle": "->", "color": "#53626F", "lw": 0.9,
                    "connectionstyle": "arc3,rad=-0.08"},
        zorder=5,
    )

    categories = ["Finite\nnorm", "Projected\nerror", "Continuum\ntail", "Whole-state\nerror"]
    values = [float(coarse[k]) for k in ["finite_norm", "projected_l2", "tail_l2", "whole_l2"]]
    bars = right.bar(range(4), values, width=0.64,
                     color=["#E4E8EC", BLUE, GREEN, PURPLE],
                     edgecolor=[GREY, BLUE, GREEN, PURPLE], linewidth=1.0, zorder=3)
    bars[0].set_hatch("///")
    right.axhline(1, color=GREY, lw=1.05, ls=(0, (4, 3)), zorder=2)
    right.set_xticks(range(4), categories)
    right.set(xlim=(-0.62, 3.62), ylim=(0, 1.34), ylabel=r"Unit-normalized $L^2$ norm")
    right.set_title(r"(b) Conserved norm at $L=6$, $x=14$", loc="left", pad=12)
    right.yaxis.set_major_locator(MultipleLocator(0.25))
    right.grid(axis="y", color="#DCE2E7", lw=0.65)
    for bar, value in zip(bars, values):
        right.text(bar.get_x() + bar.get_width() / 2, value + 0.026,
                    f"{value:.4f}", ha="center", va="bottom", fontsize=11, fontweight="bold")
    right.text(0.5, -0.225, "Unit norm coexists with a projected error of 0.8054.",
                transform=right.transAxes, ha="center", fontsize=9.5, color="#43505B")
    for axis in (left, right):
        axis.spines[["top", "right"]].set_visible(False)
        axis.tick_params(direction="out", length=3.5, width=0.7)
        axis.set_axisbelow(True)

    fig.text(0.045, 0.178,
             r"Scope: source-free flat streaming; unit single-rank initial section; "
             r"$x=c|k|\Delta\eta_{\rm conf}$, $d\eta_{\rm conf}=dt/a$.",
             fontsize=9.25, color=INK)
    fig.text(0.045, 0.133,
             "Operator bounds exclude finite-solver and quadrature error. f64 series estimates are not interval certificates.",
             fontsize=9.25, color=INK)
    fig.text(0.045, 0.089,
             "Distinct triangles denote unitary fallback. The L=40 numerical difference exceeds the operator-only estimate.",
             fontsize=9.25, color=INK)
    fig.text(0.045, 0.044,
             "Source: FINAL_FLAT_BENCHMARK.log. Captured values only; no new evolution or bound calculation. Lines guide the eye.",
             fontsize=8.4, color="#56636E")
    fig.savefig(out / f"{STEM}.pdf", metadata={
        "Title": "BASS flat streaming control: recorded numerical benchmark",
        "Subject": "Source-free flat single-rank transport; operator-only estimates; not interval certified",
        "Author": "BASS RKTE-BHIF research",
        "CreationDate": None, "ModDate": None,
    })
    fig.savefig(out / f"{STEM}.png", dpi=300)
    plt.close(fig)


def write_table(rows: list[dict[str, str]], comments: list[str], out: Path) -> None:
    with (out / f"{STEM}.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    columns = ["s", "m", "l0", "L", "x", "projected_l2", "tail_l2", "whole_l2", "finite_norm",
               "projected_bound_estimate", "evaluation"]
    table = ["# BASS flat streaming control: recorded values", "",
             "Source: `FINAL_FLAT_BENCHMARK.log`.", "",
             f"Source SHA-256: `{SOURCE_SHA256}`.", "",
             "Every numeric string below is copied from the captured log; no model, eigenproblem, quadrature, or bound is recomputed.", "",
             "The CSV includes all 13 original columns, including tail and whole-state bound estimates.", "",
             "| " + " | ".join(columns) + " |",
             "| " + " | ".join(["---"] * len(columns)) + " |"]
    table += ["| " + " | ".join(row[c] for c in columns) + " |" for row in rows]
    table += ["", "## Interpretation", "",
              "The bound concerns the exact projected flat operator for a unit-norm initial section at a single angular rank. It excludes finite-solver, eigendecomposition, and quadrature errors. Its f64 evaluation is not an interval certificate.", "",
              "`UnitaryFallback` records the valid unitary norm bound when the positive majorant is not evaluated usefully. It is distinct from `SeriesEstimate` and must not be presented as a computed positive-series value.", "",
              "At L=40 and x=10, the observed projected error exceeds the tiny operator-bound estimate. This is a numerical-precision limitation of the comparison; this plot does not rigorously separate the individual solver and quadrature errors.", "",
              "At L=6 and x=14, finite norm is approximately one while the projected L2 error is approximately 0.8054. Norm conservation alone therefore does not establish angular accuracy.", "",
              "## Reproduction", "", "```bash", f"python {STEM}.py", "```", "",
              "The script uses the adjacent byte-identical source log by default. Requirements: Python 3 and matplotlib.", "",
              "Recorded log scope:", "", "```text", *comments, "```", ""]
    (out / f"{STEM}_table.md").write_text("\n".join(table), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path,
                        default=Path(__file__).with_name(f"{STEM}_source.log"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    raw, rows, comments = load_log(args.source)
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{STEM}_source.log").write_bytes(raw)
    write_table(rows, comments, out)
    figure(rows, out)
    files = [out / f"{STEM}{suffix}" for suffix in [".pdf", ".png", ".csv", "_table.md", "_source.log"]]
    provenance = {
        "source_sha256": SOURCE_SHA256,
        "source_rows": len(rows),
        "science_calculation_rerun": False,
        "python": platform.python_version(),
        "matplotlib": matplotlib.__version__,
        "png_dpi": 300,
        "pdf_vector_plot": True,
        "scope": comments,
        "files": [{"name": p.name, "bytes": p.stat().st_size,
                   "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in files],
    }
    (out / f"{STEM}_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    main()
