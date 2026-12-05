#!/usr/bin/env python3
"""Plotting examples for exact_max_rectangle with matplotlib (#118).

Generates three PNG figures:
1. largest_rectangle.png  - skewed hexagon with tilted optimal rectangle and labelled corners
2. tied_optima.png        - symmetric L-shape with all tied optimal rectangles overlaid
3. largest_by_type.png    - subplot gallery of largest_by_type() across paper types

Pass --benchmark-tool to also generate scaling.png from the repository's benchmark inputs.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
import subprocess
import sys
import time
from typing import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon as MplPolygon  # noqa: E402

import exact_max_rectangle as emr  # noqa: E402

DEFAULT_OUT = Path("figures")

SKEWED_HEX = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
SYM_L = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)]
GALLERY_STAR = [
    (1.00, 0.00),
    (0.45, 0.32),
    (0.35, 1.05),
    (-0.12, 0.48),
    (-0.85, 0.65),
    (-0.42, 0.05),
    (-0.95, -0.58),
    (-0.20, -0.45),
    (0.25, -0.98),
    (0.52, -0.35),
]


def _draw_polygon(ax: plt.Axes, vertices: Sequence[tuple[float, float]], facecolor: str = "#eef3f8") -> None:
    patch = MplPolygon(vertices, closed=True, facecolor=facecolor, edgecolor="#1f2937", linewidth=1.6, zorder=1)
    ax.add_patch(patch)


def _fit_axes(ax: plt.Axes, vertices: Sequence[tuple[float, float]], pad_frac: float = 0.14) -> None:
    xs = [p[0] for p in vertices]
    ys = [p[1] for p in vertices]
    dx = max(xs) - min(xs)
    dy = max(ys) - min(ys)
    pad = max(dx, dy) * pad_frac
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, linestyle=":", linewidth=0.6, color="#cbd5e1", zorder=0)


def plot_largest_rectangle(out_path: Path) -> Path:
    r = emr.largest_rectangle(SKEWED_HEX)
    assert r is not None

    fig, ax = plt.subplots(figsize=(6.2, 5.4), dpi=150)
    _draw_polygon(ax, SKEWED_HEX)
    rect_patch = MplPolygon(
        r.corners,
        closed=True,
        facecolor="#2563eb",
        alpha=0.28,
        edgecolor="#1d4ed8",
        linewidth=2.2,
        zorder=3,
        label=f"Largest rectangle (type {r.type})",
    )
    ax.add_patch(rect_patch)

    cx = sum(p[0] for p in r.corners) / 4.0
    cy = sum(p[1] for p in r.corners) / 4.0
    for i, (x, y) in enumerate(r.corners):
        ax.scatter([x], [y], color="#1d4ed8", s=36, zorder=4)
        vx, vy = x - cx, y - cy
        norm = math.hypot(vx, vy) or 1.0
        ax.annotate(
            f"c{i} ({x:.2f}, {y:.2f})",
            xy=(x, y),
            xytext=(x + 1.05 * vx / norm, y + 0.65 * vy / norm),
            fontsize=8.5,
            color="#0f172a",
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.8),
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#94a3b8", alpha=0.95),
            zorder=5,
        )

    _fit_axes(ax, SKEWED_HEX, pad_frac=0.24)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"Largest Inscribed Rectangle — Type {r.type}, Area = {r.exact.area.decimal(10)} (deg {r.exact.area.degree})",
        fontsize=10.5,
        pad=10,
    )
    ax.legend(loc="lower right", frameon=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_tied_optima(out_path: Path) -> Path:
    ties = emr.largest_rectangles(SYM_L)
    assert len(ties) == 2

    colors = [("#2563eb", "///"), ("#dc2626", "\\\\\\")]
    fig, ax = plt.subplots(figsize=(5.6, 5.4), dpi=150)
    _draw_polygon(ax, SYM_L)
    for idx, (r, (color, hatch)) in enumerate(zip(ties, colors)):
        patch = MplPolygon(
            r.corners,
            closed=True,
            facecolor="none",
            edgecolor=color,
            linewidth=2.3,
            hatch=hatch,
            alpha=0.85,
            zorder=3 + idx,
            label=f"Optimum {idx + 1} (type {r.type}, area = {r.exact.area.as_fraction()})",
        )
        ax.add_patch(patch)

    _fit_axes(ax, SYM_L, pad_frac=0.14)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"All Tied Optimal Rectangles ({len(ties)} optima, exact area = {ties[0].exact.area.as_fraction()})")
    ax.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def plot_largest_by_type(out_path: Path) -> Path:
    by_type = emr.largest_by_type(GALLERY_STAR)
    ordered = [t for t in ("A", "B1", "B2", "B3", "C", "D", "E", "F") if t in by_type]
    best_area = max(item.exact.area for item in by_type.values())

    cols = 3
    rows = math.ceil(len(ordered) / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(3.8 * cols, 3.6 * rows), dpi=150)
    axes_flat = list(axes.flat) if hasattr(axes, "flat") else [axes]

    for ax, tname in zip(axes_flat, ordered):
        r = by_type[tname]
        is_best = r.exact.area == best_area
        _draw_polygon(ax, GALLERY_STAR)
        color = "#16a34a" if is_best else "#2563eb"
        ax.add_patch(
            MplPolygon(
                r.corners,
                closed=True,
                facecolor=color,
                alpha=0.30,
                edgecolor=color,
                linewidth=2.0,
                zorder=3,
            )
        )
        _fit_axes(ax, GALLERY_STAR, pad_frac=0.12)
        tag = "  [global max]" if is_best else ""
        ax.set_title(f"Type {tname}: area = {r.area:.4f}{tag}", fontsize=9.5, color="#15803d" if is_best else "#0f172a")
        ax.tick_params(labelsize=8)

    for ax in axes_flat[len(ordered) :]:
        ax.axis("off")

    fig.suptitle("largest_by_type() Gallery on a 10-Vertex Non-Convex Polygon", fontsize=11.5, y=0.99)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def _generate_rings_from_benchmark_tool(
    benchmark_tool: Path, family: str, sizes: Sequence[int], seeds: int
) -> dict[int, list[list[tuple[float, float]]]]:
    cmd = [
        sys.executable,
        str(benchmark_tool),
        "rings",
        "--family",
        family,
        "--sizes",
        *(str(n) for n in sizes),
        "--seeds",
        str(seeds),
    ]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    grouped: dict[int, list[list[tuple[float, float]]]] = {n: [] for n in sizes}
    for line in proc.stdout.splitlines():
        if line.startswith("RING "):
            vals = [float(tok) for tok in line.split()[1:]]
            pts = [(vals[i], vals[i + 1]) for i in range(0, len(vals), 2)]
            if len(pts) in grouped:
                grouped[len(pts)].append(pts)
    return grouped


def plot_scaling(
    out_path: Path,
    benchmark_tool: Path,
    families: Sequence[str] = ("mild", "star", "spiky"),
    sizes: Sequence[int] = (8, 12, 16, 20),
    seeds: int = 2,
    threads: int = 1,
) -> Path:
    fig, ax = plt.subplots(figsize=(6.4, 4.6), dpi=150)
    palette = {"mild": "#2563eb", "star": "#ea580c", "spiky": "#7c3aed"}

    for family in families:
        rings_by_n = _generate_rings_from_benchmark_tool(benchmark_tool, family, sizes, seeds)
        ns: list[int] = []
        medians: list[float] = []
        for n in sizes:
            times: list[float] = []
            for ring in rings_by_n[n]:
                t0 = time.perf_counter()
                r = emr.largest_rectangle(ring, threads=threads)
                dt = time.perf_counter() - t0
                assert r is not None
                times.append(dt)
            times.sort()
            med = times[len(times) // 2]
            ns.append(n)
            medians.append(max(med, 1e-6))

        # OLS slope in log-log space (power-law exponent t ~ n^alpha)
        xs = [math.log(n) for n in ns]
        ys = [math.log(t) for t in medians]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        denom = sum((x - mx) ** 2 for x in xs) or 1.0
        alpha = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom

        ax.loglog(
            ns,
            medians,
            marker="o",
            linewidth=2.0,
            color=palette.get(family, "#0f172a"),
            label=f"{family} (fit slope ≈ n^{alpha:.2f})",
        )

    ax.set_xticks(list(sizes))
    ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
    ax.set_xlabel("Polygon vertices n")
    ax.set_ylabel(f"Median largest_rectangle() time (s, threads={threads})")
    ax.set_title("Runtime Scaling vs Vertex Count (tools/benchmark.py rings)")
    ax.grid(True, which="both", linestyle=":", linewidth=0.6, color="#cbd5e1")
    ax.legend(loc="upper left", frameon=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return out_path


def generate_all(
    output_dir: Path,
    scaling_sizes: Sequence[int] = (8, 12, 16, 20),
    scaling_seeds: int = 2,
    threads: int = 1,
    *,
    benchmark_tool: Path | None = None,
) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "largest_rectangle": plot_largest_rectangle(output_dir / "largest_rectangle.png"),
        "tied_optima": plot_tied_optima(output_dir / "tied_optima.png"),
        "largest_by_type": plot_largest_by_type(output_dir / "largest_by_type.png"),
    }
    if benchmark_tool is not None:
        paths["scaling"] = plot_scaling(
            output_dir / "scaling.png",
            benchmark_tool,
            sizes=scaling_sizes,
            seeds=scaling_seeds,
            threads=threads,
        )
    for name, path in paths.items():
        print(f"wrote {name}: {path}")
    return paths


def main(argv: Sequence[str] | None = None) -> dict[str, Path]:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT, help="directory for PNGs (default: ./figures)")
    parser.add_argument("--benchmark-tool", type=Path, help="path to tools/benchmark.py to also generate scaling.png")
    parser.add_argument("--sizes", type=int, nargs="+", default=[8, 12, 16, 20], help="vertex counts for scaling plot")
    parser.add_argument("--seeds", type=int, default=2, help="seeds per size for scaling plot")
    parser.add_argument("--threads", type=int, default=1, help="solver threads for scaling plot")
    args = parser.parse_args(argv)
    if args.benchmark_tool is not None and not args.benchmark_tool.is_file():
        parser.error(f"benchmark tool does not exist: {args.benchmark_tool}")
    return generate_all(
        args.output_dir,
        scaling_sizes=args.sizes,
        scaling_seeds=args.seeds,
        threads=args.threads,
        benchmark_tool=args.benchmark_tool,
    )


if __name__ == "__main__":
    main()
