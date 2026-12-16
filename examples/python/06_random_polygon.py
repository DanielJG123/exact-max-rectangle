#!/usr/bin/env python3
"""Repeatable random-polygon demo and interactive explorer (#157).

Copy or download this file into any directory with ``exact-max-rectangle`` and
``matplotlib`` installed, then run:

    python 06_random_polygon.py --vertices 10 --shape concave --seed 42
    python 06_random_polygon.py --vertices 12 --shape convex --seed 17 --save preview.png
    python 06_random_polygon.py --interactive
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import math
from pathlib import Path
import random
import sys
import textwrap
import time
from typing import Any, NamedTuple, Sequence

import exact_max_rectangle as emr

DEFAULT_VERTICES = 10
DEFAULT_SHAPE = "concave"
VALID_SHAPES = ("convex", "concave")
MIN_VERTICES_BY_SHAPE: dict[str, int] = {
    "convex": 3,
    "concave": 4,
}
# Measured single-thread solve times on exact-max-rectangle 0.2.0 across
# 3-20 vertices are ~0.02-1.5 s for convex polygons and ~0.1-3.6 s for
# single-notch concave polygons (and under 1 s on 4 threads), keeping the
# interactive explorer responsive across the full slider range.
SLIDER_MIN_VERTICES = 3
SLIDER_MAX_VERTICES = 20
_RANDOM_SEED_LOW = 1
_RANDOM_SEED_HIGH = 1_000_000
_MAX_GENERATION_ATTEMPTS = 32

Point = tuple[float, float]


class DemoResult(NamedTuple):
    """Result of generating and solving one random polygon."""

    vertices_count: int
    shape: str
    seed: int
    polygon: tuple[Point, ...]
    rectangle: emr.Rectangle
    elapsed_seconds: float
    threads: int = 1


def validate_parameters(vertices: int, shape: str, *, interactive: bool = False) -> None:
    """Validate requested vertex count and shape name."""
    if shape not in MIN_VERTICES_BY_SHAPE:
        choices = ", ".join(VALID_SHAPES)
        raise ValueError(f"unsupported shape {shape!r}; expected one of: {choices}")
    if isinstance(vertices, bool) or not isinstance(vertices, int):
        raise ValueError(f"vertex count must be an integer (got {vertices!r})")
    minimum = MIN_VERTICES_BY_SHAPE[shape]
    if vertices < minimum:
        raise ValueError(f"{shape} polygons require at least {minimum} vertices (got {vertices})")
    if interactive and vertices > SLIDER_MAX_VERTICES:
        raise ValueError(f"interactive mode supports at most {SLIDER_MAX_VERTICES} vertices (got {vertices})")


def choose_seed() -> int:
    """Return a fresh integer seed suitable for display and replay."""
    return random.SystemRandom().randrange(_RANDOM_SEED_LOW, _RANDOM_SEED_HIGH)


def _exact_cross(a: Point, b: Point, c: Point) -> Fraction:
    """Exact 2D cross product (b - a) x (c - b) on binary64 coordinates."""
    ax, ay = Fraction(a[0]), Fraction(a[1])
    bx, by = Fraction(b[0]), Fraction(b[1])
    cx, cy = Fraction(c[0]), Fraction(c[1])
    return (bx - ax) * (cy - by) - (by - ay) * (cx - bx)


def _exact_turns(points: Sequence[Point]) -> list[Fraction]:
    n = len(points)
    return [_exact_cross(points[i - 1], points[i], points[(i + 1) % n]) for i in range(n)]


def _sample_convex_candidate(vertices: int, rng: random.Random, radius: float) -> list[Point]:
    phase = rng.uniform(0.0, math.tau)
    step = math.tau / vertices
    # Keep angular jitter strictly below half a sector so ordered angles stay
    # strictly increasing and non-degenerate around the circle.
    max_jitter = 0.30 * step
    angles = [phase + i * step + rng.uniform(-max_jitter, max_jitter) for i in range(vertices)]

    # Mild affine stretch and rotation preserve strict convexity while breaking
    # near-circular symmetry so optimal rectangles are varied and fast to prune.
    scale_x = rng.uniform(0.85, 1.25)
    scale_y = rng.uniform(0.85, 1.25)
    rot = rng.uniform(0.0, math.tau)
    cos_r = math.cos(rot)
    sin_r = math.sin(rot)

    points: list[Point] = []
    for angle in angles:
        x0 = radius * scale_x * math.cos(angle)
        y0 = radius * scale_y * math.sin(angle)
        points.append((x0 * cos_r - y0 * sin_r, x0 * sin_r + y0 * cos_r))
    return points


def generate_convex_polygon(
    vertices: int,
    rng: random.Random,
    *,
    radius: float = 10.0,
) -> list[Point]:
    """Generate a strictly convex CCW simple polygon with exactly ``vertices`` corners."""
    validate_parameters(vertices, "convex")
    for _ in range(_MAX_GENERATION_ATTEMPTS):
        points = _sample_convex_candidate(vertices, rng, radius)
        if all(turn > 0 for turn in _exact_turns(points)):
            return points
    raise RuntimeError(f"failed to generate a strictly convex {vertices}-gon after {_MAX_GENERATION_ATTEMPTS} tries")


def generate_concave_polygon(
    vertices: int,
    rng: random.Random,
    *,
    radius: float = 10.0,
) -> list[Point]:
    """Generate a simple concave CCW polygon by adding one inward notch to a convex (n - 1)-gon."""
    validate_parameters(vertices, "concave")
    for _ in range(_MAX_GENERATION_ATTEMPTS):
        base = generate_convex_polygon(vertices - 1, rng, radius=radius)
        m = len(base)
        centroid_x = sum(p[0] for p in base) / m
        centroid_y = sum(p[1] for p in base) / m

        # Prefer edges in the longer half so the inward notch stays prominent and readable.
        edges_by_length = sorted(
            (
                (math.hypot(base[(i + 1) % m][0] - base[i][0], base[(i + 1) % m][1] - base[i][1]), i)
                for i in range(m)
            ),
            reverse=True,
        )
        candidate_indices = [idx for _, idx in edges_by_length[: max(1, (m + 1) // 2)]]
        edge_idx = rng.choice(candidate_indices)

        p1 = base[edge_idx]
        p2 = base[(edge_idx + 1) % m]
        # Any point strictly inside triangle (p1, p2, centroid) lies strictly inside the
        # convex base polygon, so the two new edges stay inside and never cross another edge.
        edge_t = rng.uniform(0.30, 0.70)
        mid_x = (1.0 - edge_t) * p1[0] + edge_t * p2[0]
        mid_y = (1.0 - edge_t) * p1[1] + edge_t * p2[1]
        depth = rng.uniform(0.38, 0.72)
        notch = (
            (1.0 - depth) * mid_x + depth * centroid_x,
            (1.0 - depth) * mid_y + depth * centroid_y,
        )

        points = base[: edge_idx + 1] + [notch] + base[edge_idx + 1 :]
        turns = _exact_turns(points)
        if sum(1 for turn in turns if turn < 0) == 1 and all(turn != 0 for turn in turns):
            return points
    raise RuntimeError(f"failed to generate a simple concave {vertices}-gon after {_MAX_GENERATION_ATTEMPTS} tries")


def generate_polygon(vertices: int, shape: str, seed: int) -> list[Point]:
    """Deterministically generate a simple polygon for ``(vertices, shape, seed)``."""
    validate_parameters(vertices, shape)
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ValueError(f"seed must be an integer (got {seed!r})")
    rng = random.Random(seed)
    if shape == "convex":
        return generate_convex_polygon(vertices, rng)
    return generate_concave_polygon(vertices, rng)


def solve_random_polygon(
    vertices: int = DEFAULT_VERTICES,
    shape: str = DEFAULT_SHAPE,
    seed: int | None = None,
    *,
    threads: int = 1,
) -> DemoResult:
    """Generate a random polygon and solve it with ``exact_max_rectangle.largest_rectangle()``."""
    validate_parameters(vertices, shape)
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 0:
        raise ValueError(f"threads must be a non-negative integer (got {threads!r})")
    resolved_seed = choose_seed() if seed is None else seed
    polygon = generate_polygon(vertices, shape, resolved_seed)

    t0 = time.perf_counter()
    rectangle = emr.largest_rectangle(polygon, threads=threads)
    elapsed = time.perf_counter() - t0
    if rectangle is None:
        raise RuntimeError("solver returned no inscribed rectangle for a valid simple polygon")

    return DemoResult(
        vertices_count=vertices,
        shape=shape,
        seed=resolved_seed,
        polygon=tuple(polygon),
        rectangle=rectangle,
        elapsed_seconds=elapsed,
        threads=threads,
    )


def format_replay_command(
    vertices: int,
    shape: str,
    seed: int,
    *,
    threads: int = 1,
    script_name: str = "06_random_polygon.py",
) -> str:
    """Return a copy-paste CLI command that recreates the exact same polygon."""
    cmd = f"python {script_name} --vertices {vertices} --shape {shape} --seed {seed}"
    if threads != 1:
        cmd += f" --threads {threads}"
    return cmd


def format_result_summary(result: DemoResult) -> str:
    """Format a concise terminal summary including seed and replay command."""
    replay = format_replay_command(
        result.vertices_count,
        result.shape,
        result.seed,
        threads=result.threads,
    )
    lines = [
        f"Polygon:   {result.shape}, {result.vertices_count} vertices, seed={result.seed}",
        f"Rectangle: type {result.rectangle.type}, area={result.rectangle.area:.6f} "
        f"(exact degree={result.rectangle.exact.area.degree})",
        f"Solve:     {result.elapsed_seconds:.3f} s (threads={result.threads})",
        "Note:      displayed corners are float64 approximations of the solver's exact result.",
        f"Replay:    {replay}",
    ]
    return "\n".join(lines)


def _import_pyplot(*, headless: bool = False) -> tuple[Any, Any]:
    import matplotlib

    if headless and "matplotlib.pyplot" not in sys.modules:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MplPolygon

    return plt, MplPolygon


def _fit_axes(ax: Any, points: Sequence[Point], pad_frac: float = 0.14) -> None:
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    dx = max(xs) - min(xs)
    dy = max(ys) - min(ys)
    pad = max(dx, dy, 1e-6) * pad_frac
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, linestyle=":", linewidth=0.6, color="#cbd5e1", zorder=0)


def draw_result(ax: Any, result: DemoResult, *, show_metrics_in_title: bool = True) -> None:
    """Draw the polygon, its largest inscribed rectangle, legend, and labels on ``ax``."""
    _, MplPolygon = _import_pyplot(headless=False)
    ax.clear()

    poly_patch = MplPolygon(
        result.polygon,
        closed=True,
        facecolor="#eef3f8",
        edgecolor="#1f2937",
        linewidth=1.8,
        zorder=1,
        label=f"{result.shape.capitalize()} polygon ({result.vertices_count} vertices)",
    )
    ax.add_patch(poly_patch)
    ax.scatter(
        [p[0] for p in result.polygon],
        [p[1] for p in result.polygon],
        color="#1f2937",
        s=18,
        zorder=2,
    )

    rect_patch = MplPolygon(
        result.rectangle.corners,
        closed=True,
        facecolor="#2563eb",
        alpha=0.30,
        edgecolor="#1d4ed8",
        linewidth=2.2,
        zorder=3,
        label=f"Largest rectangle (type {result.rectangle.type})",
    )
    ax.add_patch(rect_patch)
    ax.scatter(
        [p[0] for p in result.rectangle.corners],
        [p[1] for p in result.rectangle.corners],
        color="#1d4ed8",
        s=28,
        zorder=4,
    )

    _fit_axes(ax, result.polygon, pad_frac=0.16)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    if show_metrics_in_title:
        title = (
            f"Largest Inscribed Rectangle — {result.shape}, {result.vertices_count} vertices (seed {result.seed})\n"
            f"Area = {result.rectangle.area:.4f}  |  Type {result.rectangle.type}  |  "
            f"Solve time = {result.elapsed_seconds:.3f} s"
        )
    else:
        title = f"Largest Inscribed Rectangle — {result.shape}, {result.vertices_count} vertices (seed {result.seed})"
    ax.set_title(title, fontsize=10.5, pad=10)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=9)


def plot_result(
    result: DemoResult,
    *,
    save_path: Path | None = None,
    show: bool = True,
) -> Path | None:
    """Render a standalone figure for ``result`` and save or display it."""
    plt, _ = _import_pyplot(headless=(save_path is not None and not show))
    fig, ax = plt.subplots(figsize=(7.2, 6.4), dpi=150)
    draw_result(ax, result, show_metrics_in_title=True)
    fig.text(
        0.5,
        0.015,
        "Displayed rectangle corners are float64 approximations of the solver's exact algebraic result.",
        ha="center",
        va="bottom",
        fontsize=8.5,
        color="#475569",
    )
    fig.tight_layout(rect=(0.0, 0.04, 1.0, 1.0))

    if save_path is not None:
        save_path.parent.mkdir(parents=True, exist_ok=True)
        save_format = save_path.suffix[1:] or plt.rcParams["savefig.format"]
        fig.savefig(save_path, format=save_format, dpi=150)
        plt.close(fig)
        return save_path
    if show:
        plt.show()
    else:
        plt.close(fig)
    return None


def parse_optional_seed(text: str) -> int | None:
    """Parse the interactive seed text field (blank -> ``None`` for a fresh seed)."""
    stripped = text.strip()
    if not stripped:
        return None
    try:
        return int(stripped, 10)
    except ValueError as exc:
        raise ValueError(f"Seed must be an integer or left blank (got {stripped!r}).") from exc


class RandomPolygonExplorer:
    """Interactive Matplotlib widget explorer built on the standalone demo functions."""

    def __init__(
        self,
        *,
        initial_vertices: int = DEFAULT_VERTICES,
        initial_shape: str = DEFAULT_SHAPE,
        initial_seed: int | None = None,
        threads: int = 1,
    ) -> None:
        validate_parameters(initial_vertices, initial_shape, interactive=True)
        if isinstance(threads, bool) or not isinstance(threads, int) or threads < 0:
            raise ValueError(f"threads must be a non-negative integer (got {threads!r})")

        plt, _ = _import_pyplot(headless=False)
        from matplotlib.widgets import Button, RadioButtons, Slider, TextBox

        self._plt = plt
        self.threads = threads
        self._busy = False
        self.current_result: DemoResult | None = None
        self.last_error: str = ""
        self.status_history: list[str] = []

        self.fig = plt.figure(figsize=(10.6, 6.5), dpi=110)
        try:
            self.fig.canvas.manager.set_window_title("exact-max-rectangle — Random Polygon Explorer")
        except Exception:
            pass

        # Left column: polygon and inscribed rectangle plot
        self.ax_plot = self.fig.add_axes((0.07, 0.12, 0.56, 0.78))
        self.fig.text(
            0.35,
            0.025,
            "Displayed corners are float64 approximations of the solver's exact algebraic result.",
            ha="center",
            va="bottom",
            fontsize=8.5,
            color="#475569",
        )

        # Right column: controls, status/errors, and displayed-result card
        panel_x = 0.68
        panel_w = 0.28

        self.fig.text(panel_x, 0.915, "Controls", fontsize=11.5, fontweight="bold", color="#0f172a")

        self.fig.text(
            panel_x, 0.87, f"Vertices ({SLIDER_MIN_VERTICES}–{SLIDER_MAX_VERTICES})", fontsize=9.5, color="#334155"
        )
        ax_slider = self.fig.add_axes((panel_x, 0.82, panel_w, 0.038))
        self.vertices_slider = Slider(
            ax=ax_slider,
            label="",
            valmin=SLIDER_MIN_VERTICES,
            valmax=SLIDER_MAX_VERTICES,
            valinit=initial_vertices,
            valstep=1,
            valfmt="%d",
            color="#2563eb",
            initcolor="none",
        )

        self.fig.text(panel_x, 0.77, "Shape", fontsize=9.5, color="#334155")
        ax_radio = self.fig.add_axes((panel_x, 0.655, panel_w, 0.105), facecolor="#f8fafc")
        self.shape_radio = RadioButtons(
            ax_radio,
            ("concave", "convex"),
            active=0 if initial_shape == "concave" else 1,
        )

        self.fig.text(panel_x, 0.615, "Seed (blank = random each click)", fontsize=9.5, color="#334155")
        ax_seed = self.fig.add_axes((panel_x, 0.555, panel_w, 0.048))
        seed_initial_text = "" if initial_seed is None else str(initial_seed)
        self.seed_box = TextBox(ax_seed, "", initial=seed_initial_text)

        ax_button = self.fig.add_axes((panel_x, 0.47, panel_w, 0.062))
        self.generate_button = Button(
            ax_button,
            "Generate and solve",
            color="#2563eb",
            hovercolor="#1d4ed8",
        )
        self.generate_button.label.set_color("white")
        self.generate_button.label.set_fontweight("bold")
        self.generate_button.label.set_fontsize(10)

        # Inline status / validation error area right below the button
        self.ax_status = self.fig.add_axes((panel_x, 0.355, panel_w, 0.10))
        self.ax_status.axis("off")
        self.status_text = self.ax_status.text(
            0.0,
            0.95,
            "Ready. Press Generate and solve to run.",
            va="top",
            ha="left",
            fontsize=8.8,
            color="#334155",
            wrap=True,
            transform=self.ax_status.transAxes,
        )

        # Result summary card tied explicitly to the currently plotted result
        self.fig.text(panel_x, 0.33, "Displayed Result", fontsize=10.5, fontweight="bold", color="#0f172a")
        self.ax_result = self.fig.add_axes((panel_x, 0.06, panel_w, 0.255), facecolor="#f8fafc")
        self.ax_result.set_xticks([])
        self.ax_result.set_yticks([])
        for spine in self.ax_result.spines.values():
            spine.set_edgecolor("#cbd5e1")
        self.result_text = self.ax_result.text(
            0.05,
            0.93,
            "No polygon solved yet.",
            va="top",
            ha="left",
            fontsize=8.8,
            family="monospace",
            color="#0f172a",
            transform=self.ax_result.transAxes,
        )

        # Only the button triggers generation and solving; changing controls merely
        # marks them as pending so the current plot stays intact.
        self.vertices_slider.on_changed(self._on_control_changed)
        self.shape_radio.on_clicked(self._on_control_changed)
        self.seed_box.on_text_change(self._on_control_changed)
        self.generate_button.on_clicked(self._on_generate_clicked)

        # Prevent garbage collection of widgets while the figure is alive.
        self.fig._explorer = self  # type: ignore[attr-defined]

    @property
    def selected_vertices(self) -> int:
        return int(round(float(self.vertices_slider.val)))

    @property
    def selected_shape(self) -> str:
        val = self.shape_radio.value_selected
        return str(val) if val is not None else DEFAULT_SHAPE

    def _set_status(self, message: str, *, color: str = "#334155", flush: bool = False) -> None:
        self.status_history.append(message)
        self.status_text.set_text(textwrap.fill(message, width=38))
        self.status_text.set_color(color)
        if flush:
            self._redraw(flush_events=True)

    def _redraw(self, *, flush_events: bool = False) -> None:
        self.fig.canvas.draw()
        if flush_events:
            try:
                self.fig.canvas.flush_events()
            except Exception:
                pass

    def _on_control_changed(self, _value: Any) -> None:
        if self._busy:
            return
        self.last_error = ""
        self._set_status(
            "Settings changed. Press Generate and solve to update.",
            color="#475569",
            flush=False,
        )
        self.fig.canvas.draw_idle()

    def _on_generate_clicked(self, _event: Any) -> None:
        self.generate_and_solve()

    def _update_result_card(self, result: DemoResult) -> None:
        card = (
            f"Shape:      {result.shape}\n"
            f"Vertices:   {result.vertices_count}\n"
            f"Seed used:  {result.seed}\n"
            f"Rect type:  {result.rectangle.type}\n"
            f"Area:       {result.rectangle.area:.6f}\n"
            f"Exact deg:  {result.rectangle.exact.area.degree}\n"
            f"Solve time: {result.elapsed_seconds:.3f} s\n"
            f"Replay CLI:\n"
            f"  --vertices {result.vertices_count} --shape {result.shape}\n"
            f"  --seed {result.seed}"
        )
        self.result_text.set_text(card)

    def generate_and_solve(self) -> DemoResult | None:
        """Validate controls, show a working state, solve, and update the plot and result."""
        if self._busy:
            return None

        vertices = self.selected_vertices
        shape = self.selected_shape
        try:
            validate_parameters(vertices, shape, interactive=True)
            seed = parse_optional_seed(self.seed_box.text)
        except ValueError as exc:
            self.last_error = str(exc)
            self._set_status(f"Input error: {exc}", color="#b91c1c", flush=False)
            self._redraw(flush_events=False)
            return None

        self._busy = True
        self.last_error = ""
        self.generate_button.label.set_text("Solving...")
        self.generate_button.color = "#64748b"
        self.generate_button.ax.set_facecolor("#64748b")
        self._set_status(
            f"Working: generating and solving {vertices}-vertex {shape} polygon...",
            color="#1d4ed8",
            flush=True,
        )

        try:
            result = solve_random_polygon(vertices, shape, seed, threads=self.threads)
        except Exception as exc:
            self.last_error = str(exc)
            self._set_status(f"Error: {exc}", color="#b91c1c", flush=False)
            result = None
        finally:
            self._busy = False
            self.generate_button.label.set_text("Generate and solve")
            self.generate_button.color = "#2563eb"
            self.generate_button.ax.set_facecolor("#2563eb")

        if result is None:
            self._redraw(flush_events=False)
            return None

        self.current_result = result
        draw_result(self.ax_plot, result, show_metrics_in_title=False)
        self._update_result_card(result)
        seed_note = "random" if seed is None else "fixed"
        self._set_status(
            f"Solved {result.shape} {result.vertices_count}-gon (seed {result.seed}, {seed_note}) "
            f"in {result.elapsed_seconds:.3f} s.",
            color="#15803d",
            flush=False,
        )
        self._redraw(flush_events=False)
        print(format_result_summary(result))
        return result

    def show(self) -> None:
        self._plt.show()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a repeatable random simple polygon, solve its exact maximum-area "
            "inscribed rectangle, and plot or explore the result with Matplotlib."
        )
    )
    parser.add_argument(
        "--vertices",
        type=int,
        default=DEFAULT_VERTICES,
        help=f"number of polygon vertices (default: {DEFAULT_VERTICES}; min 3 convex, 4 concave)",
    )
    parser.add_argument(
        "--shape",
        choices=VALID_SHAPES,
        default=DEFAULT_SHAPE,
        help=f"polygon shape family (default: {DEFAULT_SHAPE})",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="integer random seed for exact replay (if omitted, a fresh seed is chosen and printed)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="solver threads passed to largest_rectangle() (default: 1; 0 uses all hardware threads)",
    )
    parser.add_argument(
        "--save",
        type=Path,
        default=None,
        help="save the figure to this path instead of opening a display window",
    )
    parser.add_argument(
        "--interactive",
        action="store_true",
        help=f"launch the local Matplotlib widget explorer (up to {SLIDER_MAX_VERTICES} vertices)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> DemoResult | RandomPolygonExplorer:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.interactive and args.save is not None:
        parser.error("--save cannot be combined with --interactive")
    try:
        validate_parameters(args.vertices, args.shape, interactive=args.interactive)
    except ValueError as exc:
        parser.error(str(exc))
    if args.threads < 0:
        parser.error(f"--threads must be non-negative (got {args.threads})")

    if args.interactive:
        explorer = RandomPolygonExplorer(
            initial_vertices=args.vertices,
            initial_shape=args.shape,
            initial_seed=args.seed,
            threads=args.threads,
        )
        explorer.show()
        return explorer

    result = solve_random_polygon(
        vertices=args.vertices,
        shape=args.shape,
        seed=args.seed,
        threads=args.threads,
    )
    print(format_result_summary(result))
    if args.save is not None:
        saved = plot_result(result, save_path=args.save, show=False)
        print(f"Saved:     {saved}")
    else:
        plot_result(result, save_path=None, show=True)
    return result


if __name__ == "__main__":
    main()
