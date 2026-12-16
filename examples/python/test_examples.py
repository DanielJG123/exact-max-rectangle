"""Pytest suite executing every runnable example under examples/python/ (#118)."""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from typing import Any

import pytest

EXAMPLES_DIR = Path(__file__).resolve().parent


def _load_example(filename: str) -> Any:
    path = EXAMPLES_DIR / filename
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_01_basics():
    mod = _load_example("01_basics.py")
    res = mod.main()
    assert res["trapezoid"].exact.area == 9
    assert len(res["ties"]) == 2
    assert all(r.exact.area == 10 for r in res["ties"])
    assert res["multithreaded"].exact.area == 10
    assert not res["irrational"].exact.area.is_rational
    assert res["irrational"].exact.area.degree >= 2
    r_float, r_frac, r_dec = res["float_vs_fraction"]
    assert r_frac.exact.area == r_dec.exact.area
    assert r_float.exact.area != r_frac.exact.area


def _assert_plot(png: Path) -> None:
    data = png.read_bytes()
    assert data.startswith(b"\x89PNG\r\n\x1a\n"), f"{png.name} is not a valid PNG"
    assert len(data) > 2_000, f"{png.name} PNG unexpectedly small ({len(data)} bytes)"


def test_02_plotting_standalone(tmp_path: Path):
    pytest.importorskip("matplotlib")
    script = shutil.copyfile(EXAMPLES_DIR / "02_plotting.py", tmp_path / "02_plotting.py")
    subprocess.run([sys.executable, str(script)], cwd=tmp_path, check=True)
    plots = list((tmp_path / "figures").glob("*.png"))
    assert {plot.name for plot in plots} == {"largest_rectangle.png", "tied_optima.png", "largest_by_type.png"}
    for png in plots:
        _assert_plot(png)


def test_02_plotting_with_benchmark_tool(tmp_path: Path):
    pytest.importorskip("matplotlib")
    mod = _load_example("02_plotting.py")
    benchmark_tool = EXAMPLES_DIR.parents[1] / "tools" / "benchmark.py"
    paths = mod.main([
        "--output-dir", str(tmp_path),
        "--benchmark-tool", str(benchmark_tool),
        "--sizes", "8", "12",
        "--seeds", "1",
    ])
    _assert_plot(paths["scaling"])


def test_03_shapely():
    pytest.importorskip("shapely")
    mod = _load_example("03_shapely.py")
    res = mod.main()
    assert res["manual"].exact.area == res["direct"].exact.area == 10
    assert res["multipolygon"][0] == 1
    assert res["multipolygon"][1].exact.area == 15
    assert "hole" in res["hole_error"].lower()
    assert res["notch"].exact.area == 12
    assert res["cleaned"].exact.area == 12


def test_04_geopandas_geojson():
    pytest.importorskip("shapely")
    pytest.importorskip("geopandas")
    mod = _load_example("04_geopandas_geojson.py")
    gdf, geojson_text = mod.main()
    assert len(gdf) == 3
    assert gdf.crs is not None and gdf.crs.is_projected
    assert (gdf["max_rect_area_m2"] > 0).all()
    assert ((gdf["fill_ratio"] > 0) & (gdf["fill_ratio"] <= 1.0 + 1e-9)).all()
    payload = json.loads(geojson_text)
    assert payload["type"] == "FeatureCollection"
    assert len(payload["features"]) == 3
    from shapely.geometry import shape

    projected_rects = gdf["max_rect_geom"]
    assert projected_rects.crs == gdf.crs
    expected = projected_rects.to_crs(epsg=4326)
    for i, feat in enumerate(payload["features"]):
        geometry = feat["geometry"]
        assert geometry["type"] == "Polygon"
        assert all(-0.129 < lon < -0.126 and 51.507 < lat < 51.508
                   for lon, lat in geometry["coordinates"][0])
        assert shape(geometry).equals_exact(expected.iloc[i], tolerance=1e-12)
        assert feat["properties"]["max_rect_area_m2"] == gdf["max_rect_area_m2"].iloc[i]


def test_05_numpy():
    pytest.importorskip("numpy")
    mod = _load_example("05_numpy.py")
    res = mod.main()
    assert set(res["by_dtype"].keys()) == {"int32", "int64", "float32", "float64"}
    assert res["rotated"].exact.area == 250
    assert res["corners_arr"].shape == (4, 2)


def test_06_random_polygon_generation_and_minimums(capsys: pytest.CaptureFixture[str]):
    mod = _load_example("06_random_polygon.py")

    # Convex shape: exact vertex count, strict convexity, repeatability, and 3-vertex minimum.
    for n in (3, 5, 10):
        poly_a = mod.generate_polygon(n, "convex", seed=17)
        poly_b = mod.generate_polygon(n, "convex", seed=17)
        poly_other = mod.generate_polygon(n, "convex", seed=18)
        assert poly_a == poly_b
        assert poly_a != poly_other
        assert len(poly_a) == n
        turns = mod._exact_turns(poly_a)
        assert all(t > 0 for t in turns)

    res_tri = mod.solve_random_polygon(vertices=3, shape="convex", seed=17)
    assert res_tri.vertices_count == 3
    assert res_tri.shape == "convex"
    assert res_tri.seed == 17
    assert res_tri.rectangle.area > 0

    # Concave shape: exact vertex count, genuine reflex notch, repeatability, and 4-vertex minimum.
    for n in (4, 6, 10):
        poly_a = mod.generate_polygon(n, "concave", seed=42)
        poly_b = mod.generate_polygon(n, "concave", seed=42)
        poly_other = mod.generate_polygon(n, "concave", seed=43)
        assert poly_a == poly_b
        assert poly_a != poly_other
        assert len(poly_a) == n
        turns = mod._exact_turns(poly_a)
        assert sum(1 for t in turns if t < 0) == 1
        assert all(t != 0 for t in turns)

    res_quad = mod.solve_random_polygon(vertices=4, shape="concave", seed=42)
    assert res_quad.vertices_count == 4
    assert res_quad.shape == "concave"
    assert res_quad.seed == 42
    assert res_quad.rectangle.area > 0

    # Clear errors for unsupported vertex counts, shapes, and flag combinations.
    for bad_n in (2, 0, -3):
        with pytest.raises(ValueError, match="at least 3"):
            mod.generate_polygon(bad_n, "convex", seed=1)
    for bad_n in (3, 2, 0):
        with pytest.raises(ValueError, match="at least 4"):
            mod.generate_polygon(bad_n, "concave", seed=1)
    with pytest.raises(ValueError, match="unsupported shape"):
        mod.generate_polygon(6, "star", seed=1)
    with pytest.raises(SystemExit):
        mod.main(["--vertices", "3", "--shape", "concave"])
    with pytest.raises(SystemExit):
        mod.main(["--interactive", "--save", "unused.png"])
    with pytest.raises(SystemExit) as exc:
        mod.main(["--interactive", "--vertices", "21", "--shape", "convex"])
    assert exc.value.code == 2
    assert "interactive mode supports at most 20 vertices" in capsys.readouterr().err
    assert len(mod.generate_polygon(21, "convex", seed=17)) == 21


def test_06_random_polygon_standalone_save_and_replay(tmp_path: Path):
    matplotlib = pytest.importorskip("matplotlib")
    script = shutil.copyfile(EXAMPLES_DIR / "06_random_polygon.py", tmp_path / "06_random_polygon.py")
    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"

    # Run without --seed or a file extension and save the PNG at the exact requested path.
    auto_png = tmp_path / "auto"
    proc_auto = subprocess.run(
        [sys.executable, str(script), "--vertices", "6", "--shape", "concave", "--save", str(auto_png)],
        cwd=tmp_path,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    _assert_plot(auto_png)
    assert f"Saved:     {auto_png}" in proc_auto.stdout.splitlines()
    seed_match = re.search(r"seed=(\d+)", proc_auto.stdout)
    assert seed_match is not None, f"expected printed seed in stdout:\n{proc_auto.stdout}"
    chosen_seed = int(seed_match.group(1))
    assert f"--vertices 6 --shape concave --seed {chosen_seed}" in proc_auto.stdout

    # Replay the printed seed and confirm the exact same rectangle type and area.
    replay_png = tmp_path / "replay.png"
    proc_replay = subprocess.run(
        [
            sys.executable,
            str(script),
            "--vertices",
            "6",
            "--shape",
            "concave",
            "--seed",
            str(chosen_seed),
            "--save",
            str(replay_png),
        ],
        cwd=tmp_path,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    _assert_plot(replay_png)
    rect_line_auto = next(ln for ln in proc_auto.stdout.splitlines() if ln.startswith("Rectangle:"))
    rect_line_replay = next(ln for ln in proc_replay.stdout.splitlines() if ln.startswith("Rectangle:"))
    assert rect_line_auto == rect_line_replay

    # Verify the README convex --save command and check plotted patches, aspect, legend, and labels.
    convex_png = tmp_path / "preview.png"
    subprocess.run(
        [
            sys.executable,
            str(script),
            "--vertices",
            "12",
            "--shape",
            "convex",
            "--seed",
            "17",
            "--save",
            str(convex_png),
        ],
        cwd=tmp_path,
        env=env,
        check=True,
    )
    _assert_plot(convex_png)

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mod = _load_example("06_random_polygon.py")
    result = mod.solve_random_polygon(vertices=6, shape="concave", seed=chosen_seed)
    fig, ax = plt.subplots()
    try:
        mod.draw_result(ax, result, show_metrics_in_title=True)
        assert len(ax.patches) == 2
        assert ax.get_aspect() in (1.0, "equal")
        assert ax.get_legend() is not None
        title = ax.get_title()
        assert f"seed {chosen_seed}" in title
        assert f"Area = {result.rectangle.area:.4f}" in title
        assert "Solve time =" in title
    finally:
        plt.close(fig)


def test_06_random_polygon_interactive_explorer(monkeypatch: pytest.MonkeyPatch):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mod = _load_example("06_random_polygon.py")
    monkeypatch.setattr(mod.RandomPolygonExplorer, "show", lambda self: None)
    explorer = mod.main(["--interactive", "--vertices", "6", "--shape", "concave", "--seed", "42"])
    try:
        assert explorer.current_result is None
        assert len(explorer.ax_plot.patches) == 0
        assert explorer.vertices_slider.valmax == 20

        explorer._on_generate_clicked(None)
        initial = explorer.current_result
        assert initial is not None
        assert (initial.vertices_count, initial.shape, initial.seed) == (6, "concave", 42)
        assert "seed 42" in explorer.ax_plot.get_title()
        assert "Seed used:  42" in explorer.result_text.get_text()
        initial_poly_verts = explorer.ax_plot.patches[0].get_xy().copy()

        # Changing controls alone must leave the displayed plot and result untouched.
        explorer.vertices_slider.set_val(8)
        explorer.shape_radio.set_active(1)  # "convex"
        explorer.seed_box.set_val("99")
        assert explorer.current_result is initial
        assert "seed 42" in explorer.ax_plot.get_title()
        assert "Seed used:  42" in explorer.result_text.get_text()
        assert explorer.ax_plot.patches[0].get_xy().tolist() == initial_poly_verts.tolist()

        # Pressing Generate and solve updates the plot, result card, and seed together.
        explorer.status_history.clear()
        explorer._on_generate_clicked(None)
        updated = explorer.current_result
        assert updated is not None and updated is not initial
        assert (updated.vertices_count, updated.shape, updated.seed) == (8, "convex", 99)
        assert any(msg.startswith("Working:") for msg in explorer.status_history)
        assert explorer.generate_button.label.get_text() == "Generate and solve"
        assert "seed 99" in explorer.ax_plot.get_title()
        assert "Seed used:  99" in explorer.result_text.get_text()
        assert explorer.ax_plot.patches[0].get_xy().tolist() != initial_poly_verts.tolist()

        # Blank seed generates a fresh seed on each click and displays it without locking the box.
        seeds = iter([1111, 2222])
        monkeypatch.setattr(mod, "choose_seed", lambda: next(seeds))
        explorer.seed_box.set_val("")
        explorer._on_generate_clicked(None)
        first_random = explorer.current_result
        assert first_random is not None and first_random.seed == 1111
        assert explorer.seed_box.text == ""
        assert "seed 1111" in explorer.ax_plot.get_title()
        assert "Seed used:  1111" in explorer.result_text.get_text()

        explorer._on_generate_clicked(None)
        second_random = explorer.current_result
        assert second_random is not None and second_random.seed == 2222
        assert explorer.seed_box.text == ""
        assert "seed 2222" in explorer.ax_plot.get_title()
        assert "Seed used:  2222" in explorer.result_text.get_text()

        # Invalid settings display an inline error next to the controls and keep the current plot.
        explorer.shape_radio.set_active(0)  # "concave"
        explorer.vertices_slider.set_val(3)
        explorer._on_generate_clicked(None)
        assert "at least 4" in explorer.last_error
        assert "Input error:" in explorer.status_text.get_text()
        assert explorer.current_result is second_random
        assert "seed 2222" in explorer.ax_plot.get_title()

        explorer.vertices_slider.set_val(5)
        explorer.seed_box.set_val("not-an-int")
        explorer._on_generate_clicked(None)
        assert "integer" in explorer.last_error
        assert explorer.current_result is second_random

        # A solver failure restores the visible button label and keeps the current plot.
        explorer.seed_box.set_val("7")
        painted_button_labels = []
        callback_id = explorer.fig.canvas.mpl_connect(
            "draw_event", lambda _event: painted_button_labels.append(explorer.generate_button.label.get_text())
        )

        def fail_solve(*args, **kwargs):
            raise RuntimeError("test solver failure")

        try:
            with monkeypatch.context() as failed_solve:
                failed_solve.setattr(mod, "solve_random_polygon", fail_solve)
                explorer._on_generate_clicked(None)
        finally:
            explorer.fig.canvas.mpl_disconnect(callback_id)

        assert painted_button_labels[0] == "Solving..."
        assert painted_button_labels[-1] == "Generate and solve"
        assert "test solver failure" in explorer.status_text.get_text()
        assert explorer.current_result is second_random

        # Retrying after the failure recovers cleanly.
        explorer._on_generate_clicked(None)
        recovered = explorer.current_result
        assert recovered is not None
        assert explorer.last_error == ""
        assert (recovered.vertices_count, recovered.shape, recovered.seed) == (5, "concave", 7)
        assert "seed 7" in explorer.ax_plot.get_title()
    finally:
        plt.close(explorer.fig)
