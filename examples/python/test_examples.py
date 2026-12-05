"""Pytest suite executing every runnable example under examples/python/ (#118)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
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
