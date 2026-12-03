#!/usr/bin/env python3
"""Using exact_max_rectangle with Shapely (#118).

Demonstrates:
- Converting shapely.Polygon to largest_rectangle() both manually (dropping the closing
  vertex, orienting CCW, checking is_valid / is_simple) and directly via __geo_interface__
- Turning Rectangle back into a shapely.Polygon via r.to_shapely() and shapely.geometry.shape(r)
- Checking containment (rect.within(poly)) and area agreement
- Solving MultiPolygon per part and rejecting polygons with holes (#87)
- Handling collinear vertices: non-consecutive collinear vertices are accepted directly since
  #3/#83/#98, while consecutive 180-degree vertices are cleaned with simplify(0) /
  remove_repeated_points()
"""

from __future__ import annotations

from typing import Any

import shapely
from shapely.geometry import MultiPolygon, Polygon, shape
from shapely.geometry.polygon import orient

import exact_max_rectangle as emr


def solve_shapely_polygon(poly: Polygon, *, clean_collinear: bool = False, threads: int = 1) -> emr.Rectangle | None:
    """Validate, orient, optionally strip straight-angle vertices, and solve a shapely.Polygon."""
    if not poly.is_valid or not poly.is_simple:
        raise ValueError("polygon must be valid and simple")
    if poly.interiors:
        raise ValueError("polygons with holes (interiors) are not supported (issue #87)")

    work = poly
    if clean_collinear:
        # Removes consecutive repeated vertices and 180-degree collinear vertices without moving corners.
        work = shapely.remove_repeated_points(work, tolerance=0.0)
        work = work.simplify(0.0, preserve_topology=True)

    ccw = orient(work, sign=1.0)
    # Shapely exterior rings repeat the first coordinate at the end; drop the closing duplicate.
    ring = list(ccw.exterior.coords)[:-1]
    return emr.largest_rectangle(ring, threads=threads)


def solve_multipolygon(mp: MultiPolygon, threads: int = 1) -> tuple[int, emr.Rectangle]:
    """Solve each part of a MultiPolygon and return (part_index, globally_largest_rectangle)."""
    best_idx = -1
    best_rect: emr.Rectangle | None = None
    for idx, part in enumerate(mp.geoms):
        r = solve_shapely_polygon(part, threads=threads)
        if r is not None and (best_rect is None or r.exact.area > best_rect.exact.area):
            best_idx = idx
            best_rect = r
    assert best_rect is not None
    return best_idx, best_rect


def main() -> dict[str, Any]:
    # 1. Manual Shapely -> solver -> Shapely round-trip + direct __geo_interface__ pass-through
    cw_l = Polygon([(0, 0), (0, 4), (2, 4), (2, 2), (5, 2), (5, 0)])  # clockwise on purpose
    r_manual = solve_shapely_polygon(cw_l)
    r_direct = emr.largest_rectangle(cw_l)  # uses __geo_interface__ directly
    assert r_manual is not None and r_direct is not None
    assert r_manual.exact.area == r_direct.exact.area == 10

    rect_poly = r_manual.to_shapely()
    rect_via_geo = shape(r_manual)
    assert rect_poly.equals(rect_via_geo)
    assert rect_poly.within(cw_l)
    assert abs(rect_poly.area - r_manual.area) < 1e-12
    print("=== 1. Shapely Polygon round-trip ===")
    print(f"type={r_manual.type}  exact area={r_manual.exact.area.as_fraction()}  shapely.area={rect_poly.area:.6f}")
    print(f"rect.within(poly)={rect_poly.within(cw_l)}  via __geo_interface__ equals to_shapely()={rect_poly.equals(rect_via_geo)}")

    # 2. MultiPolygon: solve each component independently and compare exact areas
    mp = MultiPolygon([
        Polygon([(0, 0), (3, 0), (3, 2), (0, 2)]),          # area 6
        Polygon([(10, 0), (15, 0), (15, 3), (10, 3)]),    # area 15
    ])
    best_idx, best_mp = solve_multipolygon(mp)
    assert best_idx == 1 and best_mp.exact.area == 15
    print("\n=== 2. MultiPolygon per part ===")
    print(f"best part={best_idx}  exact area={best_mp.exact.area.as_fraction()}")

    # 3. Polygons with holes (#87) are explicitly rejected
    holed = Polygon(
        shell=[(0, 0), (10, 0), (10, 10), (0, 10)],
        holes=[[(3, 3), (3, 7), (7, 7), (7, 3)]],
    )
    hole_error = ""
    try:
        emr.largest_rectangle(holed)
    except ValueError as exc:
        hole_error = str(exc)
    assert "hole" in hole_error.lower()
    print("\n=== 3. Polygons with holes (#87) ===")
    print(f"rejected as expected: {hole_error}")

    # 4. Collinear vertices (#3, #83, #98):
    #    - Non-consecutive collinear vertices (e.g. a U-notch) are accepted directly.
    #    - Consecutive 180-degree vertices are rejected until stripped with simplify(0).
    u_notch = Polygon([(0, 0), (6, 0), (6, 4), (4, 4), (4, 2), (2, 2), (2, 4), (0, 4)])
    r_notch = emr.largest_rectangle(u_notch)
    assert r_notch is not None and r_notch.exact.area == 12

    straight_angle = Polygon([(0, 0), (2, 0), (4, 0), (4, 3), (0, 3)])
    straight_error = ""
    try:
        emr.largest_rectangle(straight_angle)
    except ValueError as exc:
        straight_error = str(exc)
    assert straight_error
    r_cleaned = solve_shapely_polygon(straight_angle, clean_collinear=True)
    assert r_cleaned is not None and r_cleaned.exact.area == 12
    print("\n=== 4. Collinear vertices (#3, #83, #98) ===")
    print(f"non-consecutive collinear U-notch solved directly: exact area={r_notch.exact.area.as_fraction()}")
    print(f"180-degree vertex rejected raw ({straight_error}), solved after simplify(0): exact area={r_cleaned.exact.area.as_fraction()}")

    return {
        "manual": r_manual,
        "direct": r_direct,
        "rect_poly": rect_poly,
        "multipolygon": (best_idx, best_mp),
        "hole_error": hole_error,
        "notch": r_notch,
        "cleaned": r_cleaned,
    }


if __name__ == "__main__":
    main()
