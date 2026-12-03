#!/usr/bin/env python3
"""Using exact_max_rectangle with GeoPandas and GeoJSON (#118).

Demonstrates:
- Loading a GeoJSON FeatureCollection of floor plans into a GeoDataFrame
- Projecting from geographic degrees (EPSG:4326) to a metric planar CRS (UTM) before solving,
  since the solver operates in planar Cartesian coordinates
- Adding max-rectangle area, type, and geometry columns using __geo_interface__ / to_shapely()
- Exporting the resulting rectangles back to GeoJSON
"""

from __future__ import annotations

import json
from typing import Any

import geopandas as gpd
from shapely.geometry import shape

import exact_max_rectangle as emr

# Three small floor-plan polygons in WGS84 lon/lat (EPSG:4326) near London (UTM zone 30N).
SAMPLE_GEOJSON: dict[str, Any] = {
    "type": "FeatureCollection",
    "features": [
        {
            "type": "Feature",
            "properties": {"name": "studio-rect"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [-0.12780, 51.50740],
                    [-0.12750, 51.50740],
                    [-0.12750, 51.50755],
                    [-0.12780, 51.50755],
                    [-0.12780, 51.50740],
                ]],
            },
        },
        {
            "type": "Feature",
            "properties": {"name": "wing-l-plan"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [-0.12740, 51.50740],
                    [-0.12700, 51.50740],
                    [-0.12700, 51.50750],
                    [-0.12722, 51.50750],
                    [-0.12722, 51.50765],
                    [-0.12740, 51.50765],
                    [-0.12740, 51.50740],
                ]],
            },
        },
        {
            "type": "Feature",
            "properties": {"name": "courtyard-u"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[
                    [-0.12690, 51.50740],
                    [-0.12645, 51.50740],
                    [-0.12645, 51.50762],
                    [-0.12660, 51.50762],
                    [-0.12660, 51.50752],
                    [-0.12675, 51.50752],
                    [-0.12675, 51.50762],
                    [-0.12690, 51.50762],
                    [-0.12690, 51.50740],
                ]],
            },
        },
    ],
}


def run_on_geodataframe(gdf_wgs84: gpd.GeoDataFrame) -> tuple[gpd.GeoDataFrame, dict[str, Any]]:
    """Project a WGS84 GeoDataFrame of floor plans to a metric UTM CRS and compute largest rectangles."""
    # IMPORTANT: exact_max_rectangle works in planar Cartesian coordinates.
    # Geographic coordinates (longitude/latitude degrees in EPSG:4326) distort angles and areas;
    # always project to an appropriate local metric CRS (e.g. UTM) first.
    utm_crs = gdf_wgs84.estimate_utm_crs()
    projected = gdf_wgs84.to_crs(utm_crs).copy()

    areas: list[float] = []
    types: list[str] = []
    exact_decimals: list[str] = []
    rect_geoms = []
    rect_features: list[dict[str, Any]] = []

    for row in projected.itertuples():
        # Shapely polygons pass straight into largest_rectangle() via __geo_interface__.
        r = emr.largest_rectangle(row.geometry)
        assert r is not None
        areas.append(r.area)
        types.append(r.type)
        exact_decimals.append(r.exact.area.decimal(15))
        # Results drop straight into Shapely / GeoJSON via __geo_interface__.
        rect_geoms.append(shape(r))
        rect_features.append({
            "type": "Feature",
            "properties": {
                "name": row.name,
                "max_rect_type": r.type,
                "max_rect_area_m2": r.area,
            },
            "geometry": r.__geo_interface__,
        })

    projected["floor_area_m2"] = projected.geometry.area
    projected["max_rect_area_m2"] = areas
    projected["max_rect_type"] = types
    projected["max_rect_exact_m2"] = exact_decimals
    projected["fill_ratio"] = projected["max_rect_area_m2"] / projected["floor_area_m2"]
    projected["max_rect_geom"] = gpd.GeoSeries(rect_geoms, crs=utm_crs, index=projected.index)

    out_geojson = {"type": "FeatureCollection", "features": rect_features}
    return projected, out_geojson


def main() -> tuple[gpd.GeoDataFrame, str]:
    gdf = gpd.GeoDataFrame.from_features(SAMPLE_GEOJSON["features"], crs="EPSG:4326")
    result, out_geojson = run_on_geodataframe(gdf)
    geojson_text = json.dumps(out_geojson, indent=2)

    print(f"Projected CRS: {result.crs}")
    cols = ["name", "floor_area_m2", "max_rect_area_m2", "max_rect_type", "fill_ratio"]
    print(result[cols].to_string(index=False))
    print(f"\nExported GeoJSON FeatureCollection with {len(out_geojson['features'])} rectangles ({len(geojson_text)} bytes).")
    return result, geojson_text


if __name__ == "__main__":
    main()
