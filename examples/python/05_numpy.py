#!/usr/bin/env python3
"""Using exact_max_rectangle with NumPy (n, 2) coordinate arrays (#118).

Demonstrates:
- Passing (n, 2) NumPy arrays of int32, int64, float32, and float64 dtypes directly
- Exact comparison with NumPy scalar integers and floats
- Solving a batch of polygons stored as NumPy arrays
"""

from __future__ import annotations

from typing import Any

import numpy as np

import exact_max_rectangle as emr


def main() -> dict[str, Any]:
    # 1. Single (n, 2) array across integer and floating-point dtypes
    base = [[0, 0], [5, 0], [5, 2], [2, 2], [2, 4], [0, 4]]
    results_by_dtype: dict[str, emr.Rectangle] = {}
    print("=== 1. (n, 2) NumPy arrays across dtypes ===")
    for dtype in (np.int32, np.int64, np.float32, np.float64):
        arr = np.asarray(base, dtype=dtype)
        assert arr.ndim == 2 and arr.shape[1] == 2
        r = emr.largest_rectangle(arr)
        assert r is not None
        assert r.exact.area == np.int64(10)
        assert r.exact.area == np.float64(10.0)
        results_by_dtype[dtype.__name__] = r
        print(f"  dtype={dtype.__name__:>7s} shape={arr.shape} -> type={r.type}, exact area={r.exact.area.as_fraction()}")

    # 2. Rotated integer coordinates via a 3-4-5 similarity matrix (exact in int64 & float64)
    transform = np.array([[3, 4], [-4, 3]], dtype=np.int64)  # scales area by 25 exactly
    rotated = np.asarray(base, dtype=np.int64) @ transform
    r_rot = emr.largest_rectangle(rotated)
    assert r_rot is not None
    assert r_rot.exact.area == np.int64(250)
    print("\n=== 2. Exact integer 3-4-5 rotated NumPy polygon ===")
    print(f"type={r_rot.type}  exact area={r_rot.exact.area.as_fraction()} (25 x 10)")

    # 3. Extracting corners back to a NumPy (4, 2) float64 array
    corners_arr = np.asarray(r_rot.corners, dtype=np.float64)
    assert corners_arr.shape == (4, 2)
    print(f"corners array shape={corners_arr.shape}, dtype={corners_arr.dtype}")

    return {"by_dtype": results_by_dtype, "rotated": r_rot, "corners_arr": corners_arr}


if __name__ == "__main__":
    main()
