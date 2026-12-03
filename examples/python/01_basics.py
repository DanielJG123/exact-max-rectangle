#!/usr/bin/env python3
"""Basic usage of exact_max_rectangle (#118).

Demonstrates:
- largest_rectangle(), largest_rectangles() (exact ties), largest_by_type(), threads=
- Exact algebraic results: minimal_polynomial, isolating_interval(), decimal(50)
- Exact float vs Fraction / Decimal input semantics
"""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
from typing import Any

import exact_max_rectangle as emr


def main() -> dict[str, Any]:
    # 1. Single largest rectangle (exact rational optimum)
    trapezoid = [(0, 0), (4, 0), (4, 3), (1, 3)]
    rect = emr.largest_rectangle(trapezoid)
    assert rect is not None
    print("=== 1. Basic solve (trapezoid) ===")
    print(f"type={rect.type}  area={rect.area:.6f}  exact={rect.exact.area.as_fraction()}  angle={rect.angle:.4f} rad")
    print(f"corners={rect.corners}")

    # 2. Exact ties: every distinct globally largest rectangle in canonical order
    sym_l = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)]
    ties = emr.largest_rectangles(sym_l)
    print("\n=== 2. Exact ties (symmetric L-shape) ===")
    print(f"found {len(ties)} tied largest rectangles (area = {ties[0].exact.area.as_fraction()}):")
    for idx, t in enumerate(ties):
        print(f"  [{idx}] type={t.type} corners={t.corners}")

    # 3. Largest rectangle of each paper type (A..F) and multi-threaded pruned solve
    l_shape = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 4), (0, 4)]
    by_type = emr.largest_by_type(l_shape)
    mt = emr.largest_rectangle(l_shape, threads=4)
    assert mt is not None
    print("\n=== 3. largest_by_type & multi-threaded solve ===")
    for name, item in sorted(by_type.items()):
        print(f"  type {name:>2s}: area={item.area:.6f} (exact degree={item.exact.area.degree})")
    print(f"  largest_rectangle(..., threads=4): type={mt.type}, exact area={mt.exact.area.as_fraction()}")

    # 4. Genuine irrational algebraic optimum (degree >= 2)
    skewed_hex = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
    irr = emr.largest_rectangle(skewed_hex)
    assert irr is not None
    area = irr.exact.area
    lo, hi = area.isolating_interval(bits=80)
    dec50 = area.decimal(50)
    print("\n=== 4. Exact algebraic number (skewed hexagon) ===")
    print(f"type={irr.type}  degree={area.degree}  is_rational={area.is_rational}")
    print(f"minimal_polynomial (c_0..c_d) = {area.minimal_polynomial}")
    print(f"isolating_interval(80) = ({lo}, {hi})")
    print(f"  width = {float(hi - lo):.3e}")
    print(f"decimal(50) = {dec50}")

    # 5. Float vs Fraction / Decimal input semantics:
    #    binary64 0.1 is 3602879701896397 / 2**55, never silently rounded to 1/10.
    r_float = emr.largest_rectangle([(0.0, 0.0), (0.1, 0.0), (0.1, 0.2), (0.0, 0.2)])
    r_frac = emr.largest_rectangle(
        [(0, 0), (Fraction(1, 10), 0), (Fraction(1, 10), Fraction(1, 5)), (0, Fraction(1, 5))]
    )
    r_dec = emr.largest_rectangle(
        [(0, 0), (Decimal("0.1"), 0), (Decimal("0.1"), Decimal("0.2")), (0, Decimal("0.2"))]
    )
    assert r_float is not None and r_frac is not None and r_dec is not None
    print("\n=== 5. Float vs Fraction / Decimal exact input semantics ===")
    print(f"float(0.1) x float(0.2)       -> {r_float.exact.area.as_fraction()}")
    print(f"Fraction(1,10) x Fraction(1,5)-> {r_frac.exact.area.as_fraction()}")
    print(f"Decimal('0.1') x Decimal('0.2')-> {r_dec.exact.area.as_fraction()}")
    print(f"float area == Fraction area?     {r_float.exact.area == r_frac.exact.area}")

    return {
        "trapezoid": rect,
        "ties": ties,
        "by_type": by_type,
        "multithreaded": mt,
        "irrational": irr,
        "float_vs_fraction": (r_float, r_frac, r_dec),
    }


if __name__ == "__main__":
    main()
