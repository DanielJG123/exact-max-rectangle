"""Tests for the exact_max_rectangle Python extension (issue #48)."""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import math
import pytest

import exact_max_rectangle as emr


def _eval_poly(coeffs: tuple[int, ...], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def test_axis_rectangle_exact():
    poly = [(0, 0), (4, 0), (4, 3), (0, 3)]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.type == "F"
    assert r.area == pytest.approx(12.0, rel=1e-12)
    assert r.angle == pytest.approx(0.0, abs=1e-12)
    assert len(r.corners) == 4

    assert r.exact.area == 12
    assert r.exact.area == Fraction(12, 1)
    assert r.exact.area.is_rational
    assert r.exact.area.degree == 1
    assert r.exact.area.as_fraction() == Fraction(12)
    assert r.exact.area.minimal_polynomial == (-12, 1)
    assert r.exact.area.isolating_interval() == (Fraction(12), Fraction(12))
    assert Decimal(r.exact.area.decimal(20)) == Decimal(12)
    assert float(r.exact.area) == 12.0


def test_trapezoid_from_issue_example():
    poly = [(0, 0), (4, 0), (4, 3), (1, 3)]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.type in {"A", "B1", "B2", "B3", "C", "D", "E", "F"}
    assert r.exact.area == 9
    assert r.exact.area.as_fraction() == Fraction(9)
    assert 0.0 <= r.angle < math.pi / 2


def test_l_shape_and_largest_by_type():
    # Non-convex L-shape: 5x2 bottom wing (area 10) vs 2x4 left wing (area 8).
    poly = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 4), (0, 4)]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.exact.area == 10

    by_type = emr.largest_by_type(poly)
    assert isinstance(by_type, dict)
    assert r.type in by_type
    assert by_type[r.type].exact.area == r.exact.area
    best_from_types = max(by_type.values(), key=lambda item: item.exact.area)
    assert best_from_types.exact.area == r.exact.area


def test_exact_ties_canonical_order():
    # Symmetric L-shape in general position: two distinct largest rectangles of exact area 10 (5x2 and 2x5).
    poly = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)]
    all_opt = emr.largest_rectangles(poly)
    assert len(all_opt) == 2
    assert all(r.exact.area == 10 for r in all_opt)
    assert all_opt[0].exact.corners != all_opt[1].exact.corners

    first = emr.largest_rectangle(poly)
    assert first is not None
    assert first.exact.area == all_opt[0].exact.area
    assert first.exact.corners == all_opt[0].exact.corners


def test_irrational_algebraic_number_exactness():
    # Skewed pentagon whose optimal rectangle is tilted with an irrational algebraic area.
    poly = [(0, 0), (5, 1), (4, 5), (1, 4), (-1, 2)]
    r = emr.largest_rectangle(poly)
    assert r is not None

    area = r.exact.area
    poly_coeffs = area.minimal_polynomial
    assert len(poly_coeffs) == area.degree + 1
    assert poly_coeffs[-1] > 0

    lo, hi = area.isolating_interval(bits=80)
    assert isinstance(lo, Fraction) and isinstance(hi, Fraction)
    assert lo <= area <= hi
    if not area.is_rational:
        assert lo < area < hi
        # Opposite signs at isolating endpoints certify the root lies in (lo, hi).
        v_lo = _eval_poly(poly_coeffs, lo)
        v_hi = _eval_poly(poly_coeffs, hi)
        assert v_lo * v_hi < 0
        with pytest.raises(ValueError):
            area.as_fraction()

    dec50 = area.decimal(50)
    dec_val = Decimal(dec50)
    mid_dec = Decimal(lo.numerator) / Decimal(lo.denominator)
    assert abs(dec_val - mid_dec) < Decimal("1e-20")

    # Verify exact corners form a true rectangle matching area (float cross-check).
    c = r.corners
    dx0, dy0 = c[1][0] - c[0][0], c[1][1] - c[0][1]
    dx1, dy1 = c[2][0] - c[1][0], c[2][1] - c[1][1]
    assert dx0 * dx1 + dy0 * dy1 == pytest.approx(0.0, abs=1e-11)
    assert math.hypot(dx0, dy0) * math.hypot(dx1, dy1) == pytest.approx(r.area, rel=1e-12)


def test_float_and_fraction_exact_semantics():
    # Float 0.1 is converted as its exact IEEE-754 dyadic rational Fraction(0.1), never rounded.
    f01 = Fraction(0.1)
    f02 = Fraction(0.2)
    r_float = emr.largest_rectangle([(0.0, 0.0), (0.1, 0.0), (0.1, 0.2), (0.0, 0.2)])
    r_frac = emr.largest_rectangle([(0, 0), (Fraction(1, 10), 0), (Fraction(1, 10), Fraction(1, 5)), (0, Fraction(1, 5))])
    r_dec = emr.largest_rectangle([(0, 0), (Decimal("0.1"), 0), (Decimal("0.1"), Decimal("0.2")), (0, Decimal("0.2"))])

    assert r_float is not None and r_frac is not None and r_dec is not None
    assert r_float.exact.area.as_fraction() == f01 * f02
    assert r_frac.exact.area.as_fraction() == Fraction(1, 50)
    assert r_dec.exact.area.as_fraction() == Fraction(1, 50)
    assert r_float.exact.area != r_frac.exact.area  # proves no silent decimal rounding


def test_large_integer_coordinates():
    big = 10**25
    poly = [(0, 0), (4 * big, 0), (4 * big, 3 * big), (0, 3 * big)]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.exact.area == 12 * big * big


def test_clockwise_input_matches_counterclockwise():
    ccw = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 4), (0, 4)]
    cw = list(reversed(ccw))
    r_ccw = emr.largest_rectangle(ccw)
    r_cw = emr.largest_rectangle(cw)
    assert r_ccw is not None and r_cw is not None
    assert r_ccw.exact.area == r_cw.exact.area
    assert r_ccw.exact.corners == r_cw.exact.corners


def test_threads_parameter():
    poly = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 4), (0, 4)]
    r1 = emr.largest_rectangle(poly, threads=1)
    r4 = emr.largest_rectangle(poly, threads=4)
    r0 = emr.largest_rectangle(poly, threads=0)
    assert r1 is not None and r4 is not None and r0 is not None
    assert r1.exact.area == r4.exact.area == r0.exact.area
    assert r1.exact.corners == r4.exact.corners == r0.exact.corners


def test_error_handling():
    # Self-intersecting bowtie
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0, 0), (2, 2), (2, 0), (0, 2)])

    # Fewer than 3 vertices
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0, 0), (1, 1)])

    # Non-finite float
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0.0, 0.0), (float("nan"), 0.0), (1.0, 1.0)])
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0.0, 0.0), (float("inf"), 0.0), (1.0, 1.0)])

    # Collinear non-consecutive vertices (rejected while general-position guard is active)
    with pytest.raises(ValueError, match="collinear"):
        emr.largest_rectangle([(0, 0), (6, 0), (6, 4), (4, 4), (4, 2), (2, 2), (2, 4), (0, 4)])

    # Invalid threads
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0, 0), (4, 0), (4, 3), (0, 3)], threads=-1)

    # Boolean coordinate rejected
    with pytest.raises(TypeError):
        emr.largest_rectangle([(True, 0), (4, 0), (4, 3), (0, 3)])
