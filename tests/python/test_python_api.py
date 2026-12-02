"""Tests for the exact_max_rectangle Python extension (issue #48)."""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
from importlib import metadata
import math
import numbers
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
    # Skewed hexagon whose optimal rectangle is tilted with a genuine irrational (degree >= 2) area.
    poly = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
    r = emr.largest_rectangle(poly)
    assert r is not None

    area = r.exact.area
    assert not area.is_rational and area.degree >= 2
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

    # Consecutive collinear (straight-angle) vertex rejected by SimplePolygon
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0, 0), (2, 0), (4, 0), (4, 3), (0, 3)])

    # Invalid threads
    with pytest.raises(ValueError):
        emr.largest_rectangle([(0, 0), (4, 0), (4, 3), (0, 3)], threads=-1)

    # Boolean coordinate rejected
    with pytest.raises(TypeError):
        emr.largest_rectangle([(True, 0), (4, 0), (4, 3), (0, 3)])


def test_nonconsecutive_collinear_vertices_succeed():
    # Issue #98: non-consecutive collinear vertices (axis-aligned U-notch) are accepted by
    # the public solver entry points and return the exact optimum (6x2 bottom bar, area 12).
    notch = [(0, 0), (6, 0), (6, 4), (4, 4), (4, 2), (2, 2), (2, 4), (0, 4)]
    r = emr.largest_rectangle(notch)
    assert r is not None
    assert r.exact.area == 12
    assert r.exact.area.as_fraction() == Fraction(12)
    by_type = emr.largest_by_type(notch)
    assert max(item.exact.area for item in by_type.values()) == 12


def test_very_large_integers_exceeding_python_str_digit_limit():
    # Square of side 10**2200 -> exact area 10**4400, exceeding Python's default 4,300-digit
    # int_max_str_digits limit. All C++/Python integer conversions use base-16 strings so both
    # inputs (>4,300 digits) and larger outputs work without ValueError.
    side = 10**2200
    expected_area = side * side  # 10**4400 (> 4,300 decimal digits)
    poly = [(0, 0), (side, 0), (side, side), (0, side)]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.exact.area.is_rational
    assert r.exact.area.as_fraction() == Fraction(expected_area, 1)
    assert r.exact.area == expected_area
    assert r.exact.area == Fraction(expected_area, 1)
    assert r.exact.area < expected_area + 1
    assert r.exact.area > expected_area - 1
    assert r.exact.area.minimal_polynomial == (-expected_area, 1)
    assert r.exact.area.isolating_interval() == (Fraction(expected_area, 1), Fraction(expected_area, 1))
    assert hash(r.exact.area) == hash(expected_area)

    # Also test signed coordinates whose inputs themselves exceed 4,300 decimal digits.
    shift = -(10**4500)
    shifted = [(shift, shift), (shift + side, shift), (shift + side, shift + side), (shift, shift + side)]
    rs = emr.largest_rectangle(shifted)
    assert rs is not None
    assert rs.exact.area.as_fraction() == Fraction(expected_area, 1)
    assert {c[0].as_fraction() for c in rs.exact.corners} == {Fraction(shift, 1), Fraction(shift + side, 1)}
    assert {c[1].as_fraction() for c in rs.exact.corners} == {Fraction(shift, 1), Fraction(shift + side, 1)}


def test_issue_127_convex_heptagon_exact_optimum():
    # Issue #127 / PR #131: F1 optimum with a corner pinned at a vertex of el or e2 has exact
    # area 361152/625 = 577.8432 (both original and mirrored orientations).
    heptagon = [(-18, 6), (-11, -12), (1, -13), (11, -12), (18, 12), (19, 17), (-5, 18)]
    expected = Fraction(361152, 625)
    for ring in (heptagon, [(-x, y) for x, y in heptagon]):
        r_pruned = emr.largest_rectangle(ring, threads=2)
        assert r_pruned is not None
        assert r_pruned.exact.area == expected
        assert r_pruned.exact.area.as_fraction() == expected
        by_type = emr.largest_by_type(ring)
        assert max(item.exact.area for item in by_type.values()) == expected


def test_version_matches_metadata():
    assert emr.__version__ == metadata.version("exact-max-rectangle")


def test_exact_number_hash_and_equality_across_solves():
    # Rational case: two separate solves must hash identically to each other and to int/Fraction/float.
    rect = [(0, 0), (4, 0), (4, 3), (0, 3)]
    r1 = emr.largest_rectangle(rect)
    r2 = emr.largest_rectangle(rect)
    assert r1 is not None and r2 is not None
    a1, a2 = r1.exact.area, r2.exact.area
    assert a1 == a2 == 12 == Fraction(12, 1) == 12.0
    assert hash(a1) == hash(a2) == hash(12) == hash(Fraction(12, 1)) == hash(12.0)
    assert len({a1, a2, 12, Fraction(12, 1), 12.0}) == 1
    assert {a1: "twelve"}[12] == "twelve"
    assert {12: "twelve"}[a2] == "twelve"

    # Tied optima deduplicate properly in sets/dicts.
    sym_l = [(0, 0), (5, 0), (5, 2), (2, 2), (2, 5), (0, 5)]
    tied_areas = {r.exact.area for r in emr.largest_rectangles(sym_l)}
    assert tied_areas == {10}

    # Irrational case: two separate solves produce distinct C++ objects that are equal and hash identically.
    irr_hex = [(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)]
    p1 = emr.largest_rectangle(irr_hex)
    p2 = emr.largest_rectangle(irr_hex)
    assert p1 is not None and p2 is not None
    pa1, pa2 = p1.exact.area, p2.exact.area
    assert not pa1.is_rational and pa1.degree >= 2
    assert pa1 == pa2
    assert hash(pa1) == hash(pa2)
    assert len({pa1, pa2}) == 1
    assert {pa1: "ok"}[pa2] == "ok"


def test_float_comparisons_exact():
    r = emr.largest_rectangle([(0, 0), (4, 0), (4, 3), (0, 3)])
    assert r is not None
    a = r.exact.area
    assert a == 12.0
    assert a < 12.5
    assert a <= 12.0
    assert a > 11.5
    assert a >= 12.0
    assert a < float("inf")
    assert a > float("-inf")
    assert not (a == float("inf"))
    assert not (a == float("nan"))
    assert not (a < float("nan"))
    assert not (a <= float("nan"))
    assert not (a > float("nan"))
    assert not (a >= float("nan"))

    # Irrational area vs float bounds.
    p = emr.largest_rectangle([(0, 0), (4, 1), (6, 4), (3, 7), (-1, 5), (-2, 2)])
    assert p is not None
    assert not p.exact.area.is_rational
    lo, hi = p.exact.area.isolating_interval(bits=80)
    assert float(lo) - 1e-12 < p.exact.area < float(hi) + 1e-12


def test_numbers_abc_integral_and_rational():
    class CustomInt(numbers.Integral):
        def __init__(self, v: int) -> None:
            self._v = int(v)

        def __int__(self) -> int:
            return self._v

        __index__ = __int__

        def __trunc__(self) -> int:
            return self._v

        def __floor__(self) -> int:
            return self._v

        def __ceil__(self) -> int:
            return self._v

        def __round__(self, ndigits=None):
            return self._v

        def __add__(self, other):
            return self._v + other

        def __radd__(self, other):
            return other + self._v

        def __neg__(self):
            return -self._v

        def __pos__(self):
            return +self._v

        def __mul__(self, other):
            return self._v * other

        def __rmul__(self, other):
            return other * self._v

        def __truediv__(self, other):
            return self._v / other

        def __rtruediv__(self, other):
            return other / self._v

        def __pow__(self, exponent, modulus=None):
            return pow(self._v, exponent, modulus)

        def __rpow__(self, base):
            return base ** self._v

        def __floordiv__(self, other):
            return self._v // other

        def __rfloordiv__(self, other):
            return other // self._v

        def __mod__(self, other):
            return self._v % other

        def __rmod__(self, other):
            return other % self._v

        def __lt__(self, other):
            return self._v < other

        def __le__(self, other):
            return self._v <= other

        def __eq__(self, other):
            return self._v == other

        def __abs__(self):
            return abs(self._v)

        def __lshift__(self, other):
            return self._v << other

        def __rlshift__(self, other):
            return other << self._v

        def __rshift__(self, other):
            return self._v >> other

        def __rrshift__(self, other):
            return other >> self._v

        def __and__(self, other):
            return self._v & other

        def __rand__(self, other):
            return other & self._v

        def __xor__(self, other):
            return self._v ^ other

        def __rxor__(self, other):
            return other ^ self._v

        def __or__(self, other):
            return self._v | other

        def __ror__(self, other):
            return other | self._v

        def __invert__(self):
            return ~self._v

    poly = [(CustomInt(0), CustomInt(0)), (CustomInt(4), CustomInt(0)), (CustomInt(4), CustomInt(3)), (CustomInt(0), CustomInt(3))]
    r = emr.largest_rectangle(poly)
    assert r is not None
    assert r.exact.area == CustomInt(12)


def test_numpy_array_inputs():
    np = pytest.importorskip("numpy")
    for dtype in (np.int64, np.int32, np.float64, np.float32):
        arr = np.array([[0, 0], [4, 0], [4, 3], [0, 3]], dtype=dtype)
        r = emr.largest_rectangle(arr)
        assert r is not None
        assert r.exact.area == 12
        assert r.exact.area == np.int64(12)


def test_general_corpus_smoke_matches_cpp():
    # Smoke cases from tools/general_corpus.py --tier smoke paired with C++ choi_benchmark
    # reference outputs (type, exact rational area when rational, and double-precision area).
    cases = [
        ("g1-axis-rect", [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)], "F", Fraction(12), 12.0),
        ("g1-axis-L", [(0.0, 0.0), (5.0, 0.0), (5.0, 2.0), (2.0, 2.0), (2.0, 5.0), (0.0, 5.0)], "D", Fraction(10), 10.0),
        ("g1-square-notch", [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (3.0, 3.0), (3.0, 4.0), (0.0, 4.0)], "D", Fraction(12), 12.0),
        ("g1-oblique-L", [(0.0, 0.0), (15.0, 20.0), (7.0, 26.0), (-2.0, 14.0), (-14.0, 23.0), (-20.0, 15.0)], "D", Fraction(250), 250.0),
        (
            "g1-corridor",
            [
                (-0.01020667243640807, -0.012570145950004143),
                (2.029847245728335, -0.01512223605620451),
                (1.983453461319064, 0.7784594403421335),
                (4.010416134701565, 0.8649227823430145),
                (3.952168677748917, 0.03150660000932337),
                (5.953319128533546, -0.036843649343859954),
                (5.996056361104677, 2.0132419075933066),
                (4.012978438445159, 2.0126863519930627),
                (3.9828457529177497, 1.272233445000982),
                (1.9548673686983615, 1.1964455507638607),
                (1.9664272394343905, 1.9845295924644994),
                (0.010555151348364898, 2.041801370661122),
            ],
            "D",
            None,
            3.9050235698879483,
        ),
        ("g1-scale-tiny", [(0.0, 0.0), (4e-9, 0.0), (4e-9, 3e-9), (0.0, 3e-9)], "F", Fraction(4e-9) * Fraction(3e-9), 1.2e-17),
        ("g1-scale-huge", [(0.0, 0.0), (4e9, 0.0), (4e9, 3e9), (0.0, 3e9)], "F", Fraction(12 * 10**18), 1.2e19),
        ("g1-near-collinear", [(0.0, 0.0), (2.0, 1e-9), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)], "D", Fraction(4) * (Fraction(3) - Fraction(1e-9)), 11.999999996),
    ]
    for name, ring, expected_type, expected_exact, expected_approx in cases:
        r = emr.largest_rectangle(ring, threads=2)
        assert r is not None, name
        assert r.type == expected_type, f"{name}: got type {r.type}, expected {expected_type}"
        assert r.area == pytest.approx(expected_approx, rel=1e-12), name
        if expected_exact is not None:
            assert r.exact.area == expected_exact, name
            assert r.exact.area.as_fraction() == expected_exact, name
