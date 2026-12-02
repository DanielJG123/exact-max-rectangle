"""Exact maximum-area inscribed rectangle in a simple polygon.

Wraps the exact C++17 Choi, Lee, and Ahn solver (FLINT qqbar / GMP exact arithmetic).
"""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
from importlib import metadata as _metadata
import math
import numbers
import operator
from typing import Iterable, Sequence, Tuple, Union

from . import _core
from ._core import ExactNumber, ExactRectangle, Rectangle

try:
    __version__ = _metadata.version("exact-max-rectangle")
except _metadata.PackageNotFoundError:  # pragma: no cover - uninstalled source tree
    __version__ = "0.0.0+unknown"

__all__ = [
    "__version__",
    "ExactNumber",
    "ExactRectangle",
    "Rectangle",
    "largest_rectangle",
    "largest_rectangles",
    "largest_by_type",
]

Coord = Union[numbers.Integral, numbers.Rational, numbers.Real, Decimal]
PointLike = Sequence[Coord]


def _int_to_hex(value: int) -> str:
    """Format an int in base 16 (linear-time, exempt from sys.int_max_str_digits)."""
    return format(value, "x")


def _coerce_finite_exact(other: object) -> ExactNumber | None:
    """Coerce an exact or finite real Python number to ExactNumber, or return None."""
    if isinstance(other, ExactNumber):
        return other
    if isinstance(other, bool):
        return None
    if isinstance(other, numbers.Integral):
        return ExactNumber._from_rational(_int_to_hex(operator.index(other)), "1")
    if isinstance(other, numbers.Rational):
        return ExactNumber._from_rational(_int_to_hex(int(other.numerator)), _int_to_hex(int(other.denominator)))
    if isinstance(other, Decimal):
        if not other.is_finite():
            return None
        frac = Fraction(other)
        return ExactNumber._from_rational(_int_to_hex(frac.numerator), _int_to_hex(frac.denominator))
    if isinstance(other, (float, numbers.Real)):
        fval = float(other)
        if not math.isfinite(fval):
            return None
        frac = Fraction(fval)
        return ExactNumber._from_rational(_int_to_hex(frac.numerator), _int_to_hex(frac.denominator))
    return None


def _nonfinite_float(other: object) -> float | None:
    if isinstance(other, bool):
        return None
    if isinstance(other, Decimal):
        if other.is_nan():
            return math.nan
        if other.is_infinite():
            return math.inf if other > 0 else -math.inf
        return None
    if isinstance(other, (float, numbers.Real)) and not isinstance(
        other, (numbers.Integral, numbers.Rational)
    ):
        fval = float(other)
        if not math.isfinite(fval):
            return fval
    return None


def _exact_eq(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_finite_exact(other)
    if rhs is not None:
        return ExactNumber._cmp(self, rhs) == 0
    if _nonfinite_float(other) is not None:
        return False
    return NotImplemented


def _exact_lt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_finite_exact(other)
    if rhs is not None:
        return ExactNumber._cmp(self, rhs) < 0
    nf = _nonfinite_float(other)
    if nf is not None:
        return False if math.isnan(nf) else nf > 0
    return NotImplemented


def _exact_le(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_finite_exact(other)
    if rhs is not None:
        return ExactNumber._cmp(self, rhs) <= 0
    nf = _nonfinite_float(other)
    if nf is not None:
        return False if math.isnan(nf) else nf > 0
    return NotImplemented


def _exact_gt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_finite_exact(other)
    if rhs is not None:
        return ExactNumber._cmp(self, rhs) > 0
    nf = _nonfinite_float(other)
    if nf is not None:
        return False if math.isnan(nf) else nf < 0
    return NotImplemented


def _exact_ge(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_finite_exact(other)
    if rhs is not None:
        return ExactNumber._cmp(self, rhs) >= 0
    nf = _nonfinite_float(other)
    if nf is not None:
        return False if math.isnan(nf) else nf < 0
    return NotImplemented


def _exact_hash(self: ExactNumber) -> int:
    # Rationals share Python's numeric hash contract with int, Fraction, and finite float;
    # irrationals hash canonically by (minimal_polynomial, real_root_index) across solves.
    if self.is_rational:
        return hash(self.as_fraction())
    return hash((self.minimal_polynomial, self._real_root_index()))


# Attach exact rich comparison and consistent hash operators.
ExactNumber.__eq__ = _exact_eq  # type: ignore[method-assign]
ExactNumber.__lt__ = _exact_lt  # type: ignore[method-assign]
ExactNumber.__le__ = _exact_le  # type: ignore[method-assign]
ExactNumber.__gt__ = _exact_gt  # type: ignore[method-assign]
ExactNumber.__ge__ = _exact_ge  # type: ignore[method-assign]
ExactNumber.__hash__ = _exact_hash  # type: ignore[method-assign]


def _coord_to_rational_strs(value: object) -> Tuple[str, str]:
    if isinstance(value, bool):
        raise TypeError("polygon coordinates must be real numbers (not bool)")
    if isinstance(value, numbers.Integral):
        return (_int_to_hex(operator.index(value)), "1")
    if isinstance(value, numbers.Rational):
        return (_int_to_hex(int(value.numerator)), _int_to_hex(int(value.denominator)))
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"polygon coordinate must be finite, got {value!r}")
        frac = Fraction(value)
        return (_int_to_hex(frac.numerator), _int_to_hex(frac.denominator))
    if isinstance(value, (float, numbers.Real)):
        fval = float(value)
        if not math.isfinite(fval):
            raise ValueError(f"polygon coordinate must be finite, got {value!r}")
        # Every finite IEEE-754 float (including np.float32/np.float64) is an exact dyadic rational.
        frac = Fraction(fval)
        return (_int_to_hex(frac.numerator), _int_to_hex(frac.denominator))
    raise TypeError(
        f"unsupported coordinate type {type(value).__name__!r}; "
        "expected Integral, Rational, Decimal, or float"
    )


def _convert_polygon(vertices: Iterable[PointLike]) -> list[Tuple[Tuple[str, str], Tuple[str, str]]]:
    raw: list[Tuple[Tuple[str, str], Tuple[str, str]]] = []
    for pt in vertices:
        try:
            x, y = pt
        except (TypeError, ValueError) as exc:
            raise ValueError("each vertex must be a 2-element (x, y) pair") from exc
        raw.append((_coord_to_rational_strs(x), _coord_to_rational_strs(y)))
    if len(raw) < 3:
        raise ValueError("polygon must have at least 3 vertices")
    return raw


def largest_rectangle(vertices: Iterable[PointLike], threads: int = 1) -> Rectangle | None:
    """Return the exact largest-area rectangle inscribed in a simple polygon.

    Parameters
    ----------
    vertices : iterable of (x, y) pairs
        Simple polygon vertices in boundary order (counterclockwise; clockwise rings are
        accepted and reversed). Non-consecutive collinear vertices are accepted; non-simple
        polygons, zero-area polygons, consecutive collinear (straight-angle) vertices, and
        non-finite coordinates raise ``ValueError``. Coordinates may be ``numbers.Integral``
        (e.g. ``int``, ``numpy.int64``), ``numbers.Rational`` (e.g. ``fractions.Fraction``),
        ``decimal.Decimal``, or ``float`` / ``numbers.Real`` (converted exactly as dyadic
        rationals).
    threads : int, default 1
        Number of solver threads (``0`` uses all hardware threads).

    Returns
    -------
    Rectangle or None
        The first globally largest rectangle in canonical order.
    """
    return _core._largest_rectangle(_convert_polygon(vertices), threads)


def largest_rectangles(vertices: Iterable[PointLike], threads: int = 1) -> list[Rectangle]:
    """Return every distinct globally largest rectangle in canonical order (exact ties)."""
    return _core._largest_rectangles(_convert_polygon(vertices), threads)


def largest_by_type(vertices: Iterable[PointLike]) -> dict[str, Rectangle]:
    """Return the largest rectangle of each paper type ('A', 'B1', ..., 'F') present in P."""
    return _core._largest_by_type(_convert_polygon(vertices))
