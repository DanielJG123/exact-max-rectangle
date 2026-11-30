"""Exact maximum-area inscribed rectangle in a simple polygon.

Wraps the exact C++17 Choi, Lee, and Ahn solver (FLINT qqbar / GMP exact arithmetic).
"""

from __future__ import annotations

from decimal import Decimal
from fractions import Fraction
import math
from typing import Iterable, Sequence, Tuple, Union

from . import _core
from ._core import ExactNumber, ExactRectangle, Rectangle

__version__ = "0.1.0"
__all__ = [
    "__version__",
    "ExactNumber",
    "ExactRectangle",
    "Rectangle",
    "largest_rectangle",
    "largest_rectangles",
    "largest_by_type",
]

Coord = Union[int, Fraction, float, Decimal]
PointLike = Sequence[Coord]


def _coerce_exact_number(other: object) -> ExactNumber | None:
    if isinstance(other, ExactNumber):
        return other
    if isinstance(other, bool):
        return None
    if isinstance(other, int):
        return ExactNumber._from_rational(str(other), "1")
    if isinstance(other, Fraction):
        return ExactNumber._from_rational(str(other.numerator), str(other.denominator))
    return None


def _exact_eq(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_exact_number(other)
    if rhs is None:
        return NotImplemented
    return ExactNumber._cmp(self, rhs) == 0


def _exact_lt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_exact_number(other)
    if rhs is None:
        return NotImplemented
    return ExactNumber._cmp(self, rhs) < 0


def _exact_le(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_exact_number(other)
    if rhs is None:
        return NotImplemented
    return ExactNumber._cmp(self, rhs) <= 0


def _exact_gt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_exact_number(other)
    if rhs is None:
        return NotImplemented
    return ExactNumber._cmp(self, rhs) > 0


def _exact_ge(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_exact_number(other)
    if rhs is None:
        return NotImplemented
    return ExactNumber._cmp(self, rhs) >= 0


# Attach exact rich comparison operators supporting ExactNumber, int, and Fraction.
ExactNumber.__eq__ = _exact_eq  # type: ignore[method-assign]
ExactNumber.__lt__ = _exact_lt  # type: ignore[method-assign]
ExactNumber.__le__ = _exact_le  # type: ignore[method-assign]
ExactNumber.__gt__ = _exact_gt  # type: ignore[method-assign]
ExactNumber.__ge__ = _exact_ge  # type: ignore[method-assign]


def _coord_to_rational_strs(value: object) -> Tuple[str, str]:
    if isinstance(value, bool):
        raise TypeError("polygon coordinates must be int, Fraction, Decimal, or float (not bool)")
    if isinstance(value, int):
        return (str(value), "1")
    if isinstance(value, Fraction):
        return (str(value.numerator), str(value.denominator))
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"polygon coordinate must be finite, got {value!r}")
        # Every finite IEEE-754 float is an exact dyadic rational; convert without rounding.
        frac = Fraction(value)
        return (str(frac.numerator), str(frac.denominator))
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError(f"polygon coordinate must be finite, got {value!r}")
        frac = Fraction(value)
        return (str(frac.numerator), str(frac.denominator))
    raise TypeError(
        f"unsupported coordinate type {type(value).__name__!r}; expected int, Fraction, Decimal, or float"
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
        Polygon vertices in boundary order (counterclockwise; clockwise rings are
        accepted and reversed). Coordinates may be ``int``, ``fractions.Fraction``,
        ``decimal.Decimal``, or ``float`` (converted exactly as dyadic rationals).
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
