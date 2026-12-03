"""Exact maximum-area inscribed rectangle in a simple polygon.

Wraps the exact C++17 Choi, Lee, and Ahn solver (FLINT qqbar / GMP exact arithmetic).
"""

from __future__ import annotations

from collections.abc import Mapping
from decimal import Decimal
from fractions import Fraction
from importlib import metadata as _metadata
import math
import numbers
import operator
from typing import Any, Iterable, Sequence, Tuple, Union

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
PolygonInput = Union[Iterable[PointLike], Any]


def _int_to_hex(value: int) -> str:
    """Format an int in base 16 (linear-time, exempt from sys.int_max_str_digits)."""
    return format(value, "x")


class _NonFiniteValue(Exception):
    def __init__(self, value: float) -> None:
        self.value = value


def _exact_integer_ratio(value: object) -> Tuple[int, int] | None:
    """Recover an exact (numerator, denominator) integer pair without rounding to binary64.

    Supports Integral, Rational, Decimal, and float/Real types that expose ``as_integer_ratio()``.
    Raises ``_NonFiniteValue`` for non-finite values of supported types, and returns ``None``
    for unsupported types (including ``numbers.Real`` types without ``as_integer_ratio()``).
    """
    if isinstance(value, bool):
        return None
    if isinstance(value, numbers.Integral):
        return (operator.index(value), 1)
    if isinstance(value, numbers.Rational):
        num = operator.index(value.numerator)
        den = operator.index(value.denominator)
        if den == 0:
            raise ValueError("rational coordinate denominator must be nonzero")
        return (num, den)
    if isinstance(value, Decimal):
        if value.is_nan():
            raise _NonFiniteValue(math.nan)
        if value.is_infinite():
            raise _NonFiniteValue(math.inf if value > 0 else -math.inf)
        return value.as_integer_ratio()
    if isinstance(value, (float, numbers.Real)):
        as_ratio = getattr(value, "as_integer_ratio", None)
        if not callable(as_ratio):
            return None
        try:
            ratio = as_ratio()
        except ValueError as exc:
            try:
                is_nan = bool(value != value)
            except TypeError:
                is_nan = False
            if is_nan:
                raise _NonFiniteValue(math.nan) from exc
            return None
        except OverflowError as exc:
            try:
                is_pos = bool(value > 0)
            except TypeError:
                is_pos = False
            raise _NonFiniteValue(math.inf if is_pos else -math.inf) from exc
        try:
            raw_num, raw_den = ratio
            if isinstance(raw_num, bool) or isinstance(raw_den, bool):
                return None
            num = operator.index(raw_num)
            den = operator.index(raw_den)
        except (TypeError, ValueError):
            return None
        if den <= 0:
            raise ValueError("as_integer_ratio() denominator must be positive")
        return (num, den)
    return None


def _coerce_operand(other: object) -> ExactNumber | float | None:
    """Coerce a comparison operand to ExactNumber, non-finite float, or None (NotImplemented)."""
    if isinstance(other, ExactNumber):
        return other
    try:
        ratio = _exact_integer_ratio(other)
    except _NonFiniteValue as exc:
        return exc.value
    if ratio is None:
        return None
    return ExactNumber._from_rational(_int_to_hex(ratio[0]), _int_to_hex(ratio[1]))


def _exact_eq(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_operand(other)
    if isinstance(rhs, ExactNumber):
        return ExactNumber._cmp(self, rhs) == 0
    if isinstance(rhs, float):
        return False
    return NotImplemented


def _exact_lt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_operand(other)
    if isinstance(rhs, ExactNumber):
        return ExactNumber._cmp(self, rhs) < 0
    if isinstance(rhs, float):
        return False if math.isnan(rhs) else rhs > 0
    return NotImplemented


def _exact_le(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_operand(other)
    if isinstance(rhs, ExactNumber):
        return ExactNumber._cmp(self, rhs) <= 0
    if isinstance(rhs, float):
        return False if math.isnan(rhs) else rhs > 0
    return NotImplemented


def _exact_gt(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_operand(other)
    if isinstance(rhs, ExactNumber):
        return ExactNumber._cmp(self, rhs) > 0
    if isinstance(rhs, float):
        return False if math.isnan(rhs) else rhs < 0
    return NotImplemented


def _exact_ge(self: ExactNumber, other: object) -> bool:
    rhs = _coerce_operand(other)
    if isinstance(rhs, ExactNumber):
        return ExactNumber._cmp(self, rhs) >= 0
    if isinstance(rhs, float):
        return False if math.isnan(rhs) else rhs < 0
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


def _rect_export_corners(rectangle: Rectangle) -> tuple[tuple[float, float], ...]:
    corners = rectangle.corners
    if any(not math.isfinite(coord) for corner in corners for coord in corner):
        raise ValueError("rectangle coordinates are not finite in float64. Use r.exact for exact coordinates.")

    # Test the rounded geometry exactly so that the turn calculation itself cannot
    # overflow, underflow, or lose a small turn between large coordinates.
    points = [(Fraction(x), Fraction(y)) for x, y in corners]
    for i, (bx, by) in enumerate(points):
        ax, ay = points[i - 1]
        cx, cy = points[(i + 1) % len(points)]
        if (bx - ax) * (cy - by) <= (by - ay) * (cx - bx):
            raise ValueError("rectangle corners do not form a valid polygon in float64. Use r.exact for exact coordinates.")
    return corners


def _rect_geo_interface(self: Rectangle) -> dict[str, Any]:
    """Return a closed Polygon mapping in the input coordinate system.

    Raises ValueError if the float64 corners are non-finite or fail to form a valid polygon.
    """
    ring = _rect_export_corners(self)
    return {"type": "Polygon", "coordinates": ((*ring, ring[0]),)}


def _rect_to_shapely(self: Rectangle) -> Any:
    """Return a ``shapely.Polygon`` of this rectangle's double-precision corners.

    Requires the optional ``shapely`` package (``pip install exact-max-rectangle[examples]``).
    Shapely stores float64 coordinates. Raises ValueError if those corners are non-finite
    or fail to form a valid polygon. Use ``r.exact`` for exact algebraic coordinates and area.
    """
    try:
        from shapely.geometry import Polygon
    except ImportError as exc:
        raise ImportError(
            "Rectangle.to_shapely() requires shapely; install it with "
            "'pip install shapely' or 'pip install exact-max-rectangle[examples]'"
        ) from exc
    return Polygon(_rect_export_corners(self))


Rectangle.__geo_interface__ = property(_rect_geo_interface)  # type: ignore[attr-defined]
Rectangle.to_shapely = _rect_to_shapely  # type: ignore[attr-defined]


def _coord_to_rational_strs(value: object) -> Tuple[str, str]:
    if isinstance(value, bool):
        raise TypeError("polygon coordinates must be real numbers (not bool)")
    try:
        ratio = _exact_integer_ratio(value)
    except _NonFiniteValue as exc:
        raise ValueError(f"polygon coordinate must be finite, got {value!r}") from exc
    if ratio is None:
        raise TypeError(
            f"unsupported coordinate type {type(value).__name__!r}; "
            "expected Integral, Rational, Decimal, or a Real exposing as_integer_ratio()"
        )
    return (_int_to_hex(ratio[0]), _int_to_hex(ratio[1]))


def _extract_geo_interface_ring(geo: Mapping[str, Any]) -> Sequence[PointLike]:
    if geo.get("type") == "Feature":
        geom = geo.get("geometry")
        if not isinstance(geom, Mapping):
            raise ValueError("__geo_interface__ Feature has no Polygon geometry")
        geo = geom
    gtype = geo.get("type")
    if gtype != "Polygon":
        hint = " (for MultiPolygon, iterate over .geoms)" if gtype == "MultiPolygon" else ""
        raise ValueError(f"unsupported __geo_interface__ geometry type {gtype!r}; expected 'Polygon'{hint}")
    coords = geo.get("coordinates")
    if not isinstance(coords, Sequence) or isinstance(coords, (str, bytes)) or len(coords) == 0:
        raise ValueError("__geo_interface__ Polygon must provide a non-empty exterior ring")
    if len(coords) > 1:
        raise ValueError("polygons with holes (interior rings) are not supported (issue #87)")
    exterior = coords[0]
    if not isinstance(exterior, Sequence) or isinstance(exterior, (str, bytes)):
        raise ValueError("__geo_interface__ Polygon exterior ring must be a sequence of (x, y) pairs")
    return exterior


def _convert_polygon(vertices: PolygonInput) -> list[Tuple[Tuple[str, str], Tuple[str, str]]]:
    geo = getattr(vertices, "__geo_interface__", None)
    from_geo = False
    if geo is not None:
        if not isinstance(geo, Mapping):
            raise TypeError("__geo_interface__ must be a mapping")
        vertices = _extract_geo_interface_ring(geo)
        from_geo = True

    raw: list[Tuple[Tuple[str, str], Tuple[str, str]]] = []
    for pt in vertices:
        try:
            x, y = pt
        except (TypeError, ValueError) as exc:
            raise ValueError("each vertex must be a 2-element (x, y) pair") from exc
        raw.append((_coord_to_rational_strs(x), _coord_to_rational_strs(y)))
    if from_geo and len(raw) >= 2 and raw[0] == raw[-1]:
        raw.pop()
    if len(raw) < 3:
        raise ValueError("polygon must have at least 3 vertices")
    return raw


def largest_rectangle(vertices: PolygonInput, threads: int = 1) -> Rectangle | None:
    """Return the exact largest-area rectangle inscribed in a simple polygon.

    Parameters
    ----------
    vertices : iterable of (x, y) pairs or ``__geo_interface__`` Polygon
        Simple polygon vertices in boundary order (counterclockwise; clockwise rings are
        accepted and reversed), or any object exposing a GeoJSON Polygon ``__geo_interface__``
        (such as a ``shapely.Polygon`` without holes; closing duplicate vertices are dropped).
        Non-consecutive collinear vertices are accepted; non-simple polygons, polygons with
        holes, zero-area polygons, consecutive collinear (straight-angle) vertices, and
        non-finite coordinates raise ``ValueError``. Coordinates may be ``numbers.Integral``
        (e.g. ``int``, ``numpy.int64``), ``numbers.Rational`` (e.g. ``fractions.Fraction``),
        ``decimal.Decimal``, or ``float`` / ``numbers.Real`` exposing ``as_integer_ratio()``
        (converted exactly; real types whose exact value cannot be recovered raise ``TypeError``).
    threads : int, default 1
        Number of solver threads (``0`` uses all hardware threads).

    Returns
    -------
    Rectangle or None
        The first globally largest rectangle in canonical order.
    """
    return _core._largest_rectangle(_convert_polygon(vertices), threads)


def largest_rectangles(vertices: PolygonInput, threads: int = 1) -> list[Rectangle]:
    """Return every distinct globally largest rectangle in canonical order (exact ties)."""
    return _core._largest_rectangles(_convert_polygon(vertices), threads)


def largest_by_type(vertices: PolygonInput) -> dict[str, Rectangle]:
    """Return the largest rectangle of each paper type ('A', 'B1', ..., 'F') present in P."""
    return _core._largest_by_type(_convert_polygon(vertices))
