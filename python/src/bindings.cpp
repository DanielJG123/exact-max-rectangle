// Python bindings (nanobind) for exact-max-rectangle (issue #48).
// Single translation unit over the header-only choi::largest API.

#include "choi/largest.hpp"

#include <nanobind/nanobind.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cmath>
#include <flint/arb.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/qqbar.h>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace nb = nanobind;

namespace {

// Convert an fmpz_t to an arbitrary-precision Python int via base-16 string.
// Power-of-two bases are linear-time and exempt from Python's int_max_str_digits limit.
nb::object fmpz_to_pyint(const fmpz_t z) {
    char* s = fmpz_get_str(nullptr, 16, z);
    if (!s) throw std::runtime_error("choi: failed to format fmpz");
    std::string str(s);
    flint_free(s);
    return nb::module_::import_("builtins").attr("int")(str, 16);
}

// Convert a GMP mpz_class to an arbitrary-precision Python int via base-16 string
// (exempt from Python's decimal int_max_str_digits limit).
nb::object mpz_to_pyint(const mpz_class& z) {
    return nb::module_::import_("builtins").attr("int")(z.get_str(16), 16);
}

// Convert a choi::Rational (mpq_class) to a Python fractions.Fraction.
nb::object rational_to_fraction(const choi::Rational& q) {
    choi::Rational c = q;
    c.canonicalize();
    auto Fraction = nb::module_::import_("fractions").attr("Fraction");
    return Fraction(mpz_to_pyint(c.get_num()), mpz_to_pyint(c.get_den()));
}

// Convert exact base-16 (num_hex, den_hex) pairs into a choi::Rational.
choi::Rational parse_rational(const std::string& num_s, const std::string& den_s) {
    mpz_class num(num_s, 16);
    mpz_class den(den_s, 16);
    if (den == 0) throw nb::value_error("coordinate denominator must be nonzero");
    choi::Rational q(num, den);
    q.canonicalize();
    return q;
}

using RawCoord = std::pair<std::string, std::string>;
using RawPoint = std::pair<RawCoord, RawCoord>;

prs::SimplePolygon build_polygon(const std::vector<RawPoint>& raw) {
    if (raw.size() < 3) throw nb::value_error("polygon must have at least 3 vertices");
    std::vector<prs::Point> ring;
    ring.reserve(raw.size());
    for (const auto& [rx, ry] : raw) {
        ring.emplace_back(parse_rational(rx.first, rx.second), parse_rational(ry.first, ry.second));
    }
    try {
        return prs::SimplePolygon(ring);
    } catch (const std::exception& e) {
        throw nb::value_error(e.what());
    }
}

// Convert an exact finite arb_t ball [mid - rad, mid + rad] into exact Python Fraction
// endpoints (lo, hi) with no outward rounding.
std::pair<nb::object, nb::object> arb_to_exact_fraction_interval(const arb_t x) {
    fmpz_t fa, fb, fexp;
    fmpz_init(fa);
    fmpz_init(fb);
    fmpz_init(fexp);
    arb_get_interval_fmpz_2exp(fa, fb, fexp, x);

    auto Fraction = nb::module_::import_("fractions").attr("Fraction");
    auto builtins = nb::module_::import_("builtins");
    nb::object py_a = fmpz_to_pyint(fa);
    nb::object py_b = fmpz_to_pyint(fb);
    nb::object py_exp = fmpz_to_pyint(fexp);

    const bool neg_exp = fmpz_sgn(fexp) < 0;
    nb::object lo, hi;
    if (neg_exp) {
        nb::object scale = builtins.attr("pow")(2, nb::int_(-1) * py_exp);
        lo = Fraction(py_a, scale);
        hi = Fraction(py_b, scale);
    } else {
        nb::object scale = builtins.attr("pow")(2, py_exp);
        lo = Fraction(py_a * scale, 1);
        hi = Fraction(py_b * scale, 1);
    }

    fmpz_clear(fa);
    fmpz_clear(fb);
    fmpz_clear(fexp);
    return {std::move(lo), std::move(hi)};
}

// Convert a RealRoot to a dyadic rational isolating interval (lo, hi) as Python Fractions.
// Intersects the exact dyadic endpoints of a `bits`-precision arb enclosure with those of
// FLINT's canonical isolating enclosure QQBAR_ENCLOSURE(x) without outward rounding, so
// [lo, hi] always contains x and strictly isolates it from every other root of its minimal
// polynomial — even at low `bits` or large translated magnitudes.
nb::tuple real_root_isolating_interval(const choi::RealRoot& x, int bits) {
    if (bits < 2) throw nb::value_error("bits must be >= 2");
    if (x.is_rational()) {
        nb::object q = rational_to_fraction(x.rational_value());
        return nb::make_tuple(q, q);
    }
    const arb_srcptr enc = acb_realref(QQBAR_ENCLOSURE(x.raw()));
    arb_t refined;
    arb_init(refined);
    qqbar_get_arb(refined, x.raw(), static_cast<slong>(bits));

    auto [enc_lo, enc_hi] = arb_to_exact_fraction_interval(enc);
    auto [ref_lo, ref_hi] = arb_to_exact_fraction_interval(refined);
    arb_clear(refined);

    nb::object lo = nb::bool_(ref_lo > enc_lo) ? ref_lo : enc_lo;
    nb::object hi = nb::bool_(ref_hi < enc_hi) ? ref_hi : enc_hi;
    if (nb::bool_(lo > hi)) {
        // Defensive fallback (impossible for valid overlapping enclosures of x).
        lo = enc_lo;
        hi = enc_hi;
    }
    return nb::make_tuple(std::move(lo), std::move(hi));
}

// Format a RealRoot to `digits` significant decimal digits using FLINT Arb refinement.
std::string real_root_decimal(const choi::RealRoot& x, int digits) {
    if (digits < 1) throw nb::value_error("digits must be >= 1");
    if (qqbar_is_zero(x.raw())) return "0";
    const slong need_bits = static_cast<slong>(std::ceil(static_cast<double>(digits) * 3.3219280948873626)) + 32;
    slong prec = std::max<slong>(64, need_bits + 32);
    arb_t a;
    arb_init(a);
    for (int iter = 0; iter < 16; ++iter) {
        qqbar_get_arb(a, x.raw(), prec);
        if (arb_rel_accuracy_bits(a) >= need_bits) break;
        prec *= 2;
    }
    char* s = arb_get_str(a, static_cast<slong>(digits), ARB_STR_NO_RADIUS);
    arb_clear(a);
    if (!s) throw std::runtime_error("choi: failed to format decimal string");
    std::string out(s);
    flint_free(s);
    return out;
}

nb::tuple real_root_minimal_polynomial(const choi::RealRoot& x) {
    const fmpz_poly_struct* poly = QQBAR_POLY(x.raw());
    const slong len = fmpz_poly_length(poly);
    nb::list coeffs;
    for (slong i = 0; i < len; ++i) coeffs.append(fmpz_to_pyint(poly->coeffs + i));
    return nb::tuple(coeffs);
}

struct ExactNumber {
    choi::RealRoot value;

    ExactNumber() = default;
    explicit ExactNumber(choi::RealRoot v) : value(std::move(v)) {}

    int degree() const { return value.degree(); }
    bool is_rational() const { return value.is_rational(); }
    double approx() const { return value.approx(); }
    nb::tuple minimal_polynomial() const { return real_root_minimal_polynomial(value); }
    nb::object as_fraction() const {
        if (!value.is_rational()) throw nb::value_error("algebraic number is irrational");
        return rational_to_fraction(value.rational_value());
    }
    nb::tuple isolating_interval(int bits) const { return real_root_isolating_interval(value, bits); }
    std::string decimal(int digits) const { return real_root_decimal(value, digits); }
    int real_root_index() const {
        if (value.is_rational()) return 0;
        const fmpz_poly_struct* poly = QQBAR_POLY(value.raw());
        const slong d = fmpz_poly_degree(poly);
        qqbar_ptr roots = _qqbar_vec_init(d);
        qqbar_roots_fmpz_poly(roots, poly, QQBAR_ROOTS_IRREDUCIBLE | QQBAR_ROOTS_UNSORTED);
        int idx = 0;
        for (slong i = 0; i < d; ++i) {
            if (qqbar_is_real(roots + i) && qqbar_cmp_re(roots + i, value.raw()) < 0) ++idx;
        }
        _qqbar_vec_clear(roots, d);
        return idx;
    }

    static int cmp_roots(const ExactNumber& a, const ExactNumber& b) {
        return qqbar_cmp_re(a.value.raw(), b.value.raw());
    }
    static ExactNumber from_rational_strs(const std::string& num_s, const std::string& den_s) {
        return ExactNumber(choi::RealRoot(parse_rational(num_s, den_s)));
    }
};

struct ExactRectangle {
    ExactNumber area;
    std::array<std::pair<ExactNumber, ExactNumber>, 4> corners;
};

struct PyRectangle {
    std::string type;
    double area;
    std::array<std::pair<double, double>, 4> corners;
    double angle;
    ExactRectangle exact;

    static PyRectangle from_cpp(const choi::Rectangle& r) {
        PyRectangle out;
        out.type = r.type;
        out.area = r.area.approx();
        out.angle = r.angle();
        out.exact.area = ExactNumber(r.area);
        for (int i = 0; i < 4; ++i) {
            out.corners[i] = {r.corners[i].first.approx(), r.corners[i].second.approx()};
            out.exact.corners[i] = {ExactNumber(r.corners[i].first), ExactNumber(r.corners[i].second)};
        }
        return out;
    }
};

template <typename Fn>
auto run_solver(Fn&& fn) {
    try {
        nb::gil_scoped_release release;
        return fn();
    } catch (const choi::GeneralPositionError& e) {
        throw nb::value_error(e.what());
    } catch (const prs::InputError& e) {
        throw nb::value_error(e.what());
    } catch (const prs::DegenerateInput& e) {
        throw nb::value_error(e.what());
    } catch (const std::invalid_argument& e) {
        throw nb::value_error(e.what());
    }
}

std::optional<PyRectangle> py_largest_rectangle(const std::vector<RawPoint>& raw, int threads) {
    if (threads < 0) throw nb::value_error("threads must be >= 0");
    const prs::SimplePolygon P = build_polygon(raw);
    const auto res = run_solver([&] { return choi::largest(P, nullptr, threads); });
    if (!res) return std::nullopt;
    return PyRectangle::from_cpp(*res);
}

std::vector<PyRectangle> py_largest_rectangles(const std::vector<RawPoint>& raw, int threads) {
    if (threads < 0) throw nb::value_error("threads must be >= 0");
    const prs::SimplePolygon P = build_polygon(raw);
    const auto res = run_solver([&] { return choi::largest_all(P, nullptr, threads); });
    std::vector<PyRectangle> out;
    out.reserve(res.size());
    for (const auto& r : res) out.push_back(PyRectangle::from_cpp(r));
    return out;
}

std::map<std::string, PyRectangle> py_largest_by_type(const std::vector<RawPoint>& raw) {
    const prs::SimplePolygon P = build_polygon(raw);
    const auto res = run_solver([&] { return choi::largest_rectangles_by_type(P); });
    std::map<std::string, PyRectangle> out;
    for (const auto& [k, r] : res) out.emplace(k, PyRectangle::from_cpp(r));
    return out;
}

}  // namespace

NB_MODULE(_core, m) {
    m.doc() = "C++ extension module for exact-max-rectangle (Choi, Lee, and Ahn exact solver).";

    nb::class_<ExactNumber>(m, "ExactNumber",
                            "Exact real algebraic number backed by FLINT qqbar (never silently rounded).")
        .def_prop_ro("degree", &ExactNumber::degree, "Degree of the minimal polynomial (1 for rationals).")
        .def_prop_ro("is_rational", &ExactNumber::is_rational, "True if this number is rational (degree == 1).")
        .def_prop_ro("approx", &ExactNumber::approx, "Double-precision floating-point approximation.")
        .def_prop_ro("minimal_polynomial", &ExactNumber::minimal_polynomial,
                     "Coefficients (c_0, c_1, ..., c_d) of the primitive integer minimal polynomial with c_d > 0.")
        .def("as_fraction", &ExactNumber::as_fraction,
             "Exact fractions.Fraction value when is_rational is True; raises ValueError otherwise.")
        .def("isolating_interval", &ExactNumber::isolating_interval, nb::arg("bits") = 64,
             "Return (lo, hi) as exact fractions.Fraction bounds isolating this root from all other roots.")
        .def("decimal", &ExactNumber::decimal, nb::arg("digits") = 50,
             "Return a decimal string of `digits` significant digits formatted via FLINT Arb midpoint "
             "(ARB_STR_NO_RADIUS): the last digit is not guaranteed to be correctly rounded and very "
             "large or small values use scientific 'e' notation. Use isolating_interval() for certified bounds.")
        .def("_real_root_index", &ExactNumber::real_root_index)
        .def("__float__", &ExactNumber::approx)
        .def("__repr__",
             [](const ExactNumber& x) {
                 return "ExactNumber(approx=" + std::to_string(x.approx()) + ", degree=" + std::to_string(x.degree()) + ")";
             })
        .def("__str__", [](const ExactNumber& x) { return x.decimal(20); })
        .def_static("_from_rational", &ExactNumber::from_rational_strs)
        .def_static("_cmp", &ExactNumber::cmp_roots);

    nb::class_<ExactRectangle>(m, "ExactRectangle", "Exact algebraic area and corners of a maximum-area rectangle.")
        .def_ro("area", &ExactRectangle::area, "Exact area as an ExactNumber.")
        .def_prop_ro("corners",
                     [](const ExactRectangle& er) {
                         return nb::make_tuple(
                             nb::make_tuple(er.corners[0].first, er.corners[0].second),
                             nb::make_tuple(er.corners[1].first, er.corners[1].second),
                             nb::make_tuple(er.corners[2].first, er.corners[2].second),
                             nb::make_tuple(er.corners[3].first, er.corners[3].second));
                     },
                     "Four (x, y) ExactNumber corner pairs, counterclockwise.")
        .def("__repr__", [](const ExactRectangle& er) {
            return "ExactRectangle(area=" + er.area.decimal(17) + ")";
        });

    nb::class_<PyRectangle>(m, "Rectangle",
                            "A largest inscribed rectangle, with float convenience views and exact algebraic values.")
        .def_ro("type", &PyRectangle::type, "Paper classification type ('A', 'B1', 'B2', 'B3', 'C', 'D', 'E', or 'F').")
        .def_ro("area", &PyRectangle::area, "Double-precision approximation of the rectangle's area.")
        .def_prop_ro("corners",
                     [](const PyRectangle& r) {
                         return nb::make_tuple(
                             nb::make_tuple(r.corners[0].first, r.corners[0].second),
                             nb::make_tuple(r.corners[1].first, r.corners[1].second),
                             nb::make_tuple(r.corners[2].first, r.corners[2].second),
                             nb::make_tuple(r.corners[3].first, r.corners[3].second));
                     },
                     "Four (x, y) float corner pairs, counterclockwise.")
        .def_ro("angle", &PyRectangle::angle, "Direction of the first side (corner 0 -> corner 1), radians in [0, pi/2).")
        .def_ro("exact", &PyRectangle::exact, "Exact algebraic area and corners (ExactRectangle).")
        .def("__repr__", [](const PyRectangle& r) {
            return "Rectangle(type='" + r.type + "', area=" + r.exact.area.decimal(15) +
                   ", angle=" + std::to_string(r.angle) + ")";
        });

    m.def("_largest_rectangle", &py_largest_rectangle, nb::arg("vertices"), nb::arg("threads") = 1);
    m.def("_largest_rectangles", &py_largest_rectangles, nb::arg("vertices"), nb::arg("threads") = 1);
    m.def("_largest_by_type", &py_largest_by_type, nb::arg("vertices"));
}
