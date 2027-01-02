// A shared engine for rectangle families read from the double staircase of u: the
// rotation is split into windows between consecutive events; in each window a generator lists
// the candidate rectangle families, each with its sides and the sign conditions under which
// it lies in P; the engine finds the closed intervals on which each family is feasible (exact
// roots of the conditions), merges them across windows per family, and reports the local
// maxima of the area on each interval as for type B (spec/03 3.9). The incremental sweep
// invalidates changed supports and advances feasible intervals at their condition roots.
#pragma once

#include "choi/containment.hpp"
#include "choi/sweep_stats.hpp"

#include <algorithm>
#include <stdexcept>
#include <atomic>
#include <optional>
#include <functional>
#include <memory>
#include <map>
#include <set>
#include <tuple>

namespace choi {

namespace b_detail {

inline Rational eval_poly(const Poly& p, const Rational& t) {
    Rational v = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * t + *it;
    return v;
}
// Sign of p just before the root (or point) x (choi::sign_before, from the derivatives at x).
// The chart's parametrisation extends to t < 0, so this also works at t = 0.
inline int sign_before(const Poly& p, const RealRoot& x) { return choi::sign_before(p, x); }
// A rational strictly above x.
inline Rational rational_above(const RealRoot& x) {
    return rational_between(x, RealRoot(rational_strictly_above(x)));
}

// Closed intervals of orientations, merged when one ends where the next starts.
struct Intervals {
    std::vector<std::pair<Angle, Angle>> v;
    void add(const Angle& a, const Angle& b) {
        if (!v.empty() && v.back().second == a) v.back().second = b;
        else v.emplace_back(a, b);
    }
    // The union, as disjoint intervals in order. Several supports of one family can give
    // overlapping or nested intervals; an end inside another support's interval is not an
    // end of the family's feasible set (review 2).
    std::vector<std::pair<Angle, Angle>> unioned() const {
        auto w = v;
        std::sort(w.begin(), w.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<std::pair<Angle, Angle>> out;
        for (const auto& [a, b] : w) {
            if (!out.empty() && !(out.back().second < a)) {
                if (out.back().second < b) out.back().second = b;
            } else {
                out.emplace_back(a, b);
            }
        }
        return out;
    }
};

inline Frac frac_sub(const Frac& a, const Frac& b) { return {a.N * b.D - b.N * a.D, a.D * b.D}; }
// x on the line of edge e (chart c) at height Y.
inline Frac x_on_edge_at(const prs::SimplePolygon& P, int e, int c, const Frac& Y) {
    const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.X * dY * Y.D + (Y.N - E1.Y * Y.D) * dX, dY * Y.D};
}
// The point (X, Y) is on P's side of the line of edge e (cross >= 0), as a polynomial whose
// sign is that of the cross product.
inline Poly side_poly(const prs::SimplePolygon& P, int e, int c, const Frac& X, const Frac& Y) {
    const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
    return corner_on_line(X, Y, E1, E2) * X.D * Y.D;
}
}  // namespace b_detail

// N/D with the common factor of N and D cancelled (FLINT's polynomial gcd). A side written as
// a composition, such as the x on an edge of a point taken on the same edge, has a removable
// singularity where that edge is horizontal; cancelling removes it.
inline Frac reduced(const Frac& f) {
    if (f.N.empty()) return {Poly{}, Poly{Rational(1)}};
    const Poly td = trim(f.D);
    if (td.size() <= 1) return {trim(f.N), td};
    // A linear denominator shares a factor with N only if its root is a root of N (issue #160):
    // otherwise the gcd is 1 and the fraction is returned as the general path would.
    if (td.size() == 2 && sgn(b_detail::eval_poly(f.N, -td[0] / td[1])) != 0) return {trim(f.N), td};
    fmpq_poly_t n, d, g;
    fmpq_poly_init(n);
    fmpq_poly_init(d);
    fmpq_poly_init(g);
    auto load = [](fmpq_poly_t out, const Poly& p) { detail::load_fmpq_poly(out, p); };
    auto store = [](const fmpq_poly_t in) {
        Poly p;
        fmpq_t c;
        fmpq_init(c);
        for (slong i = 0; i <= fmpq_poly_degree(in); ++i) {
            fmpq_poly_get_coeff_fmpq(c, in, i);
            p.push_back(detail::from_fmpq(c));
        }
        fmpq_clear(c);
        return trim(p);
    };
    load(n, f.N);
    load(d, td);
    fmpq_poly_gcd(g, n, d);
    if (fmpq_poly_degree(g) > 0) {
        fmpq_poly_div(n, n, g);
        fmpq_poly_div(d, d, g);
    }
    Frac out{store(n), store(d)};
    fmpq_poly_clear(n);
    fmpq_poly_clear(d);
    fmpq_poly_clear(g);
    return out;
}

enum class StaircaseSide { Low, Right };

struct FamilyAnchor {
    enum class Kind { Step, Vertex, LastStep };
    StaircaseSide side;
    Kind kind;
    int index;  // step's starting endpoint, or polygon vertex

    bool operator<(const FamilyAnchor& other) const {
        return std::tie(side, kind, index) < std::tie(other.side, other.kind, other.index);
    }
};

inline FamilyAnchor step_anchor(StaircaseSide side, const Step& step) {
    return {side, FamilyAnchor::Kind::Step, step.a};
}

inline FamilyAnchor vertex_anchor(StaircaseSide side, int vertex) {
    return {side, FamilyAnchor::Kind::Vertex, vertex};
}

inline FamilyAnchor last_step_anchor(StaircaseSide side) {
    return {side, FamilyAnchor::Kind::LastStep, Step::down_foot};
}

struct Family {
    std::vector<int> id;                                   // identity: type, contacts, edges
    // Issue #186: vertices and edges that every rectangle of the family touches (negative
    // entries ignored; none listed: the family is never dropped by the raster skip).
    std::vector<int> touches_v, touches_e;
    std::function<std::array<Frac, 4>(int)> rect;          // left, bottom, right, top in chart c
    std::function<std::vector<Poly>(int)> conditions;      // each >= 0 within the window
    std::vector<FamilyAnchor> anchors;
};

struct FamilyChanges {
    std::vector<FamilyAnchor> invalidated;
    std::vector<Family> families;
    SweepStats* stats = nullptr;
    size_t scanned_steps = 0, pair_attempts = 0, live_dropped = 0;
    bool full_low_scan = false;

    void count_generated(UpdateSource source, size_t start) const {
        if (stats) stats->updates[source] += families.size() - start;
    }
};

template <class Predicate>
bool any_step_changed(const MaintainedStaircase& S, const Predicate& predicate) {
    const auto& removed = S.removed_steps();
    const auto& added = S.added_steps();
    return std::any_of(removed.begin(), removed.end(), predicate) ||
           std::any_of(added.begin(), added.end(), predicate);
}

// Steps are identified by their starting endpoint. The sign of the net change to a vertex's
// incoming step says whether the vertex joined or left the staircase at this angle.
struct StaircaseChanges {
    std::set<int> step_starts;
    std::map<int, int> vertex_changes;

    explicit StaircaseChanges(const MaintainedStaircase& S) {
        for (const Step& step : S.removed_steps()) {
            step_starts.insert(step.a);
            if (step.b >= 0) --vertex_changes[step.b];
        }
        for (const Step& step : S.added_steps()) {
            step_starts.insert(step.a);
            if (step.b >= 0) ++vertex_changes[step.b];
        }
    }

    bool vertex_changed(int w) const {
        const auto it = vertex_changes.find(w);
        return it != vertex_changes.end() && it->second != 0;
    }
};

struct LocalMaxF {
    std::vector<int> id;
    Angle th;
    RealRoot area;
    bool endpoint = false;
    std::array<FieldValue, 4> box;  // left, bottom, right, top at th
    // An endpoint maximum: +1 if its feasible interval lies after th (a start), -1 if before
    // (an end); 0 for an interior maximum.
    int side = 0;
    std::array<Frac, 4> sides;  // left, bottom, right, top as functions of t in th's chart
};

// Coordinates in chart c as rational functions of t, and the helpers the generators share.
struct Charts {
    const prs::SimplePolygon& P;
    Frac X(int w, int c) const { return frac(local_lin(P.vertex(w), c).X); }
    Frac Y(int w, int c) const { return frac(local_lin(P.vertex(w), c).Y); }
    Frac x_on(int e, int c, const Frac& y) const { return b_detail::x_on_edge_at(P, e, c, y); }
    Frac y_on(int e, int c, const Frac& x) const {
        const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
        const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
        return {E1.Y * dX * x.D + (x.N - E1.X * x.D) * dY, dX * x.D};
    }
    static Poly ge(const Frac& a, const Frac& b) {  // a >= b
        const Frac d = b_detail::frac_sub(a, b);
        return d.N * d.D;
    }
    Poly side(int e, int c, const Frac& x, const Frac& y) const { return b_detail::side_poly(P, e, c, x, y); }
    static Frac mid(const Frac& a, const Frac& b) { return {a.N * b.D + b.N * a.D, a.D * b.D * Poly{Rational(2)}}; }
};

// Tag: construct a family type without running its engine, to take part in a shared
// rotation (FamilyEngine::run_shared).
struct DeferredFamilies {};

// Another sweep on a shared rotation (FamilyEngine::run_shared), with its own condition cuts:
// TypeB1 (spec/03 3.24). The driver calls start once, after the families' initial
// generation; cut(a) when a is the earliest pending cut of all sweeps and comes strictly
// before the next structural event; structural(ds, a) after every event at a has been
// processed and before the change logs are cleared; finish at the end.
struct RotationListener {
    std::function<void(DoubleStaircase&)> start;
    std::function<std::optional<Angle>()> next_cut;
    std::function<void(const Angle&)> cut;
    std::function<void(DoubleStaircase&, const Angle&)> structural;
    std::function<void(DoubleStaircase&)> finish;
};

class FamilyEngine {
   public:
    using Generator = std::function<void(const DoubleStaircase&, const Angle& sample, std::vector<Family>&)>;
    // Update after step changes or horizontal alignments of opposite extremal vertices.
    using Updater = std::function<void(const DoubleStaircase&, const Angle& sample, FamilyChanges&)>;
    FamilyEngine(const EventMap& M, int u, const Generator& gen, const Updater& update = {}, bool recompute = false,
                 SweepStats* stats = nullptr) : FamilyEngine(M, stats) {
        DoubleStaircase ds(M, u);
        if (update && !recompute) incremental(ds, gen, update);
        else recompute_windows(ds, gen);
        if (stats_) stats_->record_rotation(ds);
    }
    const std::vector<LocalMaxF>& maxima() const { return out_; }
    // Tests: turn off the lazy isolation of condition roots (Sweep::prepare) to compare the
    // maxima with and without it.
    static std::atomic<bool>& lazy_conditions() {
        static std::atomic<bool> on{true};
        return on;
    }
    // Several generator/updater pairs on one rotation of u's double staircase (largest(),
    // spec/08). Each pair keeps its own sweep state (supports, anchors, cuts, open
    // intervals), so one pair's invalidations never touch another's families; only the
    // staircase and its events are shared. Each pair sees the same staircase states at the
    // same angles as in a run of its own, so its maxima are the same.
    static std::vector<std::vector<LocalMaxF>> run_shared(const EventMap& M, int u,
                                                          const std::vector<std::pair<Generator, Updater>>& parts,
                                                          const std::vector<RotationListener>& listeners = {},
                                                          const std::vector<char>* reached_v = nullptr,
                                                          const std::vector<char>* reached_e = nullptr) {
        FamilyEngine engine(M, nullptr);
        // Issue #186: families touching a vertex or edge marked 0 are dropped. One entry per vertex
        // (edge i runs from vertex i to next(i)) of M's polygon; std::invalid_argument otherwise.
        for (const auto* mask : {reached_v, reached_e})
            if (mask && mask->size() != static_cast<size_t>(M.polygon().size()))
                throw std::invalid_argument("choi: FamilyEngine::run_shared needs one reach entry per polygon vertex");
        engine.reached_v_ = reached_v;
        engine.reached_e_ = reached_e;
        std::vector<std::vector<LocalMaxF>> outs(parts.size());
        DoubleStaircase ds(M, u);
        engine.incremental_shared(ds, parts, outs, listeners);
        return outs;
    }
    // Pruned mode (area_floor() set): families skipped at insertion, and maxima skipped.
    long pruned_families() const { return pruned_families_; }
    long pruned_maxima() const { return pruned_maxima_; }

   private:
    FamilyEngine(const EventMap& map, SweepStats* stats) : map_(map), stats_(stats) {}

    // Drops the families that touch a vertex or edge no rectangle with area >= the raster lower
    // bound can touch: none of their rectangles can be an optimum (issue #186).
    void drop_unreached(std::vector<Family>& families) const {
        if (!reached_v_ && !reached_e_) return;
        auto unreached = [](const std::vector<char>* mask, const std::vector<int>& ids) {
            if (mask)
                for (int i : ids)
                    if (i >= 0 && !(*mask)[static_cast<size_t>(i)]) return true;
            return false;
        };
        families.erase(std::remove_if(families.begin(), families.end(),
                                      [&](const Family& f) {
                                          return unreached(reached_v_, f.touches_v) || unreached(reached_e_, f.touches_e);
                                      }),
                       families.end());
    }
    // Pruned mode: true if every rectangle of f with orientation in [at, end] has an area
    // below floor, by area_upper_bound on each chart piece (fails open: false if any piece
    // cannot be bounded). Sound for the maximum: f is then skipped, and a feasible interval
    // of its id cut short by the skip can only gain an end inside [at, end], where its area
    // is below the floor too.
    bool cannot_exceed(const Family& f, const Angle& at, const Angle& end, const RealRoot& floor) const {
        const double fl = lower_double(floor);
        for (int q = at.q; q <= end.q; ++q) {
            Rational lo = q == at.q ? rational_below(at.t) : Rational(0);
            if (lo < 0) lo = 0;
            const std::optional<Rational> hi = q == end.q ? std::optional<Rational>(rational_above(end.t)) : std::nullopt;
            const auto r = f.rect(q);
            const Frac w = b_detail::frac_sub(r[2], r[0]), h = b_detail::frac_sub(r[3], r[1]);
            Frac A{w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}};
            auto ub = area_upper_bound(A.N, A.D, lo, hi);
            if (!ub) {
                A = reduced(A);  // removes 0/0 points; the product in hand, not area(f, q) rebuilt
                ub = area_upper_bound(A.N, A.D, lo, hi);
            }
            if (!ub || !(*ub < fl)) return false;
        }
        return true;
    }
    void recompute_windows(DoubleStaircase& ds, const Generator& gen) {
        Angle th = ds.start();
        for (;;) {
            const auto nx = ds.peek();
            const Angle until = nx ? *nx : ds.end();
            if (th < until) window(ds, th, until, gen);
            if (!nx) break;
            th = until;
            while (ds.peek() && *ds.peek() == until) ds.process_next();
        }
        for (const auto& [id, iv] : feasible_)
            for (const auto& [a, b] : iv.unioned())
                if (a < b) maxima_on(families_.at(id), a, b, out_);
        // Singletons not in a feasible interval of their id (issue #42), one per id and angle.
        std::set<std::pair<Id, Angle>> pushed;
        for (const auto& [f, at, boundary] : singletons_) {
            if (pushed.count({f.id, at})) continue;
            bool covered = false;
            if (const auto it = feasible_.find(f.id); it != feasible_.end())
                for (const auto& [a, b] : it->second.unioned()) covered = covered || (!(at < a) && !(b < at));
            if (!covered && push_point(f, at, out_, boundary)) pushed.emplace(f.id, at);
        }
    }
    // At an ordinary cut, the same support extends to both sides (issue #42).
    // At a structural cut, test the closed conditions and both one-sided signs on the
    // same formula, then certify geometric isolation in push_point (issue #85).
    static bool holds_at(const std::vector<Poly>& conds, const RealRoot& t) {
        return std::all_of(conds.begin(), conds.end(), [&](const Poly& g) { return sign_at(g, t) >= 0; });
    }

    static bool isolated_conditions(const std::vector<Poly>& conds, const RealRoot& t) {
        bool fails_before = false, fails_after = false;
        for (Poly g : conds) {
            g = trim(std::move(g));
            if (g.empty()) continue;
            const int at = sign_at(g, t);
            if (at < 0) return false;
            if (at > 0) continue;
            bool odd = false;
            int sign;
            do {
                g = derivative(g);
                odd = !odd;
                sign = sign_at(g, t);
            } while (sign == 0);
            fails_before |= odd ? sign > 0 : sign < 0;
            fails_after |= sign < 0;
        }
        return fails_before && fails_after;
    }

    using Id = std::vector<int>;
    using Support = std::pair<Id, std::vector<FamilyAnchor>>;
    using Cut = std::pair<Angle, Support>;
    struct Active {
        Family family;
        std::vector<std::vector<Poly>> conditions;
        std::vector<Angle> cuts;
        size_t next = 0;
        int first_chart;
        bool feasible = false;
        bool root_at_end = false;
        size_t prepared = 0;  // lazy isolation: charts whose cuts prepare() has made
        std::vector<std::vector<std::unique_ptr<BallRootFree>>> balls;  // per chart, per condition (converted once)
    };
    struct OpenInterval {
        int count;
        Angle start;
        std::function<std::array<Frac, 4>(int)> rect;
    };
    struct FeasibilityChange {
        int count = 0;
        std::function<std::array<Frac, 4>(int)> rect;
    };

    // The feasible set for one id is the union over its supports. Apply changes at
    // a single angle together so a handover between supports keeps the interval open.
    class Sweep {
       public:
        Sweep(FamilyEngine& engine, const Angle& end, std::vector<LocalMaxF>* out = nullptr)
            : engine_(engine), end_(end), out_(out ? out : &engine.out_) {}

        std::optional<Angle> next_cut() const {
            if (queue_.empty()) return std::nullopt;
            return queue_.begin()->first;
        }

        void apply(FamilyChanges changes, const Angle& at, bool boundary = false) {
            std::set<Support> removed;
            for (const FamilyAnchor& anchor : changes.invalidated) {
                const auto it = by_anchor_.find(anchor);
                if (it != by_anchor_.end()) removed.insert(it->second.begin(), it->second.end());
            }
            if (engine_.stats_) {
                engine_.stats_->anchor_fanout += removed.size();
                engine_.stats_->generated += changes.families.size();
            }
            pending_.clear();  // singleton candidates at `at`, with: their id was open before
            for (const Support& key : removed) {
                auto& active = active_.at(key);
                if (boundary && active.next < active.cuts.size() && active.cuts[active.next] == at)
                    consider_boundary(active, at);
                erase(key);
            }
            for (Family& family : changes.families) insert(std::move(family), at, boundary);

            while (!queue_.empty() && queue_.begin()->first == at) {
                const auto event = queue_.extract(queue_.begin());
                const auto& key = event.value().second;
                Active& current = active_.at(key);
                ++current.next;
                if (lazy_conditions().load(std::memory_order_relaxed) && at == Angle(at.q, Rational(0)) &&
                    at.q - current.first_chart == static_cast<int>(current.prepared)) {
                    build_chart(current, at.q);  // lazy: the chart starts here
                    prepare(key, current, at);
                    ++current.prepared;
                }
                if (engine_.stats_) ++engine_.stats_->updates[ConditionCut];
                const bool was = current.feasible;
                evaluate(current, at);
                if (!was && !current.feasible) {
                    if (boundary) consider_boundary(current, at);
                    else if (holds_at(current.conditions[static_cast<size_t>(at.q - current.first_chart)], at.t))
                        pending_.emplace_back(current.family, open_.count(current.family.id) != 0);
                }
                schedule(key, current);
            }
            for (const auto& [id, change] : changes_) {
                if (change.count == 0) continue;
                const auto it = open_.find(id);
                if (it == open_.end()) {
                    open_.emplace(id, OpenInterval{change.count, at, change.rect});
                } else {
                    it->second.count += change.count;
                    if (it->second.count == 0) {
                        close(id, it->second, at);
                        open_.erase(it);
                    }
                }
            }
            changes_.clear();
            publish_points(at, boundary);
        }

        void finish() {
            // The end at a chart start is not a cut: its chart is built here for the end checks,
            // with its roots at the end (t = 0) found exactly.
            if (lazy_conditions().load(std::memory_order_relaxed) && end_ == Angle(end_.q, Rational(0)))
                for (auto& [key, active] : active_)
                    if (end_.q - active.first_chart == static_cast<int>(active.prepared)) {
                        build_chart(active, end_.q);
                        for (const Poly& g : active.conditions[static_cast<size_t>(end_.q - active.first_chart)])
                            if (g.size() >= 2 && g[0] == 0) active.root_at_end = true;
                    }
            for (const auto& [id, open] : open_) close(id, open, end_);
            pending_.clear();
            for (auto& [key, active] : active_)
                if (active.root_at_end && !open_.count(key.first)) consider_boundary(active, end_);
            publish_points(end_, true);
        }

        // The next structural angle of the rotation (none after the last), set by the driver
        // before each structural apply; families can only be erased there.
        void set_horizon(const std::optional<Angle>& h) { horizon_ = h; }
        // At each structural angle S, after apply(): families whose root-free proof (prepare)
        // ended at S and which survived it are proved again up to the next horizon, or isolated.
        void advance(const Angle& S) {
            std::vector<Support> due;
            for (const auto& [key, until] : deferred_)
                if (!(S < until)) due.push_back(key);
            for (const Support& key : due) {
                deferred_.erase(key);
                Active& active = active_.at(key);
                if (active.next < active.cuts.size()) queue_.erase({active.cuts[active.next], key});
                prepare(key, active, S);
                schedule(key, active);
            }
        }

       private:
        // Lazy isolation (issue #160). A family is erased only at a structural angle, and most
        // are erased at the first one after their insertion, with almost none of their condition
        // roots used as cuts. So each chart's conditions are built when the sweep reaches the
        // chart (build_chart, its start being a cut), and their roots are isolated (prepare) only
        // when Descartes' rule cannot prove that none lies in [from, the next structural angle]
        // within the chart. A proved family is proved again, or isolated, at that angle if it
        // survives it (advance). The cuts processed are the same as with every root isolated up
        // front: there are none in a proved interval.
        // Builds the conditions of the charts up to q (once each); the start of the next is a cut.
        void build_chart(Active& a, int q) {
            while (a.first_chart + static_cast<int>(a.conditions.size()) <= q) {
                const int k = a.first_chart + static_cast<int>(a.conditions.size());
                auto conds = a.family.conditions(k);
                for (Poly& cond : conds) cond = trim(std::move(cond));
                std::vector<std::unique_ptr<BallRootFree>> balls;
                for (const Poly& cond : conds) balls.push_back(std::make_unique<BallRootFree>(cond));
                a.balls.push_back(std::move(balls));
                a.conditions.push_back(std::move(conds));
                const Angle next_start(k + 1, Rational(0));
                if (k + 1 <= end_.q && next_start < end_) a.cuts.push_back(next_start);
            }
        }
        // Cuts after `from` in from's chart (built), or a proof that there are none up to the
        // horizon (or the chart's end). True if a condition has a root at `from`.
        bool prepare(const Support& key, Active& a, const Angle& from) {
            const int q = from.q;
            const size_t k = static_cast<size_t>(q - a.first_chart);
            const auto& conds = a.conditions[k];
            std::optional<Angle> stop;  // empty: to the end of the chart
            if (horizon_ && horizon_->q == q) stop = *horizon_;
            else if (!horizon_ && end_.q == q) stop = end_;
            const Rational lo = from.t.is_rational() ? from.t.rational_value() : rational_below(from.t);
            std::optional<Rational> hi;
            if (stop) hi = stop->t.is_rational() ? stop->t.rational_value() : rational_above(stop->t);
            const BallRootFree::Ends ends(lo, hi);  // shared by the conditions' ball tests
            bool proved = true;
            for (size_t i = 0; i < conds.size() && proved; ++i)
                proved = conds[i].size() < 2 || (*a.balls[k][i])(ends) || no_root_in(conds[i], lo, hi);
            if (proved) {
                if (stop && horizon_ && *stop == *horizon_) deferred_[key] = *stop;
                return false;
            }
            bool at_from = false;
            const size_t old = a.cuts.size();
            for (const Poly& g : conds)
                for (const auto& root : isolate_condition_angles(g, q, engine_.stats_)) {
                    if (from < root && root < end_) a.cuts.push_back(root);
                    else if (root == from) at_from = true;
                    else if (root == end_) a.root_at_end = true;
                }
            if (a.cuts.size() > old) {
                std::sort(a.cuts.begin() + static_cast<std::ptrdiff_t>(a.next), a.cuts.end());
                a.cuts.erase(std::unique(a.cuts.begin() + static_cast<std::ptrdiff_t>(a.next), a.cuts.end()), a.cuts.end());
            }
            return at_from;
        }

        void consider_boundary(Active& active, const Angle& at) {
            if (lazy_conditions().load(std::memory_order_relaxed)) build_chart(active, at.q);
            if (!active.feasible &&
                isolated_conditions(active.conditions[static_cast<size_t>(at.q - active.first_chart)], at.t))
                pending_.emplace_back(active.family, open_.count(active.family.id) != 0);
        }

        void publish_points(const Angle& at, bool boundary) {
            std::set<Id> pushed;
            for (const auto& [f, was_open] : pending_)
                if (!was_open && !open_.count(f.id) && !pushed.count(f.id) &&
                    engine_.push_point(f, at, *out_, boundary))
                    pushed.insert(f.id);
        }

        void close(const Id& id, const OpenInterval& interval, const Angle& at) {
            if (interval.start < at) {
                Family f;
                f.id = id;
                f.rect = interval.rect;
                engine_.maxima_on(f, interval.start, at, *out_);
            }
        }

        void evaluate(Active& active, const Angle& at) {
            const auto& conds = active.conditions[static_cast<size_t>(at.q - active.first_chart)];
            SweepStats* stats = engine_.stats_;
            bool feasible;
            {
                SweepTimer timer(stats ? &stats->sign_seconds : nullptr);
                if (stats) ++stats->evaluations;
                feasible = std::all_of(conds.begin(), conds.end(), [&](const Poly& g) {
                    return sign_after(g, at.t) >= 0;
                });
            }
            if (feasible == active.feasible) return;
            auto& change = changes_[active.family.id];
            if (feasible) {
                ++change.count;
                change.rect = active.family.rect;
            } else {
                --change.count;
            }
            active.feasible = feasible;
        }

        void schedule(const Support& key, const Active& active) {
            if (active.next < active.cuts.size()) queue_.emplace(active.cuts[active.next], key);
        }

        void erase(const Support& key) {
            const Active& active = active_.at(key);
            if (active.feasible) --changes_[active.family.id].count;
            if (active.next < active.cuts.size()) queue_.erase({active.cuts[active.next], key});
            for (const FamilyAnchor& anchor : key.second) {
                auto it = by_anchor_.find(anchor);
                it->second.erase(key);
                if (it->second.empty()) by_anchor_.erase(it);
            }
            deferred_.erase(key);
            active_.erase(key);
        }

        void insert(Family family, const Angle& at, bool boundary) {
            std::sort(family.anchors.begin(), family.anchors.end());
            Support key{family.id, family.anchors};
            if (active_.count(key)) return;
            if (const RealRoot* floor = area_floor(); floor && engine_.cannot_exceed(family, at, end_, *floor)) {
                ++engine_.pruned_families_;
                return;
            }
            auto [it, added] = active_.try_emplace(key, Active{std::move(family), {}, {}, 0, at.q});
            if (!added) return;
            Active& active = it->second;
            for (const FamilyAnchor& anchor : key.second) by_anchor_[anchor].insert(key);
            bool root_at_start = false;
            if (lazy_conditions().load(std::memory_order_relaxed)) {
                if (at.q <= end_.q) {
                    build_chart(active, at.q);
                    root_at_start = prepare(key, active, at) && boundary;
                    active.prepared = 1;
                }
                std::sort(active.cuts.begin(), active.cuts.end());
                evaluate(active, at);
                if (root_at_start) consider_boundary(active, at);
                schedule(key, active);
                return;
            }
            for (int q = at.q; q <= end_.q; ++q) {
                const Angle chart_start(q, Rational(0));
                if (at < chart_start && chart_start < end_) active.cuts.push_back(chart_start);
                auto conds = active.family.conditions(q);
                for (Poly& cond : conds) {
                    cond = trim(std::move(cond));
                    for (const auto& root : isolate_condition_angles(cond, q, engine_.stats_)) {
                        if (at < root && root < end_) active.cuts.push_back(root);
                        else if (boundary && root == at) root_at_start = true;
                        else if (root == end_) active.root_at_end = true;
                    }
                }
                active.conditions.push_back(std::move(conds));
            }
            std::sort(active.cuts.begin(), active.cuts.end());
            active.cuts.erase(std::unique(active.cuts.begin(), active.cuts.end()), active.cuts.end());
            evaluate(active, at);
            if (root_at_start) consider_boundary(active, at);
            schedule(key, active);
        }

        FamilyEngine& engine_;
        const Angle& end_;
        std::map<Support, Active> active_;
        std::map<FamilyAnchor, std::set<Support>> by_anchor_;
        std::set<Cut> queue_;
        std::map<Id, OpenInterval> open_;
        std::map<Id, FeasibilityChange> changes_;
        std::vector<LocalMaxF>* out_;
        std::vector<std::pair<Family, bool>> pending_;
        std::optional<Angle> horizon_;
        std::map<Support, Angle> deferred_;  // proved root-free up to this horizon
    };

    void incremental(DoubleStaircase& ds, const Generator& gen, const Updater& update) {
        auto sample_after = [&ds](const Angle& at) {
            const auto next = ds.peek();
            return angle_between(at, next ? *next : ds.end());
        };
        Sweep sweep(*this, ds.end());
        FamilyChanges init;
        gen(ds, sample_after(ds.start()), init.families);
        sweep.set_horizon(ds.peek());
        sweep.apply(std::move(init), ds.start(), true);
        ds.clear_changes();
        for (;;) {
            const auto structural = ds.peek();
            const auto cut = sweep.next_cut();
            if (cut && (!structural || *cut < *structural)) {
                sweep.apply({}, *cut);
                continue;
            }
            if (!structural) break;
            const int old_right_edge = ds.right().down_edge();
            while (ds.peek() && *ds.peek() == *structural) ds.process_next();
            FamilyChanges changes;
            changes.stats = stats_;
            const bool update_families = ds.has_step_changes() || ds.has_cross_alignment();
            if (update_families) update(ds, sample_after(*structural), changes);
            if (stats_) {
                ++stats_->batches;
                stats_->peak_generated = std::max(stats_->peak_generated, changes.families.size());
                stats_->scanned_steps += changes.scanned_steps;
                stats_->peak_scanned = std::max(stats_->peak_scanned, changes.scanned_steps);
                stats_->pair_attempts += changes.pair_attempts;
                stats_->live_dropped += changes.live_dropped;
                stats_->peak_pairs = std::max(stats_->peak_pairs, changes.pair_attempts);
                if (changes.full_low_scan) {
                    if (ds.right().down_edge() != old_right_edge) ++stats_->full_ray_scans;
                    else ++stats_->full_other_scans;
                }
            }
            sweep.set_horizon(ds.peek());
            if (update_families || (cut && *cut == *structural)) sweep.apply(std::move(changes), *structural, true);
            sweep.advance(*structural);
            ds.clear_changes();
        }
        sweep.finish();
    }

    // incremental() for several pairs on one staircase: the same loop, with each pair's cuts
    // and changes applied to its own sweep.
    void incremental_shared(DoubleStaircase& ds, const std::vector<std::pair<Generator, Updater>>& parts,
                            std::vector<std::vector<LocalMaxF>>& outs, const std::vector<RotationListener>& listeners) {
        auto sample_after = [&ds](const Angle& at) {
            const auto next = ds.peek();
            return angle_between(at, next ? *next : ds.end());
        };
        std::vector<std::unique_ptr<Sweep>> sweeps;
        for (size_t i = 0; i < parts.size(); ++i) {
            sweeps.push_back(std::make_unique<Sweep>(*this, ds.end(), &outs[i]));
            FamilyChanges init;
            parts[i].first(ds, sample_after(ds.start()), init.families);
            drop_unreached(init.families);
            sweeps[i]->set_horizon(ds.peek());
            sweeps[i]->apply(std::move(init), ds.start(), true);
        }
        ds.clear_changes();
        for (const auto& l : listeners) l.start(ds);
        for (;;) {
            const auto structural = ds.peek();
            std::optional<Angle> cut;
            for (const auto& sw : sweeps)
                if (const auto c = sw->next_cut(); c && (!cut || *c < *cut)) cut = c;
            for (const auto& l : listeners)
                if (const auto c = l.next_cut(); c && (!cut || *c < *cut)) cut = c;
            if (cut && (!structural || *cut < *structural)) {
                for (const auto& sw : sweeps)
                    if (const auto c = sw->next_cut(); c && *c == *cut) sw->apply({}, *cut);
                for (const auto& l : listeners)
                    if (const auto c = l.next_cut(); c && *c == *cut) l.cut(*cut);
                continue;
            }
            if (!structural) break;
            while (ds.peek() && *ds.peek() == *structural) ds.process_next();
            const bool update_families = ds.has_step_changes() || ds.has_cross_alignment();
            for (size_t i = 0; i < parts.size(); ++i) {
                FamilyChanges changes;
                changes.stats = stats_;
                if (update_families) parts[i].second(ds, sample_after(*structural), changes);
                const auto c = sweeps[i]->next_cut();
                sweeps[i]->set_horizon(ds.peek());
                drop_unreached(changes.families);
                if (update_families || (c && *c == *structural)) sweeps[i]->apply(std::move(changes), *structural, true);
                sweeps[i]->advance(*structural);
            }
            for (const auto& l : listeners) l.structural(ds, *structural);
            ds.clear_changes();
        }
        for (const auto& sw : sweeps) sw->finish();
        for (const auto& l : listeners) l.finish(ds);
    }

    void window(const DoubleStaircase& ds, const Angle& a, const Angle& b, const Generator& gen) {
        std::vector<Family> found;
        gen(ds, angle_between(a, b), found);
        if (stats_) stats_->generated += found.size();
        for (const Family& f : found) {
            b_detail::Intervals iv;
            std::vector<Angle> singles;
            bool before_ok = false;
            for (int qq = a.q; qq <= b.q; ++qq) {
                const bool first = qq == a.q, last = qq == b.q;
                const RealRoot lo = first ? a.t : RealRoot(Rational(0));
                if (last && !(lo < b.t)) continue;
                const auto conds = f.conditions(qq);
                std::vector<RealRoot> cuts{lo};
                for (const Poly& g0 : conds) {
                    const Poly g = trim(g0);
                    if (g.size() >= 2)
                        for (const auto& r : isolate_condition_roots(g, stats_))
                            if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
                    SweepTimer timer(stats_ ? &stats_->sign_seconds : nullptr);
                    if (stats_) ++stats_->evaluations;
                    const Rational x = tail ? (last ? rational_between(cuts[i], b.t) : b_detail::rational_above(cuts[i]))
                                            : rational_between(cuts[i], cuts[i + 1]);
                    bool ok = true;
                    for (const Poly& g : conds) ok = ok && sgn(b_detail::eval_poly(g, x)) >= 0;
                    // A singleton at an interior cut, or at a chart start inside the window
                    // (the gap before is the previous chart's last), as the sweep's cuts.
                    const bool has_before = i > 0 || !first;
                    if (has_before && !ok && !before_ok && holds_at(conds, cuts[i])) singles.push_back(Angle(qq, cuts[i]));
                    before_ok = ok;
                    if (ok)
                        iv.add(Angle(qq, cuts[i]), tail ? (last ? b : Angle(qq + 1, Rational(0))) : Angle(qq, cuts[i + 1]));
                }
            }
            for (const Angle& at : singles) singletons_.push_back({f, at, false});
            for (const Angle* cut : {&a, &b})
                if (isolated_conditions(f.conditions(cut->q), cut->t))
                    singletons_.push_back({f, *cut, true});
            if (iv.v.empty()) continue;
            families_.emplace(f.id, f);
            for (const auto& [x, y] : iv.v) feasible_[f.id].add(x, y);
        }
    }
    std::array<Frac, 4> sides(const Family& f, int c) const {
        auto r = f.rect(c);
        for (Frac& x : r) x = reduced(x);
        return r;
    }
    static Frac area_of(const std::array<Frac, 4>& r) {
        const Frac w = b_detail::frac_sub(r[2], r[0]), h = b_detail::frac_sub(r[3], r[1]);
        return reduced(Frac{w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}});
    }
    Frac area(const Family& f, int c) const { return area_of(sides(f, c)); }
    // The rectangle of f at the single orientation at (a singleton, issue #42).
    bool push_point(const Family& f, const Angle& at, std::vector<LocalMaxF>& out, bool boundary) {
        auto r = f.rect(at.q);
        for (Frac& x : r) {
            // Reduction can turn a zero numerator into 0/1. An identically undefined
            // geometric side must be rejected before that on the boundary path.
            if (boundary && trim(x.D).empty()) return false;
            x = reduced(x);
            if (sign_at(x.D, at.t) == 0) return false;
        }
        const FieldValue a = value_at(area_of(r), at.t);
        if (sgn(a) <= 0) return false;
        if (const RealRoot* floor = area_floor(); floor && a.below(*floor)) {
            ++pruned_maxima_;
            return false;
        }
        const std::array<FieldValue, 4> box{value_at(r[0], at.t), value_at(r[1], at.t),
                                            value_at(r[2], at.t), value_at(r[3], at.t)};
        if (boundary) {
            const auto& P = map_.polygon();
            const auto& rays = map_.ray_shooter();
            if (!containment_detail::box_in_polygon(P, at, box) ||
                containment_detail::inside_on_side(P, rays, at, r, -1) ||
                containment_detail::inside_on_side(P, rays, at, r, 1))
                return false;
        }
        out.push_back({f.id, at, a.to_root(), true, box, 0, r});
        return true;
    }
    void maxima_on(const Family& f, const Angle& a, const Angle& b, std::vector<LocalMaxF>& out) {
        SweepTimer timer(stats_ ? &stats_->maxima_seconds : nullptr);
        const RealRoot* floor = area_floor();
        const double fl = floor ? lower_double(*floor) : 0.0;
        for (int qq = a.q; qq <= b.q; ++qq) {
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            const auto r = sides(f, qq);
            const Frac A = area_of(r);
            // Pruned mode: check the actual narrow feasible subinterval [lo, b.t] before
            // computing derivatives and isolating roots (issue #106).
            if (floor) {
                Rational lo_q = rational_below(lo);
                if (lo_q < 0) lo_q = 0;
                const std::optional<Rational> hi_q = last ? std::optional<Rational>(rational_above(b.t)) : std::nullopt;
                const auto ub = area_upper_bound(A.N, A.D, lo_q, hi_q);
                if (ub && *ub < fl) {
                    ++pruned_maxima_;
                    continue;
                }
            }
            auto push = [&](const RealRoot& t, bool endpoint, int side) {
                // A limit where a side is undefined (an edge holding a foot turns parallel to the top
                // line at an end of I) is not a rectangle.
                for (const Frac& x : r)
                    if (sign_at(x.D, t) == 0) return;
                const FieldValue av = value_at(A, t);
                if (floor && av.below(*floor)) {
                    ++pruned_maxima_;
                    return;
                }
                out.push_back({f.id, Angle(qq, t), av.to_root(), endpoint,
                               {value_at(r[0], t), value_at(r[1], t), value_at(r[2], t), value_at(r[3], t)}, side, r});
            };
            const Poly g = trim(derivative(A.N) * A.D - A.N * derivative(A.D));
            if (!first && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 && (!last || lo < b.t))
                push(lo, false, 0);
            if (g.size() >= 2) {
                // Exact Taylor local-maximum sign test at a root x >= 0 of g: g turns from > 0
                // to < 0 iff the first nonzero derivative g^(k)(x) has odd order k and < 0.
                const Poly gp = derivative(g);
                auto is_local_max = [&](const RealRoot& x) {
                    int s = sign_at(gp, x);
                    if (s != 0) return s < 0;
                    Poly dk = gp;
                    bool odd = true;
                    while (dk.size() >= 2) {
                        dk = derivative(dk);
                        odd = !odd;
                        s = sign_at(dk, x);
                        if (s != 0) return odd && s < 0;
                    }
                    return false;
                };
                for (const Angle& ax : roots_in_quadrant(g, qq)) {
                    const RealRoot& x = ax.t;
                    if (!(x > lo) || (last && !(x < b.t))) continue;
                    if (is_local_max(x)) push(x, false, 0);
                }
            }
            if (first && sign_after(g, a.t) <= 0) push(a.t, true, +1);
            if (last && b_detail::sign_before(g, b.t) >= 0) push(b.t, true, -1);
        }
    }

    const EventMap& map_;
    const std::vector<char>* reached_v_ = nullptr;  // run_shared's reach masks (issue #186)
    const std::vector<char>* reached_e_ = nullptr;
    SweepStats* stats_;
    std::map<std::vector<int>, Family> families_;
    std::map<std::vector<int>, b_detail::Intervals> feasible_;
    struct Singleton {
        Family family;
        Angle at;
        bool boundary;
    };
    std::vector<Singleton> singletons_;  // recompute mode, issues #42 and #85
    std::vector<LocalMaxF> out_;
    long pruned_families_ = 0, pruned_maxima_ = 0;
};

}  // namespace choi
