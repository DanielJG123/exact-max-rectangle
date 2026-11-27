// Exact containment of an axis-aligned rectangle (in the axes C_theta) in P by O(1) ray shots,
// for the paper's O(log n) feasibility checks (spec/03 3.19, 3.20).
//
// Each side of the rectangle has a known point on the boundary of P (a side contact vertex,
// or a corner on its edge or at a vertex). From that point the side is shot towards both of
// its ends (prs::FieldRayShooter, coordinates in Q(t)); the side lies in P exactly when every
// shot reaches its end. P is simple, so a rectangle whose boundary lies in P lies in P.
#pragma once

#include "choi/rotation.hpp"
#include "prs/field_ray_shooter.hpp"

#include <stdexcept>

namespace choi {

class RectangleContainment {
   public:
    using FP = std::pair<FieldValue, FieldValue>;
    // A point of the boundary of P on a side: a vertex, or a point of an edge.
    struct Source {
        bool vertex;
        int index;
        FP local;  // local coordinates at the orientation
    };
    struct Stats {
        long checks = 0, shots = 0, faces = 0, max_faces = 0;
    };

    // `shooter` must be built on the vertex list of P in P's own numbering
    // (EventMap::ray_shooter()), so that P's indices are its input indices.
    explicit RectangleContainment(const prs::RayShooter& shooter) : FR_(shooter) {}

    // The rectangle [L, R] x [B, T] at th, with one boundary point per side (top, right,
    // bottom, left). Sides must be positive.
    bool contains(const Angle& th, const FieldValue& L, const FieldValue& B, const FieldValue& R, const FieldValue& T,
                  const Source& top, const Source& right, const Source& bottom, const Source& left, Stats* stats) const {
        if (stats) ++stats->checks;
        if (sgn(R - L) <= 0 || sgn(T - B) <= 0) return false;
        const FieldValue tf = FieldValue::generator(th.t), s = FieldValue(1) + tf * tf;
        const int q = ((th.q % 4) + 4) % 4;
        auto world = [&](const FP& p) {
            FieldValue x = (p.first - tf * p.second) / s, y = (p.second + tf * p.first) / s;
            for (int i = 0; i < q; ++i) {
                FieldValue nx = -y;
                y = x;
                x = nx;
            }
            return FP{x, y};
        };
        auto side = [&](const Source& src, const FP& a, const FP& b) {
            const FP o = world(src.local);
            for (const FP* end : {&a, &b}) {
                const FP e = world(*end);
                const FieldValue dx = e.first - o.first, dy = e.second - o.second;
                if (sgn(dx) == 0 && sgn(dy) == 0) continue;  // the source is this end
                prs::FieldHit<FieldValue> h;
                try {
                    h = src.vertex ? FR_.shoot_from_vertex(src.index, dx, dy)
                                   : FR_.shoot_from_edge(src.index, o.first, o.second, dx, dy);
                } catch (const std::invalid_argument&) {
                    return false;  // the source is not on its edge: not a contact
                }
                if (stats) {
                    ++stats->shots;
                    stats->faces += h.faces_visited;
                    stats->max_faces = std::max(stats->max_faces, h.faces_visited);
                }
                if (!h.reaches(FieldValue(1))) return false;
            }
            return true;
        };
        const FP TL{L, T}, TR{R, T}, BR{R, B}, BL{L, B};
        return side(top, TL, TR) && side(right, TR, BR) && side(bottom, BL, BR) && side(left, BL, TL);
    }

   private:
    prs::FieldRayShooter<FieldValue> FR_;
};

}  // namespace choi
