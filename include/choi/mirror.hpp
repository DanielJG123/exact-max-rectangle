// The mirror image of a polygon (x -> -x), for the procedures the paper gives for one
// placement of contacts and, by its "up to symmetry", also means for the mirror placement
// (types B2 and B3, spec/03 3.10): running the same procedure on the mirror image finds them.
//
// A rectangle found in the mirror image maps back with the same area. Its vertices and edges
// map through vertex_to_original and edge_to_original. Its orientation modulo a quarter turn
// phi (t = tan phi) becomes pi/2 - phi, i.e. t -> 1/t (t = 0 stays 0).
#pragma once

#include "choi/algebraic.hpp"
#include "prs/polygon.hpp"

#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace choi {

class Mirror {
   public:
    explicit Mirror(const prs::SimplePolygon& P) : P_(P) {
        std::vector<prs::Point> ring;
        for (int i = 0; i < P.size(); ++i) ring.emplace_back(Rational(-P.vertex(i).x), Rational(P.vertex(i).y));
        M_ = std::make_unique<prs::SimplePolygon>(ring, false);
        std::map<std::pair<Rational, Rational>, int> index;
        for (int i = 0; i < P.size(); ++i) index[{P.vertex(i).x, P.vertex(i).y}] = i;
        to_orig_.resize(static_cast<size_t>(M_->size()));
        for (int i = 0; i < M_->size(); ++i) {
            const auto it = index.find({Rational(-M_->vertex(i).x), M_->vertex(i).y});
            if (it == index.end()) throw std::logic_error("choi: mirror vertex not found");
            to_orig_[static_cast<size_t>(i)] = it->second;
        }
    }
    const prs::SimplePolygon& polygon() const { return *M_; }
    int vertex_to_original(int i) const { return i < 0 ? i : to_orig_[static_cast<size_t>(i)]; }
    // Edge i -> i+1 of the mirror image is the original edge between the two mapped vertices.
    int edge_to_original(int e) const {
        if (e < 0) return e;
        const int a = vertex_to_original(e), b = vertex_to_original(M_->next(e));
        return P_.next(a) == b ? a : b;
    }
    // t = tan(phi) of an orientation modulo a quarter turn, mapped back.
    static RealRoot t_to_original(const RealRoot& t) {
        if (t == RealRoot(Rational(0))) return t;
        return (FieldValue(Rational(1)) / FieldValue::generator(t)).to_root();
    }

   private:
    const prs::SimplePolygon& P_;
    std::unique_ptr<prs::SimplePolygon> M_;
    std::vector<int> to_orig_;
};

}  // namespace choi
