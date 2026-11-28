#include <choi/largest.hpp>

#include <vector>

int main() {
    const std::vector<prs::Point> ring{{0, 0}, {4, 0}, {4, 3}, {0, 3}};
    const prs::SimplePolygon polygon(ring);
    const auto rectangle = choi::largest_rectangle(polygon);
    return rectangle && rectangle->area == choi::RealRoot(choi::Rational(12)) ? 0 : 1;
}
