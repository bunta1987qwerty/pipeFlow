#include "horton.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

// Length of the turbulent part: 85.23 theta_sep (1-g)/(g^4-.497), g = Ue/Ue_sep.
// Coenen's Eq. 2.30 prints 4g for g^4. The growth of theta at the end of this
// function (Eq. 2.31) and (theta/Ue) dUe/ds = -.0059 at reattachment give 85.23
// and .497 only with g^4.
std::optional<HortonReattachment> horton_reattachment(
    const std::vector<EdgePoint>& edge, const LaminarPoint& separation,
    double onset_s) {
    if (edge.size() < 2 || !(std::isfinite(onset_s) && onset_s >= separation.edge.s &&
        separation.edge.velocity > 0 && separation.theta_over_c > 0))
        throw std::runtime_error("Invalid Horton separation or transition input");
    auto evaluate = [&](EdgePoint p) -> std::optional<double> {
        double ratio = p.velocity / separation.edge.velocity;
        if (!(std::pow(ratio, 4) > .497 && ratio < 1)) return std::nullopt;
        double length = separation.theta_over_c * 85.23 * (1-ratio) / (std::pow(ratio, 4)-.497);
        return p.s - onset_s - length;
    };
    for (std::size_t i = 1; i < edge.size(); ++i) {
        EdgePoint a = edge[i-1], b = edge[i];
        if (!(std::isfinite(a.s) && std::isfinite(b.s) && b.s > a.s &&
              std::isfinite(a.velocity) && std::isfinite(b.velocity)))
            throw std::runtime_error("Invalid Horton edge stations");
        if (b.s <= onset_s) continue;
        if (a.s < onset_s) {
            double t = (onset_s-a.s)/(b.s-a.s);
            a = {a.x+t*(b.x-a.x), onset_s, a.velocity+t*(b.velocity-a.velocity)};
        }
        // Restrict this linear segment to the open validity interval of
        // the reattachment relation before looking for an intersection.
        double ra = a.velocity / separation.edge.velocity;
        double rb = b.velocity / separation.edge.velocity;
        const double min_ratio = std::pow(.497, .25) + 1e-10;
        constexpr double max_ratio = 1 - 1e-10;
        double t0 = 0, t1 = 1;
        if (ra == rb) {
            if (!(ra > min_ratio && ra < max_ratio)) continue;
        } else {
            double t_min = (min_ratio-ra)/(rb-ra);
            double t_max = (max_ratio-ra)/(rb-ra);
            t0 = std::max(0.0, std::min(t_min, t_max));
            t1 = std::min(1.0, std::max(t_min, t_max));
            if (t0 >= t1) continue;
        }
        auto point_at = [&](double t) {
            return EdgePoint{a.x+t*(b.x-a.x), a.s+t*(b.s-a.s),
                             a.velocity+t*(b.velocity-a.velocity)};
        };
        EdgePoint left = point_at(t0), right = point_at(t1);
        auto fa = evaluate(left), fb = evaluate(right);
        if (!fa || !fb) continue;
        // The residual is concave on a linear velocity segment. Both ends
        // can be negative while the interior is positive, producing two
        // roots. Split at the maximum so that the first root is not missed.
        auto derivative = [&](double t) {
            double ratio = ra + t*(rb-ra);
            double cube = ratio*ratio*ratio, denominator = cube*ratio-.497;
            return (b.s-a.s) + separation.theta_over_c*85.23*(denominator+4*cube*(1-ratio))*(rb-ra)/
                                      (denominator*denominator);
        };
        if (*fa < 0 && *fb < 0 && derivative(t0) > 0 && derivative(t1) < 0) {
            double lo = t0, hi = t1;
            for (int j = 0; j < 55; ++j) {
                double mid = (lo+hi)/2;
                if (derivative(mid) > 0) lo = mid;
                else hi = mid;
            }
            EdgePoint maximum = point_at((lo+hi)/2);
            auto fm = evaluate(maximum);
            if (fm && *fm >= 0) {
                right = maximum;
                fb = fm;
            }
        }
        if (*fa == 0) right = left;
        else if (*fb == 0) left = right;
        else {
            if ((*fa < 0) == (*fb < 0)) continue;
            bool left_negative = *fa < 0;
            for (int j = 0; j < 45; ++j) {
                EdgePoint mid{(left.x+right.x)/2, (left.s+right.s)/2,
                              (left.velocity+right.velocity)/2};
                auto fm = evaluate(mid);
                if (!fm) return std::nullopt;
                if ((*fm < 0) == left_negative) left = mid;
                else right = mid;
            }
        }
        EdgePoint root{(left.x+right.x)/2, (left.s+right.s)/2,
                       (left.velocity+right.velocity)/2};
        double ratio = root.velocity / separation.edge.velocity;
        double length_over_theta = (root.s-onset_s)/separation.theta_over_c;
        double theta_ratio = (1 + .0058*length_over_theta*(1+ratio+ratio*ratio+ratio*ratio*ratio)) /
                             (ratio*ratio*ratio);
        return HortonReattachment{root, separation.theta_over_c*theta_ratio};
    }
    return std::nullopt;
}
