#include "cebeci_smith.hpp"
#include <cmath>
#include <stdexcept>

namespace {
double transition_residual(const LaminarPoint& p, double reynolds) {
    double re_s = reynolds * p.edge.velocity * p.edge.s;
    double re_theta = reynolds * p.edge.velocity * p.theta_over_c;
    if (!(std::isfinite(re_s) && re_s > 0 && std::isfinite(re_theta)))
        throw std::runtime_error("Invalid state in Cebeci-Smith transition correlation");
    return re_theta - 1.174 * (1 + 22400 / re_s) * std::pow(re_s, 0.46);
}
LaminarPoint interpolate(const LaminarPoint& a, const LaminarPoint& b, double t) {
    return {{a.edge.x+t*(b.edge.x-a.edge.x), a.edge.s+t*(b.edge.s-a.edge.s),
             a.edge.velocity+t*(b.edge.velocity-a.edge.velocity)},
            a.theta_over_c+t*(b.theta_over_c-a.theta_over_c),
            a.lambda+t*(b.lambda-a.lambda), a.h12+t*(b.h12-a.h12),
            a.cf_local+t*(b.cf_local-a.cf_local)};
}
}

bool cebeci_smith_reached(const LaminarPoint& point, double reynolds) {
    if (!(std::isfinite(reynolds) && reynolds > 0))
        throw std::runtime_error("Invalid Reynolds number in transition model");
    if (!std::isfinite(point.h12) || point.edge.s <= 0) return false;
    return transition_residual(point, reynolds) >= 0;
}

std::optional<LaminarPoint> cebeci_smith_onset(const std::vector<LaminarPoint>& profile,
                                              double reynolds) {
    if (!(std::isfinite(reynolds) && reynolds > 0))
        throw std::runtime_error("Invalid Reynolds number in transition model");
    const LaminarPoint* previous = nullptr;
    for (const auto& p : profile) {
        // A separation event has unavailable attached-flow H. The threshold
        // in lambda is model-dependent, so do not assume Thwaites' -0.09.
        if (!std::isfinite(p.h12)) {
            // Separation is represented by an endpoint with unavailable H.
            // The transition residual itself needs only s, Ue and theta. If
            // it has crossed within the last attached-to-separation interval,
            // silently selecting separation would lose a possible earlier
            // natural transition. Refine the grid to resolve the ordering.
            if (previous && p.edge.s > previous->edge.s &&
                transition_residual(p, reynolds) >= 0)
                throw std::runtime_error("Natural transition and laminar separation share a numerical interval; refine PIPEFLOW_MAX_STEP");
            break;
        }
        if (p.edge.s <= 0) continue;
        double residual = transition_residual(p, reynolds);
        if (residual >= 0) {
            if (!previous) return p; // Crossing lies before the first available profile station.
            if (!(p.edge.s > previous->edge.s))
                throw std::runtime_error("Invalid surface ordering in transition profile");
            double lo = 0, hi = 1;
            for (int i = 0; i < 50; ++i) {
                double mid = (lo+hi)/2;
                if (transition_residual(interpolate(*previous, p, mid), reynolds) >= 0) hi = mid;
                else lo = mid;
            }
            return interpolate(*previous, p, (lo+hi)/2);
        }
        previous = &p;
    }
    return std::nullopt;
}
