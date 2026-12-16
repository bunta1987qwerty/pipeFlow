#include "pohlhausen.hpp"
#include "../../numerics/derivative.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
double displacement_ratio(double k) { return .3 - k/120.; }
double momentum_ratio(double k) { return 37./315. - k/945. - k*k/9072.; }
double lambda_of_k(double k) { double b = momentum_ratio(k); return k*b*b; }

double k_from_lambda(double lambda) {
    // RK stages can slightly overshoot separation; continue the zero-shear
    // endpoint only far enough to locate the event on the completed step.
    if (lambda <= lambda_of_k(-12)) return -12;
    if (lambda > lambda_of_k(12) + 1e-10)
        throw std::runtime_error("Pohlhausen favorable-gradient parameter exceeds quartic profile range: lambda=" +
                                 std::to_string(lambda) + "; check spacing and the prescribed edge flow");
    double low = -12, high = 12;
    for (int i = 0; i < 60; ++i) {
        double mid = (low+high)/2;
        if (lambda_of_k(mid) < lambda) low = mid;
        else high = mid;
    }
    return (low+high)/2;
}

double derivative(double u, double du, double q, double re) {
    if (!(u > 0 && q > 0 && std::isfinite(q)))
        throw std::runtime_error("Invalid Pohlhausen integration state");
    double k = k_from_lambda(re*q*du);
    double b = momentum_ratio(k), h = displacement_ratio(k)/b;
    return 2*b*(2+k/6)/(re*u) - 2*(h+2)*q*du/u;
}
}

double pohlhausen_separation_shape() {
    return displacement_ratio(-12)/momentum_ratio(-12);
}

std::vector<LaminarPoint> pohlhausen(const std::vector<EdgePoint>& edge, double re,
                                    std::optional<double> initial_theta, const LaminarStop& stop) {
    if (edge.size() < 3 || !(std::isfinite(re) && re > 0))
        throw std::runtime_error("Invalid Pohlhausen edge flow or Reynolds number");
    const std::size_t n = edge.size();
    std::vector<double> gradient(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t a = i == 0 ? 0 : i-1, b = i+1 < n ? i+1 : i;
        double ds = edge[b].s-edge[a].s;
        if (!(ds > 0 && std::isfinite(ds))) throw std::runtime_error("Invalid surface spacing");
        if (i > 0 && i+1 < n)
            gradient[i] = nonuniform_derivative(edge[a].s, edge[a].velocity,
                                                edge[i].s, edge[i].velocity,
                                                edge[b].s, edge[b].velocity);
        else gradient[i] = (edge[b].velocity-edge[a].velocity)/ds;
    }
    if (!(edge[1].velocity > 0)) throw std::runtime_error("Pohlhausen needs positive first interior velocity");
    double ds0 = edge[1].s-edge[0].s;
    double q;
    std::vector<LaminarPoint> result;
    auto advance = [&](std::size_t i, double state) {
        const auto& a = edge[i];
        const auto& b = edge[i+1];
        double ds = b.s-a.s, um = (a.velocity+b.velocity)/2;
        double dm = (gradient[i]+gradient[i+1])/2;
        double k1 = derivative(a.velocity, gradient[i], state, re);
        double k2 = derivative(um, dm, state+ds*k1/2, re);
        double k3 = derivative(um, dm, state+ds*k2/2, re);
        double k4 = derivative(b.velocity, gradient[i+1], state+ds*k3, re);
        return state+ds*(k1+2*k2+2*k3+k4)/6;
    };
    if (initial_theta) {
        if (!(edge[0].velocity > 0 && std::isfinite(*initial_theta) && *initial_theta > 0))
            throw std::runtime_error("Initial laminar theta requires positive finite theta and positive initial edge velocity");
        double initial_lambda = re*(*initial_theta)*(*initial_theta)*gradient[0];
        if (!std::isfinite(initial_lambda) || initial_lambda <= lambda_of_k(-12))
            throw std::runtime_error("Initial Pohlhausen state is separated or invalid; attached march cannot start");
        const double k = k_from_lambda(initial_lambda), b = momentum_ratio(k);
        const double h = displacement_ratio(k)/b;
        const double cf = 2*b*(2+k/6)/(re*edge[0].velocity*(*initial_theta));
        result.push_back({edge[0], *initial_theta, initial_lambda, h, cf});
        if (stop && stop(result.back())) return result;
        q = advance(0, (*initial_theta)*(*initial_theta));
    } else if (edge[0].velocity == 0) {
        double slope = edge[1].velocity/ds0;
        constexpr double stagnation_k = 7.0523231011845535;
        q = lambda_of_k(stagnation_k)/(re*slope);
    } else {
        q = 4*momentum_ratio(0)*ds0/(re*edge[0].velocity);
    }
    const double separation_lambda = lambda_of_k(-12);
    for (std::size_t i = 1; i < n; ++i) {
        const auto& p = edge[i];
        if (!(p.velocity > 0)) break;
        double lambda = re*q*gradient[i];
        if (!(std::isfinite(lambda) && std::isfinite(q) && q > 0))
            throw std::runtime_error("Invalid Pohlhausen state at s/c=" + std::to_string(p.s));
        if (lambda <= separation_lambda) {
            double nan = std::numeric_limits<double>::quiet_NaN();
            if (!result.empty() && result.back().lambda > separation_lambda) {
                const auto& old = result.back();
                double t = (separation_lambda-old.lambda)/(lambda-old.lambda);
                EdgePoint event{old.edge.x+t*(p.x-old.edge.x), old.edge.s+t*(p.s-old.edge.s),
                                old.edge.velocity+t*(p.velocity-old.edge.velocity)};
                result.push_back({event, old.theta_over_c+t*(std::sqrt(q)-old.theta_over_c),
                                  separation_lambda, nan, nan});
            } else result.push_back({p, std::sqrt(q), lambda, nan, nan});
            break;
        }
        double k = k_from_lambda(lambda), b = momentum_ratio(k), theta = std::sqrt(q);
        double h = displacement_ratio(k)/b;
        double cf = 2*b*(2+k/6)/(re*p.velocity*theta);
        result.push_back({p, theta, lambda, h, cf});
        if (stop && stop(result.back())) break;
        if (i+1 == n || edge[i+1].velocity <= 0) break;
        q = advance(i, q);
    }
    return result;
}
