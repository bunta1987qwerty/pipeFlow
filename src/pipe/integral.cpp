#include "integral.hpp"
#include <cmath>
#include <functional>
#include <stdexcept>

namespace {
struct Duct { double a; int j; double u_fd; };   // wall-to-axis distance, metric exponent, fully developed peak velocity
Duct duct(const std::string& g) {
    if (g == "pipe") return {0.5, 1, 2.0};
    if (g == "channel") return {0.25, 0, 1.5};
    throw std::runtime_error("integral method geometry must be pipe or channel");
}
double core_from_mass(const Duct& d, double delta_star) {
    double f = 1 - delta_star / d.a;
    if (!(f > 0)) return INFINITY;
    return std::pow(f, -(1 + d.j));
}
// Root of residual(U) = U - core_from_mass(delta*(U)) nearest above the previous core velocity lo.
// The closures make the residual non-monotone far from the root (Thwaites' H(lambda) turns up beyond
// lambda = 0.36), so the bracket grows outward from lo in small doubling increments and the FIRST sign change
// is taken; a wide initial bracket can converge on a spurious root.
double solve_core(const std::function<double(double)>& residual, double lo) {
    if (residual(lo) > 0) return lo;
    double inc = 1e-7 * lo, hi = lo + inc;
    while (residual(hi) < 0) {
        lo = hi; inc *= 2; hi = lo + inc;
        if (hi > 1e3) throw std::runtime_error("core velocity diverged");
    }
    for (int k = 0; k < 80; ++k) {
        double m = 0.5 * (lo + hi);
        (residual(m) < 0 ? lo : hi) = m;
    }
    return 0.5 * (lo + hi);
}
double thwaites_h(double l) { return 2.61 - 3.75 * l + 5.24 * l * l; }      // course correlation, lambda >= 0
double thwaites_shear(double l) { return 0.22 + 1.57 * l - 1.8 * l * l; }
double head_h1(double h) { return 3.0445 + 0.8702 / std::pow(h - 1.1, 1.2721); }
double head_h(double h1) { return 1.1 + std::pow(0.8702 / (h1 - 3.0445), 1 / 1.2721); }
double head_entrainment(double h1) { return 0.0306 / std::pow(h1 - 3, 0.6169); }
double ludwieg_tillmann(double h, double re_theta) { return 0.246 * std::pow(10.0, -0.678 * h) * std::pow(re_theta, -0.268); }
}  // namespace

IntegralResult pipe_thwaites(const std::string& geometry, double re, double x_end) {
    Duct d = duct(geometry);
    const double nu = 1 / re;
    IntegralResult out;
    double x = 0, u = 1, integral = 0, dx = 1e-7 * re * 1e-3;
    while (x < x_end) {
        dx = std::min(dx, x_end - x);
        double lam = 0, theta = 0, h = 0, in = 0;
        auto residual = [&](double U) {
            in = integral + 0.5 * dx * (std::pow(u, 5) + std::pow(U, 5));
            theta = std::sqrt(0.45 * nu * in / std::pow(U, 6));
            lam = theta * theta * (U - u) / dx / nu;
            h = thwaites_h(lam);
            return U - core_from_mass(d, h * theta);
        };
        double U = solve_core(residual, u);
        residual(U);
        if (lam > 0.25) { out.stop_reason = "lambda_above_thwaites_range"; break; }
        if (U >= d.u_fd) { out.stop_reason = "core_velocity_reached_fully_developed_peak"; break; }
        integral = in; u = U; x += dx;
        double tau = nu * U * thwaites_shear(lam) / theta;
        out.stations.push_back({x, U, theta, h, h * theta, lam, 2 * tau, U * U - 1});
        dx = std::min(dx * 1.02, 1e-4 * re);
    }
    if (out.stop_reason.empty()) out.stop_reason = "x_end";
    return out;
}

IntegralResult pipe_head(const std::string& geometry, double re, double x_end, double x0, double h0) {
    Duct d = duct(geometry);
    IntegralResult out;
    // start: turbulent flat-plate momentum thickness (1/7 power law) at x0, with the given shape factor
    double theta = 0.036 * x0 * std::pow(re * x0, -0.2), h = h0, u = core_from_mass(d, h0 * theta);
    double w = u * head_h1(h) * theta, x = x0, dx = 1e-3 * x0;
    out.stations.push_back({x, u, theta, h, h * theta, 0, 2 * 0.5 * ludwieg_tillmann(h, re * u * theta) * u * u, u * u - 1});
    auto rates = [&](double U, double dudx, double th, double ww, double& dth, double& dw) {
        double hh = head_h(ww / (U * th));
        double cf = ludwieg_tillmann(hh, re * U * th);
        dth = cf / 2 - (hh + 2) * th / U * dudx;
        dw = U * head_entrainment(ww / (U * th));
    };
    while (x < x_end) {
        dx = std::min(dx, x_end - x);
        double th1 = 0, w1 = 0;
        auto residual = [&](double U) {
            double dudx = (U - u) / dx, a1, b1, a2, b2;
            rates(u, dudx, theta, w, a1, b1);                       // Heun step with the trial core velocity
            double tp = theta + dx * a1, wp = w + dx * b1;
            if (!(tp > 0 && wp / (U * tp) > 3.0445)) return -1.0;
            rates(U, dudx, tp, wp, a2, b2);
            th1 = theta + 0.5 * dx * (a1 + a2); w1 = w + 0.5 * dx * (b1 + b2);
            if (!(th1 > 0 && w1 / (U * th1) > 3.0445)) return -1.0;
            return U - core_from_mass(d, head_h(w1 / (U * th1)) * th1);
        };
        double U = solve_core(residual, u);
        residual(U);
        double hh = head_h(w1 / (U * th1));
        double delta = th1 * (head_h1(hh) + hh);                 // Head's layer thickness, delta = theta (H1 + H)
        theta = th1; w = w1; u = U; x += dx; h = hh;
        double cf = ludwieg_tillmann(h, re * u * theta);
        out.stations.push_back({x, u, theta, h, h * theta, 0, cf * u * u, u * u - 1});
        if (delta >= d.a) { out.stop_reason = "layer_reached_axis"; break; }
        dx = std::min(dx * 1.02, 0.01);
    }
    if (out.stop_reason.empty()) out.stop_reason = "x_end";
    return out;
}
