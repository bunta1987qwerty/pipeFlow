#include "thickness.hpp"

#include <cmath>
#include <limits>

namespace {
struct Integrals { double d1, d2, d3; };
double quartic(double y, double parameter) {
    double y2 = y*y, y3 = y2*y, y4 = y3*y;
    return 2*y - 2*y3 + y4 + parameter/6*(y - 3*y2 + 3*y3 - y4);
}
Integrals integrate_quartic(double parameter) {
    // Composite Simpson quadrature resolves the smooth polynomial integrands.
    constexpr int n = 120;
    Integrals sum{};
    for (int i = 0; i <= n; ++i) {
        double u = quartic(static_cast<double>(i)/n, parameter);
        double weight = i == 0 || i == n ? 1 : (i % 2 ? 4 : 2);
        sum.d1 += weight * (1-u);
        sum.d2 += weight * u * (1-u);
        sum.d3 += weight * u * (1-u*u);
    }
    return {sum.d1/(3*n), sum.d2/(3*n), sum.d3/(3*n)};
}
ProfileThickness unavailable() {
    double value = std::numeric_limits<double>::quiet_NaN();
    return {value, value, value};
}
ProfileThickness checked(double delta99, double delta3, double h32) {
    // Treat a failed or overflowing reconstruction as one unavailable
    // profile, so downstream diagnostics cannot miss a partial failure.
    if (!(std::isfinite(delta99) && delta99 > 0 &&
          std::isfinite(delta3) && delta3 > 0 &&
          std::isfinite(h32) && h32 > 0)) return unavailable();
    return {delta99, delta3, h32};
}
}

ProfileThickness laminar_profile_thickness(double theta, double h12) {
    if (!(std::isfinite(theta) && theta > 0 && std::isfinite(h12))) return unavailable();
    double lo = -12, hi = 12;
    auto low_shape = integrate_quartic(lo);
    auto high_shape = integrate_quartic(hi);
    if (h12 > low_shape.d1/low_shape.d2 || h12 < high_shape.d1/high_shape.d2)
        return unavailable();
    for (int i = 0; i < 48; ++i) {
        double mid = (lo+hi)/2;
        auto integrals = integrate_quartic(mid);
        if (integrals.d1/integrals.d2 > h12) lo = mid;
        else hi = mid;
    }
    double parameter = (lo+hi)/2;
    auto integrals = integrate_quartic(parameter);
    double ylo = 0, yhi = 1;
    for (int i = 0; i < 48; ++i) {
        double mid = (ylo+yhi)/2;
        if (quartic(mid, parameter) < .99) ylo = mid;
        else yhi = mid;
    }
    double delta = theta / integrals.d2;
    return checked(delta*(ylo+yhi)/2, delta*integrals.d3, integrals.d3/integrals.d2);
}

ProfileThickness turbulent_profile_thickness(double theta, double h12) {
    if (!(std::isfinite(theta) && theta > 0 && std::isfinite(h12) && h12 > 1))
        return unavailable();
    double n = 2/(h12-1);
    double alpha = 1/n;
    double i2 = 1/(1+alpha) - 1/(1+2*alpha);
    double i3 = 1/(1+alpha) - 1/(1+3*alpha);
    double delta = theta/i2;
    return checked(delta*std::pow(.99, n), delta*i3, i3/i2);
}
