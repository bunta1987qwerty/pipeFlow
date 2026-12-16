#include "separated.hpp"
#include <cmath>
#include <stdexcept>

SeparatedTransition mayle_short_bubble(const LaminarPoint& separation, double reynolds) {
    double u = separation.edge.velocity;
    double theta = separation.theta_over_c;
    if (!(std::isfinite(reynolds) && reynolds > 0 && std::isfinite(u) && u > 0 &&
          std::isfinite(theta) && theta > 0 && separation.lambda <= -0.09))
        throw std::runtime_error("Invalid laminar-separation state for Mayle correlation");
    double re_theta = reynolds * u * theta;
    double unit = std::pow(re_theta, 0.7) / (reynolds * u);
    return {separation.edge.s + 300 * unit,
            separation.edge.s + 700 * unit, re_theta};
}
