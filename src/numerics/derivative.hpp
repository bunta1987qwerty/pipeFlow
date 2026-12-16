#pragma once
#include <cmath>
#include <stdexcept>

// Three-point derivative at the middle station, exact for a quadratic on a
// nonuniform grid. Values represent a smooth function across the stencil.
inline double nonuniform_derivative(double xl, double yl, double xc, double yc,
                                    double xr, double yr) {
    double left = xc-xl, right = xr-xc;
    if (!(std::isfinite(xl) && std::isfinite(xc) && std::isfinite(xr) &&
          std::isfinite(yl) && std::isfinite(yc) && std::isfinite(yr) &&
          left > 0 && right > 0 && std::isfinite(left+right)))
        throw std::runtime_error("Invalid nonuniform derivative stencil");
    double backward = (yc-yl)/left, forward = (yr-yc)/right;
    double result = (right/(left+right))*backward + (left/(left+right))*forward;
    if (!std::isfinite(result)) throw std::runtime_error("Nonfinite surface derivative");
    return result;
}
