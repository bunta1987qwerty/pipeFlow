#pragma once
#include "thwaites.hpp"

// Shape factor at the quartic profile's zero-wall-shear limit k=-12.
double pohlhausen_separation_shape();

// Quartic-profile momentum-integral laminar march. Stops at wall shear zero;
// the final H and Cf are NaN at that event, consistent with thwaites().
std::vector<LaminarPoint> pohlhausen(const std::vector<EdgePoint>& edge,
                                     double reynolds,
                                     std::optional<double> initial_theta = std::nullopt,
                                     const LaminarStop& stop = {});
