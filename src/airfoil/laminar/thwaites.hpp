#pragma once

#include "../geometry/edge.hpp"
#include <functional>
#include <optional>
#include <vector>

struct LaminarPoint {
    EdgePoint edge;
    double theta_over_c;
    double lambda;
    double h12;
    double cf_local;
};
using LaminarStop = std::function<bool(const LaminarPoint&)>;

// Empirical attached-side shape correlation, including its limiting value
// at the nominal lambda=-0.09 separation criterion.
double thwaites_attached_shape(double lambda);

std::vector<LaminarPoint> thwaites(const std::vector<EdgePoint>& edge, double reynolds,
                                  std::optional<double> initial_theta = std::nullopt,
                                  const LaminarStop& stop = {});
