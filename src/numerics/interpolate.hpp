#pragma once
#include "../airfoil/geometry/edge.hpp"
#include <vector>

// Monotone piecewise cubic interpolation, with uniform surface-distance output.
std::vector<EdgePoint> refine_edge(const std::vector<EdgePoint>& input, double max_step);
