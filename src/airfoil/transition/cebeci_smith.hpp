#pragma once
#include "../laminar/thwaites.hpp"
#include <optional>
#include <vector>

// First attached-flow onset before the end of the supplied laminar profile.
bool cebeci_smith_reached(const LaminarPoint& point, double reynolds);
std::optional<LaminarPoint> cebeci_smith_onset(const std::vector<LaminarPoint>& profile,
                                              double reynolds);
