#pragma once

#include "../laminar/thwaites.hpp"
#include <optional>
#include <vector>

struct HortonReattachment {
    EdgePoint edge;
    double theta_over_c;
};

// Horton-type shear-layer reattachment, with the prescribed external velocity
// interpreted as the unperturbed flow. Null means no supported root was found.
std::optional<HortonReattachment> horton_reattachment(
    const std::vector<EdgePoint>& edge, const LaminarPoint& separation,
    double transition_onset_s);
