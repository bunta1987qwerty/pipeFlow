#pragma once
#include "../laminar/thwaites.hpp"

struct SeparatedTransition {
    double onset_s_over_c;
    double completion_s_over_c;
    double re_theta_at_separation;
};

// Mayle short-bubble onset and completion correlations, using Ue at separation.
// These estimates alone do not determine reattachment or the bubble velocity profile.
SeparatedTransition mayle_short_bubble(const LaminarPoint& separation, double reynolds);
