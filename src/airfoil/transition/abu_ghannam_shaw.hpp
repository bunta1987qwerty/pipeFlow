#pragma once
#include "../laminar/thwaites.hpp"
#include <optional>
#include <vector>

// Abu-Ghannam & Shaw (1980), J. Mech. Eng. Sci. 22(5), 213-228.
// Start of natural transition, eq. (11) with F(lambda) from eqs. (12)-(13):
//   Re_theta,S = 163 + exp[ F(lambda) - F(lambda) * Tu / 6.91 ],  Tu in percent
//   F = 6.91 + 12.75 l + 63.64 l^2   (l < 0)
//   F = 6.91 +  2.48 l - 12.27 l^2   (l > 0)
// lambda is the local value by default. The paper's history rule (section 3.3.3:
// the most negative upstream value in an adverse gradient, the largest in a
// favourable one) is optional. On an airfoil the largest favourable value is always
// the stagnation-point value (about 0.077), a flow state absent from the paper's flat
// plate data; it makes Re_theta,S jump where lambda changes sign and pins transition
// to the velocity peak over a range of Tu.
// End of transition, eq. (17): Re_x,E = Re_x,S + 16.8 Re_x,S^0.8, at most 3.9e6 for Tu
// up to 0.15% (the limit the paper requires in section 3.3.2).

struct AbuGhannamShawSettings {
    double tu_percent;
    bool use_history_extreme = false;  // true: the paper's upstream-extreme rule
};

double ags_F(double lambda);
double ags_onset_re_theta(double lambda, double tu_percent);
// Surface distance (chord units) at the end of transition, from the onset state.
double ags_end_s_over_c(const LaminarPoint& onset, double reynolds, double tu_percent);

struct AgsOnset {
    LaminarPoint point;
    double lambda_used;         // lambda that entered F after the extreme rule and clamping
    double re_theta_threshold;  // Re_theta,S at onset
    bool lambda_clamped;        // lambda lay outside the fit range [-0.1, 0.1]
};

// Streaming check, for the laminar march's stop hook. Call once per station, in order.
class AgsTracker {
public:
    AgsTracker(double reynolds, AbuGhannamShawSettings settings);
    bool reached(const LaminarPoint& point);
private:
    double reynolds_;
    AbuGhannamShawSettings settings_;
    double min_lambda_ = 0, max_lambda_ = 0;
};

// First attached-flow onset in a laminar profile, interpolated between stations.
std::optional<AgsOnset> ags_onset(const std::vector<LaminarPoint>& profile, double reynolds,
                                  AbuGhannamShawSettings settings);
