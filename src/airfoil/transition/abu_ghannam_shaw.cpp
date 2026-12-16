#include "abu_ghannam_shaw.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
constexpr double kLambdaFitLimit = 0.1;  // range of the paper's Fig. 6 data

void check_settings(double reynolds, const AbuGhannamShawSettings& s) {
    if (!(std::isfinite(reynolds) && reynolds > 0))
        throw std::runtime_error("Invalid Reynolds number in Abu-Ghannam-Shaw transition model");
    if (!(std::isfinite(s.tu_percent) && s.tu_percent > 0 && s.tu_percent <= 10))
        throw std::runtime_error("Abu-Ghannam-Shaw turbulence intensity must be in (0, 10] percent");
}

double clamp_lambda(double lambda) {
    return std::clamp(lambda, -kLambdaFitLimit, kLambdaFitLimit);
}

// Lambda entering F: the upstream extreme on the side of the local sign.
double effective_lambda(double local, double min_upstream, double max_upstream, bool history) {
    if (!history) return local;
    return local < 0 ? std::min(local, min_upstream) : std::max(local, max_upstream);
}

double residual(const LaminarPoint& p, double reynolds, double tu, double lambda_eff) {
    const double re_theta = reynolds * p.edge.velocity * p.theta_over_c;
    if (!std::isfinite(re_theta))
        throw std::runtime_error("Invalid state in Abu-Ghannam-Shaw transition correlation");
    return re_theta - ags_onset_re_theta(clamp_lambda(lambda_eff), tu);
}

LaminarPoint interpolate(const LaminarPoint& a, const LaminarPoint& b, double t) {
    return {{a.edge.x+t*(b.edge.x-a.edge.x), a.edge.s+t*(b.edge.s-a.edge.s),
             a.edge.velocity+t*(b.edge.velocity-a.edge.velocity)},
            a.theta_over_c+t*(b.theta_over_c-a.theta_over_c),
            a.lambda+t*(b.lambda-a.lambda), a.h12+t*(b.h12-a.h12),
            a.cf_local+t*(b.cf_local-a.cf_local)};
}
}

double ags_F(double lambda) {
    if (!std::isfinite(lambda)) throw std::runtime_error("Nonfinite lambda in Abu-Ghannam-Shaw F");
    if (lambda < 0) return 6.91 + 12.75*lambda + 63.64*lambda*lambda;
    return 6.91 + 2.48*lambda - 12.27*lambda*lambda;
}

double ags_onset_re_theta(double lambda, double tu_percent) {
    const double f = ags_F(lambda);
    return 163.0 + std::exp(f - f*tu_percent/6.91);
}

double ags_end_s_over_c(const LaminarPoint& onset, double reynolds, double tu_percent) {
    // Re_x based on the local edge velocity and surface distance from stagnation.
    const double re_xs = reynolds * onset.edge.velocity * onset.edge.s;
    if (!(std::isfinite(re_xs) && re_xs > 0))
        throw std::runtime_error("Invalid onset state for Abu-Ghannam-Shaw transition length");
    double re_xe = re_xs + 16.8*std::pow(re_xs, 0.8);
    if (tu_percent <= 0.15) re_xe = std::max(re_xs, std::min(re_xe, 3.9e6));
    return re_xe / (reynolds * onset.edge.velocity);
}

AgsTracker::AgsTracker(double reynolds, AbuGhannamShawSettings settings)
    : reynolds_(reynolds), settings_(settings) { check_settings(reynolds, settings); }

bool AgsTracker::reached(const LaminarPoint& p) {
    if (!std::isfinite(p.h12) || p.edge.s <= 0) return false;
    const double eff = effective_lambda(p.lambda, min_lambda_, max_lambda_, settings_.use_history_extreme);
    min_lambda_ = std::min(min_lambda_, p.lambda);
    max_lambda_ = std::max(max_lambda_, p.lambda);
    return residual(p, reynolds_, settings_.tu_percent, eff) >= 0;
}

std::optional<AgsOnset> ags_onset(const std::vector<LaminarPoint>& profile, double reynolds,
                                  AbuGhannamShawSettings settings) {
    check_settings(reynolds, settings);
    const bool history = settings.use_history_extreme;
    double lo_lambda = 0, hi_lambda = 0;  // extremes over stations strictly upstream
    const LaminarPoint* previous = nullptr;
    for (const auto& p : profile) {
        if (!std::isfinite(p.h12)) {
            // Laminar-separation endpoint (H unavailable). If the transition
            // residual has already crossed inside this last interval, the order
            // of the two events is not resolved by the grid.
            if (previous && p.edge.s > previous->edge.s &&
                residual(p, reynolds, settings.tu_percent,
                         effective_lambda(p.lambda, lo_lambda, hi_lambda, history)) >= 0)
                throw std::runtime_error("Natural transition and laminar separation share a numerical interval; refine PIPEFLOW_MAX_STEP");
            break;
        }
        if (p.edge.s > 0) {
            const double eff = effective_lambda(p.lambda, lo_lambda, hi_lambda, history);
            if (residual(p, reynolds, settings.tu_percent, eff) >= 0) {
                if (!previous) {
                    return AgsOnset{p, clamp_lambda(eff), ags_onset_re_theta(clamp_lambda(eff), settings.tu_percent),
                                    std::abs(eff) > kLambdaFitLimit};
                }
                double lo = 0, hi = 1;
                for (int i = 0; i < 60; ++i) {
                    const double mid = (lo+hi)/2;
                    const auto q = interpolate(*previous, p, mid);
                    if (residual(q, reynolds, settings.tu_percent,
                                 effective_lambda(q.lambda, lo_lambda, hi_lambda, history)) >= 0) hi = mid;
                    else lo = mid;
                }
                const auto q = interpolate(*previous, p, hi);
                const double e = effective_lambda(q.lambda, lo_lambda, hi_lambda, history);
                return AgsOnset{q, clamp_lambda(e), ags_onset_re_theta(clamp_lambda(e), settings.tu_percent),
                                std::abs(e) > kLambdaFitLimit};
            }
        }
        lo_lambda = std::min(lo_lambda, p.lambda);
        hi_lambda = std::max(hi_lambda, p.lambda);
        previous = &p;
    }
    return std::nullopt;
}
