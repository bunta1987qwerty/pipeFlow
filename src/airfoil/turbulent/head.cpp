#include "head.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace {
struct State { double theta, w; };

double h1_from_h(double h, HeadClosure closure) {
    if (!(std::isfinite(h) && h > 1.1))
        throw std::runtime_error("Head initial H12 must exceed 1.1");
    if (closure == HeadClosure::piecewise) {
        if (h <= 1.6) return 3.3 + 0.8234 / std::pow(h - 1.1, 1.287);
        return 3.3 + 1.5501 / std::pow(h - 0.6778, 3.064);
    }
    return 3.0445 + 0.8702 / std::pow(h - 1.1, 1.2721);
}
TurbulentPoint observe(EdgePoint edge, State state, double re, HeadClosure closure, TurbulentFriction friction, bool allow_trial_negative = false) {
    if (!(edge.velocity > 0 && state.theta > 0 && state.w > 0))
        throw std::runtime_error("Head march encountered invalid velocity or state");
    double h1 = state.w / (edge.velocity * state.theta);
    double limit = closure == HeadClosure::piecewise ? 3.3 : 3.0445;
    if (!(std::isfinite(h1) && h1 > limit))
        throw std::runtime_error("Head entrainment shape factor outside closure domain");
    double h;
    if (closure == HeadClosure::piecewise) {
        // The two published fits differ slightly at H=1.6. Select the
        // branch at the midpoint of their H1 values at that boundary.
        constexpr double boundary = (5.309261520316298 + 5.286714928130287) / 2;
        if (h1 >= boundary) h = 1.1 + std::pow(0.8234 / (h1 - 3.3), 1 / 1.287);
        else h = 0.6778 + std::pow(1.5501 / (h1 - 3.3), 1 / 3.064);
    } else {
        h = 1.1 + std::pow(0.8702 / (h1 - 3.0445), 1 / 1.2721);
    }
    double re_theta = re * edge.velocity * state.theta;
    double cf;
    if (friction == TurbulentFriction::green) {
        // Green et al., ARC R&M 3791, equations 17-19 (incompressible).
        // The reference fit is extrapolated outside its documented range;
        // the caller reports that condition. Never continue with an invalid
        // reference state or an unsupported negative attached-flow shear.
        double log_denom = std::log10(re_theta) - 1.02;
        if (!(std::isfinite(log_denom) && log_denom > 0))
            throw std::runtime_error("Green skin friction has invalid Reynolds number");
        double cf0 = 0.01013 / log_denom - 0.00075;
        if (!(std::isfinite(cf0) && cf0 > 0))
            throw std::runtime_error("Green skin friction has invalid reference shear");
        double h0_denom = 1 - 6.55*std::sqrt(cf0/2);
        if (!(std::isfinite(h0_denom) && h0_denom > 0))
            throw std::runtime_error("Green skin friction has invalid reference shape");
        double h0 = 1/h0_denom;
        double denom = h/h0 - .4;
        if (!(std::isfinite(denom) && denom > 0))
            throw std::runtime_error("Green skin friction outside its attached-flow domain");
        cf = cf0*(.9/denom-.5);
        if (!(std::isfinite(cf) && (cf >= 0 || allow_trial_negative)))
            throw std::runtime_error("Green skin friction became negative before the selected separation proxy");
    } else {
        cf = 0.246 * std::pow(10.0, -0.678 * h) * std::pow(re_theta, -0.268);
    }
    if (!(std::isfinite(h) && std::isfinite(cf)))
        throw std::runtime_error("Head closure produced nonfinite values");
    return {edge, state.theta, h, cf};
}
State rhs(EdgePoint edge, State state, double du_ds, double re, HeadClosure closure, TurbulentFriction friction, bool allow_trial_negative) {
    auto p = observe(edge, state, re, closure, friction, allow_trial_negative);
    double h1 = state.w / (edge.velocity * state.theta);
    return {p.cf_local / 2 - (p.h12 + 2) * state.theta * du_ds / edge.velocity,
            edge.velocity * 0.0306 / std::pow(h1 - 3, 0.6169)};
}
State add(State a, State b, double scale) {
    return {a.theta + scale * b.theta, a.w + scale * b.w};
}
}

std::vector<TurbulentPoint> head_march(const std::vector<EdgePoint>& edge,
                                        double reynolds, double theta_initial,
                                        double shape_initial, double separation_shape, HeadClosure closure,
                                        TurbulentFriction friction, TurbulentStop stop) {
    if (stop == TurbulentStop::green_zero_shear && friction != TurbulentFriction::green)
        throw std::runtime_error("Zero-shear event requires Green skin friction");
    if (edge.size() < 2 || !(std::isfinite(reynolds) && reynolds > 0) ||
        !(std::isfinite(theta_initial) && theta_initial > 0) ||
        !(std::isfinite(separation_shape) && separation_shape > shape_initial))
        throw std::runtime_error("Invalid Head initial conditions");
    // A zero edge velocity terminates this attached-flow march; malformed
    // coordinates or negative/nonfinite speeds are errors, not termination.
    // Validate the complete input even if a zero occurs before its end.
    for (std::size_t i = 0; i < edge.size(); ++i) {
        const auto& point = edge[i];
        if (!(std::isfinite(point.x) && std::isfinite(point.s) &&
              std::isfinite(point.velocity) && point.velocity >= 0) ||
            (i && !(point.s > edge[i-1].s)))
            throw std::runtime_error("Invalid Head edge station " + std::to_string(i));
    }
    State state{theta_initial, edge.front().velocity * theta_initial * h1_from_h(shape_initial, closure)};
    std::vector<TurbulentPoint> result{observe(edge.front(), state, reynolds, closure, friction)};
    if (stop == TurbulentStop::green_zero_shear && result.front().cf_local <= 0)
        throw std::runtime_error("Zero-shear march requires initially positive skin friction");
    const bool allow_trial_negative = stop == TurbulentStop::green_zero_shear;
    for (std::size_t i = 1; i < edge.size(); ++i) {
        EdgePoint a = edge[i - 1], b = edge[i];
        double ds = b.s - a.s;
        if (b.velocity == 0) break;
        EdgePoint mid{(a.x+b.x)/2, (a.s+b.s)/2, (a.velocity+b.velocity)/2};
        double derivative = (b.velocity - a.velocity) / ds;
        State k1 = rhs(a, state, derivative, reynolds, closure, friction, allow_trial_negative);
        State stage2 = add(state, k1, ds/2);
        State k2 = rhs(mid, stage2, derivative, reynolds, closure, friction, allow_trial_negative);
        State stage3 = add(state, k2, ds/2);
        State k3 = rhs(mid, stage3, derivative, reynolds, closure, friction, allow_trial_negative);
        State stage4 = add(state, k3, ds);
        State k4 = rhs(b, stage4, derivative, reynolds, closure, friction, allow_trial_negative);
        state.theta += ds * (k1.theta + 2*k2.theta + 2*k3.theta + k4.theta) / 6;
        state.w += ds * (k1.w + 2*k2.w + 2*k3.w + k4.w) / 6;
        auto next = observe(b, state, reynolds, closure, friction, allow_trial_negative);
        if (allow_trial_negative && next.cf_local > 0) {
            // An RK stage is a trial, not a physical trajectory. A nonpositive
            // trial followed by a positive endpoint makes this step unsuitable
            // for determining the first zero: request refinement instead of
            // silently claiming that no zero was encountered.
            const bool ambiguous = observe(mid, stage2, reynolds, closure, friction, true).cf_local <= 0 ||
                                   observe(mid, stage3, reynolds, closure, friction, true).cf_local <= 0 ||
                                   observe(b, stage4, reynolds, closure, friction, true).cf_local <= 0;
            if (ambiguous)
                throw std::runtime_error("Green zero-shear trial is nonpositive but step endpoint is positive; refine PIPEFLOW_MAX_STEP");
        }
        if (stop == TurbulentStop::green_zero_shear && next.cf_local <= 0) {
            // Negative values are allowed only in trial stages to bracket the
            // first zero. Never return a post-zero attached-flow prediction.
            const auto& previous = result.back();
            const double fraction = previous.cf_local / (previous.cf_local-next.cf_local);
            EdgePoint event{previous.edge.x+fraction*(next.edge.x-previous.edge.x),
                            previous.edge.s+fraction*(next.edge.s-previous.edge.s),
                            previous.edge.velocity+fraction*(next.edge.velocity-previous.edge.velocity)};
            result.push_back({event, previous.theta_over_c+fraction*(next.theta_over_c-previous.theta_over_c),
                              previous.h12+fraction*(next.h12-previous.h12), 0.});
            break;
        }
        if (stop == TurbulentStop::shape_proxy && next.h12 >= separation_shape) {
            const auto& previous = result.back();
            double fraction = (separation_shape - previous.h12) / (next.h12 - previous.h12);
            EdgePoint event{
                previous.edge.x + fraction * (next.edge.x - previous.edge.x),
                previous.edge.s + fraction * (next.edge.s - previous.edge.s),
                previous.edge.velocity + fraction * (next.edge.velocity - previous.edge.velocity)};
            result.push_back({event,
                              previous.theta_over_c + fraction * (next.theta_over_c - previous.theta_over_c),
                              separation_shape,
                              previous.cf_local + fraction * (next.cf_local - previous.cf_local)});
            break;
        }
        result.push_back(next);
    }
    return result;
}
