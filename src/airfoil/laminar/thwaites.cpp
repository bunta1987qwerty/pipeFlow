#include "thwaites.hpp"
#include "../../numerics/derivative.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

double thwaites_attached_shape(double lambda) {
    if (!std::isfinite(lambda) || lambda <= -0.14)
        throw std::runtime_error("Thwaites shape correlation outside its domain");
    if (lambda < 0) return 2.088 + 0.0731/(lambda+0.14);
    return 2.61 - 3.75*lambda + 5.24*lambda*lambda;
}

std::vector<LaminarPoint> thwaites(const std::vector<EdgePoint>& edge, double reynolds,
                                  std::optional<double> initial_theta, const LaminarStop& stop) {
    if (!(std::isfinite(reynolds) && reynolds > 0))
        throw std::runtime_error("Chord Reynolds number must be positive and finite");
    std::vector<LaminarPoint> result;
    double integral = 0;
    if (initial_theta) {
        if (edge.size() < 2 || !(edge.front().velocity > 0 && std::isfinite(*initial_theta) && *initial_theta > 0))
            throw std::runtime_error("Initial laminar theta requires positive finite theta and positive initial edge velocity");
        double ds = edge[1].s - edge[0].s;
        if (!(std::isfinite(ds) && ds > 0)) throw std::runtime_error("Invalid initial surface spacing");
        double initial_lambda = reynolds * (*initial_theta) * (*initial_theta) *
                                (edge[1].velocity - edge[0].velocity) / ds;
        if (!std::isfinite(initial_lambda) || initial_lambda <= -0.09)
            throw std::runtime_error("Initial Thwaites state is separated or invalid; attached march cannot start");
        integral = reynolds*std::pow(edge.front().velocity, 6)*(*initial_theta)*(*initial_theta)/.45;
        if (!std::isfinite(integral)) throw std::runtime_error("Initial Thwaites integral is nonfinite");
        // Preserve the supplied state at the first edge station. Besides
        // making the profile faithful to the input, this permits a forced
        // transition exactly at that station without inventing a prior layer.
        const double h = thwaites_attached_shape(initial_lambda);
        const double l = initial_lambda < 0
            ? 0.22 + 1.402*initial_lambda + 0.018*initial_lambda/(initial_lambda+0.107)
            : 0.22 + 1.57*initial_lambda - 1.8*initial_lambda*initial_lambda;
        const double cf = 2*l/(reynolds*edge.front().velocity*(*initial_theta));
        result.push_back({edge.front(), *initial_theta, initial_lambda, h, cf});
        if (stop && stop(result.back())) return result;
    }
    for (std::size_t i = 1; i < edge.size(); ++i) {
        const auto& a = edge[i - 1];
        const auto& b = edge[i];
        if (b.velocity <= 0) break;
        double ds = b.s - a.s;
        // Integrate Ue^5 exactly for a velocity linear between input stations.
        // This also supplies the correct finite stagnation-point limit.
        double segment_integral = 0;
        for (int power = 0; power <= 5; ++power)
            segment_integral += std::pow(a.velocity, power) * std::pow(b.velocity, 5 - power);
        integral += ds * segment_integral / 6;
        double theta2 = 0.45 * integral / (reynolds * std::pow(b.velocity, 6));
        double derivative;
        if (i + 1 < edge.size() && edge[i + 1].velocity > 0) {
            derivative = nonuniform_derivative(a.s, a.velocity, b.s, b.velocity,
                                               edge[i+1].s, edge[i+1].velocity);
        } else {
            derivative = (b.velocity - a.velocity) / ds;
        }
        double lambda = reynolds * theta2 * derivative;
        if (!(std::isfinite(theta2) && theta2 > 0 && std::isfinite(lambda)))
            throw std::runtime_error("Invalid Thwaites state at s/c=" + std::to_string(b.s));
        // Closure values past separation do not represent an attached layer.
        // Retain the detected station with unavailable H and Cf.
        if (lambda <= -0.09) {
            double unavailable = std::numeric_limits<double>::quiet_NaN();
            if (!result.empty() && result.back().lambda > -0.09) {
                const auto& previous = result.back();
                double f = (-0.09 - previous.lambda) / (lambda - previous.lambda);
                EdgePoint event{previous.edge.x + f * (b.x - previous.edge.x),
                                previous.edge.s + f * (b.s - previous.edge.s),
                                previous.edge.velocity + f * (b.velocity - previous.edge.velocity)};
                double theta = previous.theta_over_c + f * (std::sqrt(theta2) - previous.theta_over_c);
                result.push_back({event, theta, -0.09, unavailable, unavailable});
            } else {
                result.push_back({b, std::sqrt(theta2), lambda, unavailable, unavailable});
            }
            break;
        }
        double h = thwaites_attached_shape(lambda);
        double l;
        if (lambda < 0) {
            if (lambda <= -0.14) {
                throw std::runtime_error("Thwaites closure outside range at s/c=" + std::to_string(b.s));
            }
            l = 0.22 + 1.402 * lambda + 0.018 * lambda / (lambda + 0.107);
        } else {
            l = 0.22 + 1.57 * lambda - 1.8 * lambda * lambda;
        }
        double theta = std::sqrt(theta2);
        double cf = 2 * l / (reynolds * b.velocity * theta);
        result.push_back({b, theta, lambda, h, cf});
        if (stop && stop(result.back())) break;
        if (lambda <= -0.09) break;
    }
    return result;
}
