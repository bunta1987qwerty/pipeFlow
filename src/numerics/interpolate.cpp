#include "interpolate.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

std::vector<EdgePoint> refine_edge(const std::vector<EdgePoint>& input, double max_step) {
    if (input.size() < 3 || !std::isfinite(max_step) || max_step <= 0)
        throw std::runtime_error("Interpolation requires three stations and a positive step");
    const std::size_t n = input.size();
    // Bound memory and integer conversion before constructing the refined grid.
    // An accidentally tiny step or unscaled input must fail with a diagnostic.
    constexpr std::size_t max_refined_points = 2000000;
    std::size_t estimated_points = 1;
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const double ds = input[i + 1].s - input[i].s;
        const double count = std::ceil(ds / max_step);
        if (!(std::isfinite(ds) && ds > 0 && std::isfinite(count) && count >= 1 &&
              count <= static_cast<double>(max_refined_points - estimated_points)))
            throw std::runtime_error("Refined edge exceeds 2000000 points or has invalid spacing; check PIPEFLOW_MAX_STEP and surface units");
        estimated_points += static_cast<std::size_t>(count);
    }
    std::vector<double> slope(n - 1), tangent(n);
    for (std::size_t i = 0; i + 1 < n; ++i)
        slope[i] = (input[i + 1].velocity - input[i].velocity) / (input[i + 1].s - input[i].s);
    tangent.front() = slope.front();
    tangent.back() = slope.back();
    for (std::size_t i = 1; i + 1 < n; ++i) {
        if (slope[i - 1] * slope[i] <= 0) {
            tangent[i] = 0;
        } else {
            double previous = input[i].s - input[i - 1].s;
            double next = input[i + 1].s - input[i].s;
            double w1 = 2 * next + previous;
            double w2 = next + 2 * previous;
            tangent[i] = (w1 + w2) / (w1 / slope[i - 1] + w2 / slope[i]);
        }
    }
    std::vector<EdgePoint> result;
    result.reserve(estimated_points);
    result.push_back(input.front());
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const auto& a = input[i];
        const auto& b = input[i + 1];
        double ds = b.s - a.s;
        int count = static_cast<int>(std::ceil(ds / max_step));
        for (int j = 1; j <= count; ++j) {
            double t = static_cast<double>(j) / count;
            double t2 = t * t;
            double t3 = t2 * t;
            double u = (2*t3 - 3*t2 + 1)*a.velocity +
                       (t3 - 2*t2 + t)*ds*tangent[i] +
                       (-2*t3 + 3*t2)*b.velocity +
                       (t3 - t2)*ds*tangent[i + 1];
            if (u < -1e-12 || !std::isfinite(u))
                throw std::runtime_error("Invalid interpolated edge velocity");
            result.push_back({a.x + t*(b.x - a.x), a.s + t*ds, std::max(0.0, u)});
        }
    }
    return result;
}
