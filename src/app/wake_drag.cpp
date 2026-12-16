#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct LastPoint { double x, u, theta, h; };
LastPoint last_point(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open profile " + path);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Empty profile");
    LastPoint point{};
    bool found = false;
    double previous_s = 0;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        for (char& c : line) if (c == ',') c = ' ';
        std::istringstream row(line);
        double s;
        if (!(row >> point.x >> s >> point.u >> point.theta >> point.h) ||
            !(std::isfinite(point.x) && std::isfinite(s) && std::isfinite(point.u) &&
              point.u > 0 && std::isfinite(point.theta) && point.theta > 0 &&
              std::isfinite(point.h) && point.h > 1) || (found && !(s > previous_s)))
            throw std::runtime_error("Invalid or unordered turbulent profile row in " + path);
        previous_s = s;
        found = true;
    }
    if (!found || !(std::isfinite(point.x) && std::isfinite(point.u) && point.u > 0 &&
                    std::isfinite(point.theta) && point.theta > 0 &&
                    std::isfinite(point.h) && point.h > 1))
        throw std::runtime_error("Invalid final turbulent state");
    return point;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3 && argc != 4) {
            std::cerr << "Usage: wake_drag UPPER_TURBULENT.csv LOWER_TURBULENT.csv [--allow-incomplete]\n";
            return 2;
        }
        bool allow_incomplete = argc == 4 && std::string(argv[3]) == "--allow-incomplete";
        if (argc == 4 && !allow_incomplete) throw std::runtime_error("Unknown option");
        auto upper = last_point(argv[1]);
        auto lower = last_point(argv[2]);
        constexpr double trailing_edge_tolerance = 1e-6;
        auto complete = [](LastPoint p) { return std::abs(p.x - 1.) <= trailing_edge_tolerance; };
        if (upper.x < 0 || lower.x < 0 || upper.x > 1 + trailing_edge_tolerance ||
            lower.x > 1 + trailing_edge_tolerance)
            throw std::runtime_error("Final x/c lies outside the normalized airfoil chord");
        bool incomplete = !complete(upper) || !complete(lower);
        if (incomplete) {
            if (!allow_incomplete)
                throw std::runtime_error("A profile does not reach the trailing edge");
            std::cerr << "warning=incomplete_surface_momentum_proxy upper_x_over_c=" << upper.x
                      << " lower_x_over_c=" << lower.x << '\n';
        }
        auto contribution = [](LastPoint p) {
            return 2 * p.theta * std::pow(p.u, (5 + p.h) / 2);
        };
        const double upper_drag = contribution(upper), lower_drag = contribution(lower);
        if (!(std::isfinite(upper_drag) && std::isfinite(lower_drag) &&
              std::isfinite(upper_drag + lower_drag)))
            throw std::runtime_error("Nonfinite Squire-Young estimate");
        std::cout << std::setprecision(12) << "upper_contribution=" << upper_drag
                  << " lower_contribution=" << lower_drag
                  << (incomplete ? " incomplete_SY_proxy=" : " trailing_edge_SY_estimate=")
                  << upper_drag + lower_drag << '\n';
        std::cerr << "warning=trailing_edge_extrapolation_assumes_attached_asymptotic_wake"
                  << " no_wake_march=true\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
