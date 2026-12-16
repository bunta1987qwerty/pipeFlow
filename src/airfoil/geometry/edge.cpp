#include "edge.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

std::vector<EdgePoint> read_edge_csv(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open edge flow: " + path);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("Empty edge flow: " + path);
    std::vector<EdgePoint> points;
    unsigned line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.empty() || line[0] == '#') continue;
        for (char& c : line) if (c == ',') c = ' ';
        std::istringstream row(line);
        EdgePoint p{};
        if (!(row >> p.x >> p.s >> p.velocity)) {
            throw std::runtime_error("Malformed edge flow at line " + std::to_string(line_number));
        }
        if (!std::isfinite(p.x) || !std::isfinite(p.s) ||
            !std::isfinite(p.velocity) || p.velocity < 0 ||
            (!points.empty() && p.s <= points.back().s)) {
            throw std::runtime_error("Invalid edge flow at line " + std::to_string(line_number));
        }
        if (points.empty() && std::abs(p.s) > 1e-12)
            throw std::runtime_error("Surface distance must start at zero at the flow origin");
        // Arc length cannot be shorter than chordwise displacement. Four
        // independently rounded five-decimal coordinates can contribute up
        // to 2e-5 chord to this difference; include floating-point slack.
        if (!points.empty() && p.s-points.back().s + 2.01e-5 < std::abs(p.x-points.back().x))
            throw std::runtime_error("Surface-distance increment shorter than chordwise displacement at line " +
                                     std::to_string(line_number));
        points.push_back(p);
    }
    if (points.size() < 3) throw std::runtime_error("Edge flow needs at least three stations");
    return points;
}
