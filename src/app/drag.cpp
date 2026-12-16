#include "../airfoil/drag/force.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::vector<ForceStation> read_surface(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open surface: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("Empty surface file");
    std::vector<ForceStation> points;
    unsigned number = 1;
    while (std::getline(file, line)) {
        ++number;
        if (line.empty() || line.front() == '#') continue;
        for (char& c : line) if (c == ',') c = ' ';
        std::istringstream row(line);
        ForceStation p{};
        if (!(row >> p.x_over_c >> p.y_over_c >> p.cp >> p.cf_local >> p.ue_over_uinf))
            throw std::runtime_error("Invalid force data at line " + std::to_string(number));
        points.push_back(p);
    }
    return points;
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) {
            std::cerr << "Usage: airfoil_drag UPPER.csv LOWER.csv ALPHA_DEG\n";
            return 2;
        }
        std::size_t count;
        double angle = std::stod(argv[3], &count);
        if (count != std::string(argv[3]).size() || !std::isfinite(angle))
            throw std::runtime_error("Invalid angle");
        auto upper = integrate_surface_force(read_surface(argv[1]), true);
        auto lower = integrate_surface_force(read_surface(argv[2]), false);
        double radians = angle * std::acos(-1.0) / 180;
        std::cout << std::setprecision(12)
                  << "pressure_Cx=" << upper.pressure_x + lower.pressure_x
                  << " pressure_Cy=" << upper.pressure_y + lower.pressure_y
                  << " friction_Cx=" << upper.friction_x + lower.friction_x
                  << " friction_Cy=" << upper.friction_y + lower.friction_y
                  << " Cl=" << lift_coefficient(upper, lower, radians)
                  << " Cd=" << drag_coefficient(upper, lower, radians) << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
