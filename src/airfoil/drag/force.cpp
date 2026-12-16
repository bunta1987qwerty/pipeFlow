#include "force.hpp"
#include <cmath>
#include <stdexcept>

SurfaceForce integrate_surface_force(const std::vector<ForceStation>& stations,
                                     bool upper_surface) {
    if (stations.size() < 2) throw std::runtime_error("Surface force needs at least two stations");
    SurfaceForce force{};
    for (std::size_t i = 1; i < stations.size(); ++i) {
        const auto& a = stations[i - 1];
        const auto& b = stations[i];
        if (!(std::isfinite(a.x_over_c) && std::isfinite(a.y_over_c) &&
              std::isfinite(a.cp) && std::isfinite(a.cf_local) &&
              std::isfinite(a.ue_over_uinf) && std::isfinite(b.x_over_c) &&
              std::isfinite(b.y_over_c) && std::isfinite(b.cp) &&
              std::isfinite(b.cf_local) && std::isfinite(b.ue_over_uinf) &&
              b.x_over_c > a.x_over_c))
            throw std::runtime_error("Invalid surface force station");
        double dx = b.x_over_c - a.x_over_c;
        double dy = b.y_over_c - a.y_over_c;
        double cp = (a.cp + b.cp) / 2;
        double shear = (a.cf_local * a.ue_over_uinf * a.ue_over_uinf +
                        b.cf_local * b.ue_over_uinf * b.ue_over_uinf) / 2;
        double side = upper_surface ? 1 : -1;
        force.pressure_x += side * cp * dy;
        force.pressure_y -= side * cp * dx;
        force.friction_x += shear * dx;
        force.friction_y += shear * dy;
    }
    return force;
}

double drag_coefficient(const SurfaceForce& upper, const SurfaceForce& lower,
                        double angle_radians) {
    if (!std::isfinite(angle_radians)) throw std::runtime_error("Invalid angle of attack");
    double fx = upper.pressure_x + lower.pressure_x + upper.friction_x + lower.friction_x;
    double fy = upper.pressure_y + lower.pressure_y + upper.friction_y + lower.friction_y;
    return fx * std::cos(angle_radians) + fy * std::sin(angle_radians);
}

double lift_coefficient(const SurfaceForce& upper, const SurfaceForce& lower,
                        double angle_radians) {
    if (!std::isfinite(angle_radians)) throw std::runtime_error("Invalid angle of attack");
    double fx = upper.pressure_x + lower.pressure_x + upper.friction_x + lower.friction_x;
    double fy = upper.pressure_y + lower.pressure_y + upper.friction_y + lower.friction_y;
    return -fx * std::sin(angle_radians) + fy * std::cos(angle_radians);
}
