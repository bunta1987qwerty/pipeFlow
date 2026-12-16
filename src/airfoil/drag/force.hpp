#pragma once
#include <vector>

struct ForceStation {
    double x_over_c;
    double y_over_c;
    double cp;
    double cf_local;
    double ue_over_uinf;
};

struct SurfaceForce {
    double pressure_x;
    double pressure_y;
    double friction_x;
    double friction_y;
};

// Stations run from leading to trailing edge on both surfaces. Cf is referenced
// to local edge dynamic pressure. Positive Cf acts toward increasing x;
// use negative Cf where the wall flow moves toward decreasing x.
SurfaceForce integrate_surface_force(const std::vector<ForceStation>& stations,
                                     bool upper_surface);
double drag_coefficient(const SurfaceForce& upper, const SurfaceForce& lower,
                        double angle_radians);
double lift_coefficient(const SurfaceForce& upper, const SurfaceForce& lower,
                        double angle_radians);
