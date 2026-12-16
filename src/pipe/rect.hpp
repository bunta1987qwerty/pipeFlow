#pragma once
// Laminar developing flow in a rectangular duct: parabolized marching on the cross-section (y, z).
//
// Quarter duct, symmetry planes y = 0 and z = 0, walls at y = a and z = b (a <= b, aspect ratio alpha = a/b),
// scaled so the hydraulic diameter 4ab/(a+b) is 1. Velocity in units of the bulk velocity; axial coordinate
// x+ = x/(D_h Re), so the Reynolds number drops out:
//     u du/dx+ + V dy u + W dz u = -dP/dx+ + (d2u/dy2 + d2u/dz2),       du/dx+ + dV/dy + dW/dz = 0,
// with P = p/(rho U_b^2) and (V, W) = Re (v, w)/U_b. The transverse velocity is taken as the gradient of a potential,
// (V, W) = grad phi with lap phi = -du/dx+ and zero normal velocity on every boundary (the displacement flow; the
// rotational secondary flow is neglected, as in Briley 1974). For an axisymmetric or planar duct this is exactly the
// continuity equation of the Part 3 marching solver. dP/dx+ is fixed at every station by the mass constraint.
#include <vector>

struct RectSettings {
    double alpha = 1.0;          // aspect ratio a/b <= 1
    int ny = 48, nz = 48;        // cells in the quarter (y: short half-side a, z: long half-side b)
    double cluster = 1.5;        // tanh clustering toward the walls
    double x_end = 0.3;          // x+ = x/(D_h Re)
    double dx_first = 1e-7, dx_growth = 1.03, dx_max = 5e-4;
    int picard = 100;            // maximum Picard sweeps per station (near the inlet up to ~70 are needed at 64^2)
    double picard_tol = 1e-8;    // converged when max |u - u_previous sweep| < tol (u in units of U_b)
};
struct RectStation {
    double x;                    // x+
    double dp;                   // (p0 - p)/(rho U_b^2 / 2)
    double dpdx;                 // -dP/dx+ = 2 x local "pressure fRe"
    double u_center;             // centreline velocity / U_b
    double fre_wall;             // perimeter-averaged wall shear, as Fanning f Re
    double beta;                 // momentum-flux factor  integral u^2 dA / (U_b^2 A)
    double mass_error;
    int sweeps;                  // Picard sweeps used
    bool converged;              // max|du| fell below picard_tol within picard sweeps
    int factorizations;          // LU factorizations at this station (the others reuse a stale factorization)
};
struct RectProfile { double x; std::vector<double> y, u_mid_y, z, u_mid_z; };
struct RectResult {
    double a, b; std::vector<RectStation> stations; std::vector<RectProfile> profiles; int nonconverged_stations = 0;
    double max_backward_error = 0;   // largest normwise backward error ||b - A x|| / (||A|| ||x|| + ||b||) of a direct solve
};

RectResult march_rect(const RectSettings& s, const std::vector<double>& profile_x);
