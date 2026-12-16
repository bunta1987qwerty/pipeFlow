#pragma once
// Parabolized (boundary-layer-type) marching solver for confined flow between arbitrary walls.
//
// The cross-section is one coordinate r in [r_left, r_right]. Each boundary is a no-slip wall or a
// symmetry plane; the metric is r^j (j=1 axisymmetric: pipe, annulus; j=0 planar: channel).
// At every station the streamwise pressure gradient is an unknown, fixed by the global mass constraint,
// so the "edge velocity" of the wall layers is part of the solution, not an input.
//
// Units: lengths in units of the hydraulic diameter D_h, velocity in units of the bulk velocity,
// density 1, kinematic viscosity 1/Re_Dh. Pressure is reported as (p0 - p)/(rho U_b^2 / 2).
#include <string>
#include <vector>

enum class BoundaryKind { wall, symmetry };
enum class TurbulenceModel { laminar, mixing_length };

struct DuctGeometry {
    std::string name;
    int j = 1;                 // 1 axisymmetric, 0 planar
    double r_left = 0, r_right = 0.5;
    BoundaryKind left = BoundaryKind::symmetry, right = BoundaryKind::wall;
};
// Pipe of diameter 1 (= D_h). Plane channel: half channel with D_h = 1 (gap 0.5). Annulus with radius ratio k = Ri/Ro and D_h = 1.
DuctGeometry pipe_geometry();
DuctGeometry channel_geometry();
DuctGeometry annulus_geometry(double radius_ratio);

struct MarchSettings {
    double reynolds = 1000;    // based on hydraulic diameter and bulk velocity
    TurbulenceModel model = TurbulenceModel::laminar;
    int cells = 200;           // cross-stream nodes - 1
    double cluster = 2.0;      // tanh clustering strength toward walls
    double x_end = 10;         // in D_h
    double dx_first = 1e-6, dx_growth = 1.03, dx_max = 0.01;  // in D_h
    int picard = 200;          // maximum Picard sweeps per step (rough walls: nu_t under-relaxed by 1/2)
    double picard_tol = 1e-9;  // converged when max |du| / U_b between sweeps falls below this
    double mixing_kappa = 0.41, van_driest_a = 26.0;
    // equivalent sand-grain roughness k_s/D_h (0: smooth). The wall distance in the mixing length and its damping is shifted by
    // dy, so nu_t > 0 at the wall. colebrook (default): dy+(k_s+) is chosen so that the inner layer l = 0.40 (y+dy)(1-exp(-(y+dy)+/26))
    // reproduces Colebrook's roughness function dU+ = (2 sqrt 8/ln 10) ln(1 + 0.3046 k_s+). cebeci_chang: the published
    // dy+ = 0.9 [sqrt(k_s+) - k_s+ exp(-k_s+/6)] (Cebeci & Chang 1978), which gives 10-14% low fully rough friction in this model.
    double roughness = 0;
    enum class RoughnessModel { colebrook, cebeci_chang } roughness_model = RoughnessModel::colebrook;
};

struct Station {
    double x;                  // x/D_h
    double pressure_drop;      // (p0 - p)/(rho U_b^2/2)
    double u_max;              // peak velocity / U_b
    double cf_left, cf_right;  // tau_w/(rho U_b^2/2) at walls (0 at symmetry planes)
    double delta_star, theta;  // wall-layer thicknesses (right wall) relative to u_max, in D_h
    double mass_error;
    double nut_change;         // max |nu_t(u) - nu_t used in the last sweep| / max nu_t: Picard convergence of the closure
    int sweeps;                // Picard sweeps used
    bool converged;            // max |du| fell below picard_tol within picard sweeps
};

struct Profile { double x; std::vector<double> r, u, nu_t; };

struct MarchResult {
    std::vector<Station> stations;
    std::vector<Profile> profiles;
    int nonconverged_stations = 0;
};

MarchResult march_duct(const DuctGeometry& g, const MarchSettings& s, const std::vector<double>& profile_x);
