#pragma once
// Heated variable-property flow in a circular tube (stage 4). Parabolized marching, SI units.
//
//   d(r rho u)/dx + d(r rho v)/dr = 0
//   rho u du/dx + rho v du/dr = -dp/dx + rho g_x + (1/r) d/dr[ r (mu + mu_t) du/dr ]
//   rho u dh/dx + rho v dh/dr = (1/r) d/dr[ r (k/cp + mu_t/Pr_t) dh/dr ]
// with a uniform wall heat flux q_w into the fluid over [x_heat_start, x_heat_end], symmetry at the axis,
// and a fixed mass flux G (dp/dx from the mass constraint at each station). Properties are functions of h only, from a
// table at the (nearly constant) system pressure. Viscous dissipation and pressure work are neglected (low Mach).
// g_x is the body-force component along the flow: -9.81 for upward flow, +9.81 for downward, 0 for forced convection.
#include <string>
#include <vector>

struct PropertyTable {
    std::vector<double> h, T, rho, mu, k, cp;
    static PropertyTable load(const std::string& csv);
    struct State { double T, rho, mu, k, cp; };
    State at(double h) const;           // linear interpolation in h; throws outside the table
    double h_of_T(double T) const;      // inverse, T monotone in h
};

// Turbulence closures.
//  mixing_length: Prandtl/Nikuradse with van Driest damping in the semi-local wall coordinate (stages 3-4 baseline).
//  mk:  Myong & Kasagi (1990) low-Reynolds-number k-epsilon.
//  sst: Menter k-omega SST.
// The transport models follow the reference implementation of Otero Rodriguez, Patel, Diez Sanhueza & Pecnik
// (IJHFF 73, 2018; github.com/Fluid-Dynamics-Of-Energy-Systems-Team/RANS_Channel, matlab/turbulenceModels/{MK,KOmSST,SA}.m),
// including their optional density correction ("-rho" models): diffusion of rho*k with 1/sqrt(rho) factors, and for MK
// the semi-local y* in the damping functions.
//  sa:  Spalart & Allmaras (1994), one equation for nu~ (stored in the k field), same reference (SA.m) for the -rho form.
enum class Turbulence { mixing_length, mk, sst, sa };
// Turbulent Prandtl number: constant; Kays as written in Otero Rodriguez et al. (2019, eq. in sec. 3.2) with mu_gamma = mu_t/mu;
// Kays-Crawford with the local turbulent Peclet number Pr mu_t/mu and Pr_t,inf = 0.85; "kays" is the same form at Pr = 0.7 with
// unrounded constants (the rounded constants printed by Otero et al. do not tend to 0.85 as mu_t/mu -> infinity);
// Irrenfried & Steiner (2017) as written there, with the square-root argument 2(1/Pr_t,inf - gamma_is) in both terms
// (the printed middle term, 2(1/Pr_t,inf - Pr_t,inf), vanishes for Pr_t,inf = 1 and gives 1/Pr_t -> -infinity as Pe_t -> infinity).
enum class PrandtlT { constant, kays, kays_crawford, irrenfried_steiner };

struct ThermalSettings {
    double diameter = 0.002, mass_flux = 400, inlet_T = 301.15, wall_flux = 0;  // m, kg/m^2/s, K, W/m^2
    // wall condition in the heated section x_heat_start < x <= x_heat_end (adiabatic elsewhere): a uniform heat flux wall_flux
    // (negative: cooling), or a uniform wall temperature wall_T, whose flux follows from the wall control volume's balance
    enum class WallBC { flux, temperature } wall_bc = WallBC::flux;
    double wall_T = 0;                                                            // K
    // optional axial profile of the wall value (W/m^2 or K, per wall_bc) inside the heated section, linear in x [m];
    // it must cover the heated section. Empty: the uniform wall_flux or wall_T.
    std::vector<double> wall_profile_x, wall_profile_v;
    double x_heat_start = 0, x_heat_end = 1, x_end = 1;                          // m
    double g_x = 0;
    bool turbulent = true;
    double prandtl_t = 0.9, kappa = 0.41, van_driest_a = 26.0;
    bool local_damping = false;          // mixing length: wall coordinate of the damping from the local instead of the wall shear stress
    Turbulence turbulence = Turbulence::mixing_length;
    bool density_correction = false;     // Otero et al. "-rho" form of the transport models
    bool buoyancy_production = false;    // G_k = g_x C_t T_tau nu_t (du/dr)(drho/dr) in the k equation (GGDH, Otero et al. 2019 sec. 3.3)
    double buoyancy_time_factor = 1;     // factor on the time scale in G_k (SST: 1/0.09 turns 1/omega into k/epsilon)
    PrandtlT prandtl_model = PrandtlT::constant;
    double turbulence_convection = 1;    // factor on the convection of the turbulence variables in the heated run (0: no upstream history)
    double develop_over_d = 0;           // > 0: march an unheated length first and use its outlet as the inlet (all models)
    double eps_wall_factor = 2;   // MK wall dissipation eps_w = factor * nu k_1/y_1^2 (2 from k ~ a y^2; the reference code uses 1)
    double inlet_intensity = 0.05, inlet_viscosity_ratio = 10;  // initial k and epsilon/omega for the transport models
    int cells = 200; double cluster = 3.5;
    double dx_first_over_d = 1e-5, dx_growth = 1.03, dx_max_over_d = 0.05;
    int picard = 100;                                  // maximum Picard iterations per station (a wall-temperature step needs up to 60)
    double picard_tol_h = 1e-4, picard_tol_u = 1e-9;  // J/kg, m/s (velocity: times max(1, U_b,in [m/s]))
};

struct ThermalStation {
    double x, h_bulk, T_bulk, T_wall, q_wall, htc, nusselt_bulk, re_bulk, pr_bulk, tau_wall, pressure_drop, u_max, energy_error;
    int picard_iterations;
};
struct ThermalProfile { double x; std::vector<double> r, u, T, rho, mu_t, k, prt; };
struct ThermalResult {
    std::vector<ThermalStation> stations; std::vector<ThermalProfile> profiles; int nonconverged_steps = 0;
    int develop_nonconverged_steps = 0;   // in the isothermal development run (--develop)
    int rejected_steps = 0;               // stations retried with half the step because Picard did not converge
    std::vector<double> u_out, k_out, e_out;   // outlet fields (k = nu~ for SA; e = epsilon for MK, omega for SST)
};

ThermalResult march_heated_tube(const PropertyTable& props, const ThermalSettings& s, const std::vector<double>& profile_x,
                                const ThermalResult* inlet = nullptr);
