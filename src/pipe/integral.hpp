#pragma once
// The course integral methods (Thwaites; Head with Ludwieg-Tillmann) applied to the entrance of a pipe or plane channel.
//
// Difference from the airfoil: the edge (core) velocity is not prescribed. The inviscid core carries the flow that the
// wall layer displaces, so mass conservation fixes it:  U_c = U_b / (1 - delta*/a)^(1+j),  a = R (pipe, j=1) or the
// half gap (channel, j=0), and the core pressure follows from Bernoulli:  (p0 - p)/(rho U_b^2/2) = U_c^2 - 1.
// Each step solves the momentum integral and this mass constraint together (bisection on U_c).
// Units as in march.hpp: D_h = 1, U_b = 1, nu = 1/Re_Dh. Thicknesses are the planar integrals across the wall layer.
#include <string>
#include <vector>

struct IntegralStation {
    double x;            // x/D_h
    double u_core;       // U_c/U_b
    double theta, h12, delta_star;
    double lambda;       // Thwaites parameter (laminar only)
    double cf_bulk;      // tau_w/(rho U_b^2/2)
    double pressure_drop;
};

struct IntegralResult {
    std::vector<IntegralStation> stations;
    std::string stop_reason;
};

// geometry: "pipe" or "channel" (D_h = 1 in both)
IntegralResult pipe_thwaites(const std::string& geometry, double reynolds, double x_end);
IntegralResult pipe_head(const std::string& geometry, double reynolds, double x_end, double x_start, double h_start);
