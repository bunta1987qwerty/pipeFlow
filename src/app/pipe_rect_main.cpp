// Laminar developing flow in a rectangular duct (src/pipe/rect.*).
// usage: pipe_rect [--alpha A] [--ny N] [--nz N] [--cluster C] [--x-end X+] [--dx-first D] [--dx-growth G] [--dx-max D]
//                  [--picard KMAX] [--picard-tol TOL] [--profiles x1,x2,...] [--allow-unconverged 0|1] --out PREFIX
// Writes PREFIX_stations.csv (x+, pressure drop, f_app Re, K, centreline velocity, ...) and PREFIX_profiles.csv.
// Exit status 2: a station did not converge within KMAX sweeps; the output files are written but flagged.
#include "../pipe/rect.hpp"
#include "cli.hpp"
#include <cstdio>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    try {
        cli::Options o(argc, argv);
        RectSettings s;
        if (o.count("alpha")) s.alpha = cli::num(o["alpha"]);
        if (o.count("ny")) s.ny = cli::integer(o["ny"]);
        if (o.count("nz")) s.nz = cli::integer(o["nz"]);
        if (o.count("cluster")) s.cluster = cli::num(o["cluster"]);
        if (o.count("x-end")) s.x_end = cli::num(o["x-end"]);
        if (o.count("dx-first")) s.dx_first = cli::num(o["dx-first"]);
        if (o.count("dx-growth")) s.dx_growth = cli::num(o["dx-growth"]);
        if (o.count("dx-max")) s.dx_max = cli::num(o["dx-max"]);
        if (o.count("picard")) s.picard = cli::integer(o["picard"]);
        if (o.count("picard-tol")) s.picard_tol = cli::num(o["picard-tol"]);
        if (!o.count("out")) throw std::runtime_error("--out PREFIX is required");
        std::vector<double> px;
        if (o.count("profiles")) { std::stringstream ss(o["profiles"]); std::string t; while (std::getline(ss, t, ',')) px.push_back(cli::num(t)); }
        const bool allow_unconverged = o.count("allow-unconverged") && cli::integer(o["allow-unconverged"]) != 0;
        o.reject_unknown();
        cli::remove_outputs(o["out"]);
        RectResult r = march_rect(s, px);
        if (r.stations.empty()) throw std::runtime_error("no stations were computed");
        FILE* f = std::fopen((o["out"] + "_stations.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write output");
        std::fprintf(f, "# rectangular duct, alpha=%.6g (a=%.6g, b=%.6g, D_h=1), ny=%d nz=%d, max direct-solve backward error %.2g\n", s.alpha, r.a, r.b, s.ny, s.nz, r.max_backward_error);
        std::fprintf(f, "x_plus,dp_half_rho_ub2,fapp_re,dpdx_fre,fre_wall,u_center,beta,mass_error,sweeps,factorizations\n");
        for (auto& st : r.stations)
            std::fprintf(f, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.3g,%d,%d\n", st.x, st.dp, st.dp / (4 * st.x), st.dpdx / 2, st.fre_wall, st.u_center, st.beta, st.mass_error, st.sweeps, st.factorizations);
        cli::close_checked(f, o["out"] + "_stations.csv");
        f = std::fopen((o["out"] + "_profiles.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write output");
        std::fprintf(f, "x_plus,direction,coord,u\n");
        for (auto& p : r.profiles) {
            for (size_t i = 0; i < p.y.size(); ++i) std::fprintf(f, "%.9g,y,%.9g,%.9g\n", p.x, p.y[i], p.u_mid_y[i]);
            for (size_t j = 0; j < p.z.size(); ++j) std::fprintf(f, "%.9g,z,%.9g,%.9g\n", p.x, p.z[j], p.u_mid_z[j]);
        }
        cli::close_checked(f, o["out"] + "_profiles.csv");
        if (r.nonconverged_stations > 0) {   // the files are written, but the run is not a converged solution
            std::fprintf(stderr, "%s: %d stations did not reach --picard-tol %g within %d sweeps (sweeps column)%s\n",
                         allow_unconverged ? "warning" : "pipe_rect", r.nonconverged_stations, s.picard_tol, s.picard,
                         allow_unconverged ? "" : "; raise --picard or pass --allow-unconverged 1");
            if (!allow_unconverged) return 2;
        }
    } catch (const std::exception& e) { std::fprintf(stderr, "pipe_rect: %s\n", e.what()); return 1; }
    return 0;
}
