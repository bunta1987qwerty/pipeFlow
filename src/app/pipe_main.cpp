// pipe_march: developing flow in a pipe, plane channel or annulus (parabolized marching solver).
// Usage: pipe_march --geometry pipe|channel|annulus [--ratio K] --re RE_DH [--model laminar|mixing_length]
//                   --x-end X [--cells N] [--dx-max DX] [--roughness KS_OVER_DH [--roughness-model colebrook|cebeci_chang]] [--profiles x1,x2,...]
//                   [--picard KMAX] [--picard-tol TOL] [--allow-unconverged 0|1] --out PREFIX
// Exit status 2: a station did not converge within KMAX sweeps; the output files are written but flagged.
// Writes PREFIX_stations.csv and PREFIX_profiles.csv. Lengths are in hydraulic diameters.
#include "../pipe/march.hpp"
#include "cli.hpp"
#include <cstdio>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    try {
        cli::Options opt(argc, argv);
        auto need = [&](const char* k) {
            if (!opt.count(k)) throw std::runtime_error(std::string("missing --") + k);
            return opt[k];
        };
        std::string geo = need("geometry");
        DuctGeometry g = geo == "pipe" ? pipe_geometry() : geo == "channel" ? channel_geometry()
                       : geo == "annulus" ? annulus_geometry(cli::num(need("ratio")))
                       : throw std::runtime_error("geometry must be pipe, channel or annulus");
        MarchSettings s;
        s.reynolds = cli::num(need("re"));
        std::string model = opt.count("model") ? opt["model"] : "laminar";
        if (model == "mixing_length") s.model = TurbulenceModel::mixing_length;
        else if (model != "laminar") throw std::runtime_error("model must be laminar or mixing_length");
        s.x_end = cli::num(need("x-end"));
        if (opt.count("cells")) s.cells = cli::integer(opt["cells"]);
        if (opt.count("dx-max")) s.dx_max = cli::num(opt["dx-max"]);
        if (opt.count("dx-first")) s.dx_first = cli::num(opt["dx-first"]);
        if (opt.count("growth")) s.dx_growth = cli::num(opt["growth"]);
        if (opt.count("cluster")) s.cluster = cli::num(opt["cluster"]);
        if (opt.count("picard")) s.picard = cli::integer(opt["picard"]);
        if (opt.count("picard-tol")) s.picard_tol = cli::num(opt["picard-tol"]);
        const bool allow_unconverged = opt.count("allow-unconverged") && cli::integer(opt["allow-unconverged"]) != 0;
        if (opt.count("roughness")) s.roughness = cli::num(opt["roughness"]);
        if (opt.count("roughness-model")) {
            if (opt["roughness-model"] == "cebeci_chang") s.roughness_model = MarchSettings::RoughnessModel::cebeci_chang;
            else if (opt["roughness-model"] != "colebrook") throw std::runtime_error("--roughness-model must be colebrook or cebeci_chang");
        }
        if (s.roughness < 0) throw std::runtime_error("--roughness must be >= 0");
        if (s.roughness > 0 && s.model == TurbulenceModel::laminar) throw std::runtime_error("--roughness needs --model mixing_length");
        std::vector<double> px;
        if (opt.count("profiles")) {
            std::stringstream ss(opt["profiles"]); std::string t;
            while (std::getline(ss, t, ',')) px.push_back(cli::num(t));
        }
        std::string out = need("out");
        opt.reject_unknown();
        // validity warnings: neither closure has transition
        if (s.model == TurbulenceModel::mixing_length && s.reynolds < 4000)
            std::fprintf(stderr, "warning: Re = %g is below ~4000; the mixing length assumes fully turbulent flow (no transition model)\n", s.reynolds);
        if (s.model == TurbulenceModel::laminar && s.reynolds > 2300)
            std::fprintf(stderr, "warning: Re = %g is above ~2300; a laminar solution is only valid if the flow stays laminar\n", s.reynolds);
        if (s.roughness > 1.0 / 30) std::fprintf(stderr, "warning: k_s/D_h = %g exceeds Nikuradse's largest (1/30); untested\n", s.roughness);
        cli::remove_outputs(out);
        auto res = march_duct(g, s, px);
        FILE* f = std::fopen((out + "_stations.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write " + out + "_stations.csv");
        std::fprintf(f, "x_over_dh,x_plus,pressure_drop,u_max,cf_left,cf_right,delta_star_over_dh,theta_over_dh,mass_error,nut_change,sweeps\n");
        double worst = 0, worst_nut = 0;
        for (auto& st : res.stations) {
            std::fprintf(f, "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.3g,%.3g,%d\n", st.x, st.x / s.reynolds,
                         st.pressure_drop, st.u_max, st.cf_left, st.cf_right, st.delta_star, st.theta, st.mass_error, st.nut_change, st.sweeps);
            worst = std::max(worst, st.mass_error); worst_nut = std::max(worst_nut, st.nut_change);
        }
        cli::close_checked(f, out + "_stations.csv");
        f = std::fopen((out + "_profiles.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write " + out + "_profiles.csv");
        std::fprintf(f, "x_over_dh,r_over_dh,u_over_ub,nu_t_times_re\n");
        for (auto& p : res.profiles)
            for (std::size_t i = 0; i < p.r.size(); ++i)
                std::fprintf(f, "%.10g,%.10g,%.10g,%.10g\n", p.x, p.r[i], p.u[i], p.nu_t[i] * s.reynolds);
        cli::close_checked(f, out + "_profiles.csv");
        if (res.stations.empty()) throw std::runtime_error("no stations were computed");
        auto& last = res.stations.back();
        std::cerr << "geometry=" << g.name << " re_dh=" << s.reynolds << " model=" << model << " cells=" << s.cells
                  << " stations=" << res.stations.size() << " x_end=" << last.x << " u_max=" << last.u_max
                  << " pressure_drop=" << last.pressure_drop << " cf_right=" << last.cf_right
                  << " max_mass_error=" << worst << " max_nut_change=" << worst_nut << " nonconverged_stations=" << res.nonconverged_stations << "\n";
        if (res.nonconverged_stations > 0) {   // the files are written, but the run is not a converged solution
            std::fprintf(stderr, "%s: %d stations did not reach --picard-tol %g within %d sweeps (sweeps column)%s\n",
                         allow_unconverged ? "warning" : "error", res.nonconverged_stations, s.picard_tol, s.picard,
                         allow_unconverged ? "" : "; raise --picard or pass --allow-unconverged 1");
            if (!allow_unconverged) return 2;
        }
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
