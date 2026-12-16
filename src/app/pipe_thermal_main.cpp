// pipe_thermal: heated variable-property tube flow (uniform wall heat flux), properties from a table in enthalpy.
// Usage: pipe_thermal --table PROPS.csv --diameter D --mass-flux G --inlet-T T (--wall-flux Q | --wall-T TW | --wall-flux-profile CSV | --wall-T-profile CSV) --heat-start X0
//                     --heat-end X1 --x-end X [--gravity GX] [--model turbulent|laminar] [--cells N] [--cluster B]
//                     [--dx-max-over-d F] [--picard K] [--prt PRT] [--profiles x1,x2] --out PREFIX     (SI units)
//                     [--turbulence ml|mk|sst|sa] [--density-correction 0|1] [--buoyancy-production 0|1] [--buoyancy-time-factor F]
//                     [--damping-shear wall|local] (mixing length)  [--turbulence-convection F] (0..1, transport models)
//                     [--prt-model constant|kays|kc|is] [--eps-wall-factor F] [--develop L_over_D] [--allow-unconverged 0|1]
// Exit status 2: a station (or the development run) did not converge; the output files are written but flagged.
#include "../pipe/thermal.hpp"
#include "cli.hpp"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
int main(int argc, char** argv) {
    try {
        cli::Options o(argc, argv);
        auto need = [&](const char* k) { if (!o.count(k)) throw std::runtime_error(std::string("missing --") + k); return cli::num(o[k]); };
        auto props = PropertyTable::load(o.count("table") ? o["table"] : throw std::runtime_error("missing --table"));
        ThermalSettings s;
        s.diameter = need("diameter"); s.mass_flux = need("mass-flux"); s.inlet_T = need("inlet-T");
        {   // wall condition: exactly one of --wall-flux Q, --wall-T TW, --wall-flux-profile FILE, --wall-T-profile FILE
            int given = int(o.count("wall-flux")) + int(o.count("wall-T")) + int(o.count("wall-flux-profile")) + int(o.count("wall-T-profile"));
            if (given != 1) throw std::runtime_error("give exactly one of --wall-flux, --wall-T, --wall-flux-profile, --wall-T-profile");
            if (o.count("wall-T") || o.count("wall-T-profile")) s.wall_bc = ThermalSettings::WallBC::temperature;
            if (o.count("wall-flux")) s.wall_flux = cli::num(o["wall-flux"]);
            if (o.count("wall-T")) s.wall_T = cli::num(o["wall-T"]);
            std::string file = o.count("wall-flux-profile") ? o["wall-flux-profile"] : o.count("wall-T-profile") ? o["wall-T-profile"] : "";
            if (!file.empty()) {   // CSV: x [m], value; lines starting with '#' and a non-numeric header are skipped
                std::ifstream in(file); if (!in) throw std::runtime_error("cannot open wall profile " + file);
                std::string line; bool first = true;
                while (std::getline(in, line)) {
                    if (line.empty() || line[0] == '#') continue;
                    auto c = line.find(','); if (c == std::string::npos) throw std::runtime_error("wall profile rows are x,value: " + line);
                    std::string a = line.substr(0, c), b = line.substr(c + 1);
                    char* e = nullptr; std::strtod(a.c_str(), &e);   // a header only on the first line, and only if x is not a number
                    bool header = first && (e == a.c_str());
                    if (!header) { double xv = cli::num(a), vv = cli::num(b); s.wall_profile_x.push_back(xv); s.wall_profile_v.push_back(vv); }
                    first = false;
                }
            }
        }
        s.x_heat_start = need("heat-start"); s.x_heat_end = need("heat-end"); s.x_end = need("x-end");
        if (o.count("gravity")) s.g_x = cli::num(o["gravity"]);
        if (o.count("model")) { if (o["model"] == "laminar") s.turbulent = false; else if (o["model"] != "turbulent") throw std::runtime_error("model must be laminar or turbulent"); }
        if (o.count("cells")) s.cells = cli::integer(o["cells"]);
        if (o.count("cluster")) s.cluster = cli::num(o["cluster"]);
        if (o.count("dx-max-over-d")) s.dx_max_over_d = cli::num(o["dx-max-over-d"]);
        if (o.count("picard")) s.picard = cli::integer(o["picard"]);
        if (o.count("prt")) s.prandtl_t = cli::num(o["prt"]);
        if (o.count("eps-wall-factor")) s.eps_wall_factor = cli::num(o["eps-wall-factor"]);
        if (o.count("turbulence")) {
            auto t = o["turbulence"];
            if (t == "ml") s.turbulence = Turbulence::mixing_length; else if (t == "mk") s.turbulence = Turbulence::mk;
            else if (t == "sst") s.turbulence = Turbulence::sst; else if (t == "sa") s.turbulence = Turbulence::sa;
            else throw std::runtime_error("turbulence must be ml, mk, sst or sa");
        }
        if (o.count("damping-shear")) {
            if (o["damping-shear"] != "wall" && o["damping-shear"] != "local") throw std::runtime_error("damping-shear must be wall or local");
            s.local_damping = o["damping-shear"] == "local";
        }
        if (o.count("turbulence-convection")) s.turbulence_convection = cli::num(o["turbulence-convection"]);
        if (o.count("density-correction")) s.density_correction = cli::integer(o["density-correction"]) != 0;
        if (o.count("buoyancy-production")) s.buoyancy_production = cli::integer(o["buoyancy-production"]) != 0;
        if (o.count("buoyancy-time-factor")) s.buoyancy_time_factor = cli::num(o["buoyancy-time-factor"]);
        if (o.count("prt-model")) {
            auto t = o["prt-model"];
            if (t == "constant") s.prandtl_model = PrandtlT::constant; else if (t == "kays") s.prandtl_model = PrandtlT::kays;
            else if (t == "kc") s.prandtl_model = PrandtlT::kays_crawford;
            else if (t == "is") s.prandtl_model = PrandtlT::irrenfried_steiner; else throw std::runtime_error("prt-model must be constant, kays, kc or is");
        }
        if (o.count("develop")) s.develop_over_d = cli::num(o["develop"]);
        // the k-eps/k-omega coupling converges linearly and slowly (~100-150 Picard iterations per step for SST)
        if (s.turbulence != Turbulence::mixing_length && !o.count("picard")) s.picard = 400;
        std::vector<double> px;
        if (o.count("profiles")) { std::stringstream ss(o["profiles"]); std::string t; while (std::getline(ss, t, ',')) px.push_back(cli::num(t)); }
        if (!o.count("out")) throw std::runtime_error("missing --out");
        const bool allow_unconverged = o.count("allow-unconverged") && cli::integer(o["allow-unconverged"]) != 0;
        o.reject_unknown();
        {   // validity warnings at inlet conditions: no closure has transition
            auto in = props.at(props.h_of_T(s.inlet_T));
            double re = s.mass_flux * s.diameter / in.mu;
            if (s.turbulent && re < 4000) std::fprintf(stderr, "warning: inlet Re = %.0f is below ~4000; the turbulence models assume turbulent flow (no transition)\n", re);
            if (!s.turbulent && re > 2300) std::fprintf(stderr, "warning: inlet Re = %.0f is above ~2300; the laminar solution assumes the flow stays laminar\n", re);
        }
        cli::remove_outputs(o["out"]);
        auto res = march_heated_tube(props, s, px);
        FILE* f = std::fopen((o["out"] + "_stations.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write " + o["out"] + "_stations.csv");
        std::fprintf(f, "x_m,x_over_d,h_bulk,T_bulk,T_wall,q_wall,htc,nu_bulk,re_bulk,pr_bulk,tau_wall,pressure_drop_pa,u_max,energy_error,picard_iterations\n");
        double worst = 0;
        for (auto& t : res.stations) {
            std::fprintf(f, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.3g,%d\n", t.x, t.x / s.diameter, t.h_bulk, t.T_bulk,
                         t.T_wall, t.q_wall, t.htc, t.nusselt_bulk, t.re_bulk, t.pr_bulk, t.tau_wall, t.pressure_drop, t.u_max, t.energy_error, t.picard_iterations);
            worst = std::max(worst, std::abs(t.energy_error));
        }
        cli::close_checked(f, o["out"] + "_stations.csv");
        f = std::fopen((o["out"] + "_profiles.csv").c_str(), "w");
        if (!f) throw std::runtime_error("cannot write " + o["out"] + "_profiles.csv");
        std::fprintf(f, "x_m,r_m,u,T,rho,mu_t,k,prt\n");
        for (auto& p : res.profiles) for (std::size_t i = 0; i < p.r.size(); ++i)
            std::fprintf(f, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6g\n", p.x, p.r[i], p.u[i], p.T[i], p.rho[i], p.mu_t[i], p.k[i], p.prt[i]);
        cli::close_checked(f, o["out"] + "_profiles.csv");
        if (res.stations.empty()) throw std::runtime_error("no stations were computed");
        auto& l = res.stations.back();
        std::cerr << "stations=" << res.stations.size() << " x_end=" << l.x << " T_bulk=" << l.T_bulk << " T_wall=" << l.T_wall
                  << " nu_bulk=" << l.nusselt_bulk << " re_bulk=" << l.re_bulk << " max_energy_error=" << worst << " picard_nonconverged_steps=" << res.nonconverged_steps
                  << " develop_nonconverged_steps=" << res.develop_nonconverged_steps << " rejected_steps=" << res.rejected_steps << "\n";
        int bad = res.nonconverged_steps + res.develop_nonconverged_steps;
        if (bad > 0 && !allow_unconverged) {   // the files are written, but the run is not a converged solution
            std::cerr << "error: " << bad << " stations did not converge within " << s.picard << " Picard sweeps, even with the step halved 6 times"
                      << " (picard_iterations column); rerun with more --picard sweeps or a smaller --dx-max-over-d, or pass --allow-unconverged\n";
            return 2;
        }
    } catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; return 1; }
}
