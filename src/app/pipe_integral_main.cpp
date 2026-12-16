// pipe_integral: course integral methods in a duct entrance, core velocity from mass conservation.
// Usage: pipe_integral pipe|channel RE_DH X_END laminar OUT.csv
//        pipe_integral pipe|channel RE_DH X_END turbulent OUT.csv [X_START=0.05] [H_START=1.4]
#include "../pipe/integral.hpp"
#include "cli.hpp"
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
int main(int argc, char** argv) {
    try {
        if (argc < 6) throw std::runtime_error("usage: pipe_integral pipe|channel RE X_END laminar|turbulent OUT.csv [X_START H_START]");
        std::string g = argv[1], model = argv[4];
        double re = cli::num(argv[2]), xe = cli::num(argv[3]);
        if (g != "pipe" && g != "channel") throw std::runtime_error("geometry must be pipe or channel");
        if (!(re > 0) || !(xe > 0)) throw std::runtime_error("RE and X_END must be positive");
        if (model != "laminar" && model != "turbulent") throw std::runtime_error("model must be laminar or turbulent");
        if (argc > (model == "laminar" ? 6 : 8)) throw std::runtime_error("too many arguments for the " + model + " model");
        double x0 = argc > 6 ? cli::num(argv[6]) : 0.05, h0 = argc > 7 ? cli::num(argv[7]) : 1.4;
        if (model == "turbulent" && !(x0 > 0 && x0 < xe)) throw std::runtime_error("X_START must lie in (0, X_END)");
        if (model == "turbulent" && !(h0 > 1)) throw std::runtime_error("H_START must exceed 1");
        IntegralResult r = model == "laminar" ? pipe_thwaites(g, re, xe) : pipe_head(g, re, xe, x0, h0);
        FILE* f = std::fopen(argv[5], "w");
        if (!f) throw std::runtime_error("cannot write output");
        std::fprintf(f, "x_over_dh,x_plus,u_core,theta_over_dh,h12,delta_star_over_dh,lambda,cf_bulk,pressure_drop\n");
        for (auto& s : r.stations)
            std::fprintf(f, "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n", s.x, s.x / re, s.u_core, s.theta, s.h12,
                         s.delta_star, s.lambda, s.cf_bulk, s.pressure_drop);
        std::fclose(f);
        auto& l = r.stations.back();
        std::cerr << "geometry=" << g << " model=" << model << " re_dh=" << re << " stop=" << r.stop_reason << " x_end=" << l.x
                  << " x_plus_end=" << l.x / re << " u_core=" << l.u_core << " h12=" << l.h12 << " lambda=" << l.lambda
                  << " pressure_drop=" << l.pressure_drop << "\n";
    } catch (const std::exception& e) { std::cerr << "error: " << e.what() << "\n"; return 1; }
}
