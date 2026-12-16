// pipeflow: one command for all solvers of this code. It starts the program for the flow at hand, which lies next to it in the build folder.
//   pipeflow airfoil ...   2D, external: integral boundary layer, bubble treatments, outer flow with viscous-inviscid interaction
//   pipeflow duct ...      2D, internal: developing flow in a pipe, channel or annulus
//   pipeflow rect ...      developing laminar flow in a rectangular duct
//   pipeflow integral ...  the integral methods of the airfoil program in a duct
//   pipeflow heated ...    2D, variable properties: heated pipe at supercritical pressure with turbulence models
//   pipeflow dns ...       3D, unsteady: the same pipe without a turbulence model
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <unistd.h>
int main(int argc, char** argv) {
    struct Program { const char *flow, *file, *what, *usage; };
    static const Program programs[] = {
        {"airfoil", "ibl_airfoil", "2D airfoil: integral boundary layer, outer flow, interaction, drag",
         "  pipeflow airfoil UPPER.csv LOWER.csv RE [--transition cs|ags] [--trip X] [--restart separation|mayle|horton] [--out PREFIX]\n"
         "  pipeflow airfoil --shape SHAPE.csv RE --alpha DEGREES|--cl CL [--interaction on|off] [--panels N] [the options above]\n"
         "  pipeflow airfoil --check\n\nexample (CL 1.33, with the outer flow calculated):\n"
         "  pipeflow airfoil --shape standalone/data/naca2412_shape.csv 2200000 --cl 1.33 --trip 0.05 --out naca\n\nAll options: top of standalone/ibl_airfoil.cpp"},
        {"duct", "pipe_march", "2D developing flow in a pipe, plane channel or annulus",
         "  pipeflow duct --geometry pipe|channel|annulus --re RE_DH --x-end X [--model laminar|mixing_length] [--cells N] --out PREFIX\n\n"
         "example (lengths in hydraulic diameters):\n  pipeflow duct --geometry pipe --re 100000 --model mixing_length --x-end 100 --out pipe\n\nAll options: top of src/app/pipe_main.cpp"},
        {"rect", "pipe_rect", "developing laminar flow in a rectangular duct",
         "  pipeflow rect [--alpha ASPECT] [--ny N] [--nz N] [--x-end X+] --out PREFIX\n\nexample (square duct):\n  pipeflow rect --alpha 1 --ny 32 --nz 32 --out square\n\nAll options: top of src/app/pipe_rect_main.cpp"},
        {"integral", "pipe_integral", "integral boundary-layer methods in a duct",
         "  pipeflow integral pipe|channel RE_DH X_END laminar|turbulent OUT.csv [X_START H_START]\n\nexample:\n  pipeflow integral pipe 1000 30 laminar entrance.csv"},
        {"heated", "pipe_thermal", "2D heated pipe at supercritical pressure, with turbulence models",
         "  pipeflow heated --table PROPS.csv --diameter D --mass-flux G --inlet-T T --wall-flux Q --heat-start X0 --heat-end X1 --x-end X\n"
         "                  [--gravity GX] [--picard MAX_ITERATIONS] [--turbulence ml|mk|sst|sa] [--density-correction 0|1] [--prt PRT] --out PREFIX     (SI units)\n\n"
         "example (CO2 at 8 MPa, upward flow):\n  pipeflow heated --table cases/sco2/co2_8MPa.csv --diameter 0.0078 --mass-flux 314 --inlet-T 288.15 --wall-flux 30000 \\\n"
         "      --heat-start 0.312 --heat-end 1.521 --x-end 1.521 --gravity -9.81 --develop 100 --turbulence mk --density-correction 1 --out heated\n\nAll options: top of src/app/pipe_thermal_main.cpp"},
        {"dns", "pipe3d", "3D direct numerical simulation of a pipe, heated or not",
         "  pipeflow dns key=value ...     cells nx ngen nr nt, re (on the radius), table, qw, g, dt, cfl, steps, t_end, out, ...\n\n"
         "example (a short laminar run of a heated pipe, some seconds on 4 threads):\n  OMP_NUM_THREADS=4 pipeflow dns nx=64 ngen=0 lx=20 nr=24 nt=8 b=1.5 laminar=1 table=cases/sco2/independent/co2_8p57MPa.csv qw=6000 g=0 dt=0.02 steps=2000 out=small\n\n"
         "A turbulent run takes hours. All options: src/pipe3d/README.md"}};
    auto help = [](const char* s) { return !std::strcmp(s, "--help") || !std::strcmp(s, "-h"); };
    for (const Program& p : programs) if (argc > 1 && !std::strcmp(argv[1], p.flow)) {
        if (argc == 2 || help(argv[2])) { std::printf("%s\n\n%s\n", p.what, p.usage); return argc == 2 ? 2 : 0; }
        const std::string path = (std::filesystem::read_symlink("/proc/self/exe").parent_path()/p.file).string();
        execv(path.c_str(), argv + 1);
        std::fprintf(stderr, "pipeflow: cannot start %s (was it built?)\n", path.c_str()); return 127;
    }
    const bool ok = argc > 1 && help(argv[1]); FILE* f = ok ? stdout : stderr;
    std::fprintf(f, "usage: pipeflow FLOW [options]        pipeflow FLOW --help shows the options and an example\n\n");
    for (const Program& p : programs) std::fprintf(f, "  %-9s %-14s %s\n", p.flow, p.file, p.what);
    return ok ? 0 : 2;
}
