#include "thermal.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

PropertyTable PropertyTable::load(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open property table " + path);
    PropertyTable t; std::string line; int row = 0; bool seen_line = false;
    while (std::getline(in, line)) {
        ++row;
        if (line.empty() || line[0] == '#') continue;
        const std::string where = path + " line " + std::to_string(row) + ": ";
        {   // only the first non-comment line may be a header, and only if its first field is not a number ("nan" is a number)
            std::string f0 = line.substr(0, line.find(',')); char* e = nullptr; std::strtod(f0.c_str(), &e);
            bool numeric = e != f0.c_str() && f0.find_first_not_of(" \t\r", std::size_t(e - f0.c_str())) == std::string::npos;
            if (!numeric) {
                if (!seen_line) { seen_line = true; continue; }
                throw std::runtime_error(where + "non-numeric row (only the first line may be a header)");
            }
            seen_line = true;
        }
        std::stringstream ss(line); std::string c; std::vector<double> v;
        while (std::getline(ss, c, ',')) {
            std::size_t used = 0; double val;
            try { val = std::stod(c, &used); } catch (const std::exception&) { throw std::runtime_error(where + "not a number: '" + c + "'"); }
            if (c.find_first_not_of(" \t\r", used) != std::string::npos || !std::isfinite(val)) throw std::runtime_error(where + "not a finite number: '" + c + "'");
            v.push_back(val);
        }
        if (v.size() != 6) throw std::runtime_error(where + "rows need h,T,rho,mu,k,cp");
        if (!(v[1] > 0 && v[2] > 0 && v[3] > 0 && v[4] > 0 && v[5] > 0)) throw std::runtime_error(where + "T, rho, mu, k and cp must be positive");
        if (!t.h.empty() && !(v[0] > t.h.back() && v[1] > t.T.back())) throw std::runtime_error(where + "the table must increase in h and T");
        t.h.push_back(v[0]); t.T.push_back(v[1]); t.rho.push_back(v[2]); t.mu.push_back(v[3]); t.k.push_back(v[4]); t.cp.push_back(v[5]);
    }
    if (t.h.size() < 2) throw std::runtime_error("property table is empty");
    return t;
}
PropertyTable::State PropertyTable::at(double hh) const {
    if (!(hh >= h.front() && hh <= h.back())) throw std::runtime_error("enthalpy outside the property table: " + std::to_string(hh));
    std::size_t i = std::upper_bound(h.begin(), h.end(), hh) - h.begin();
    if (i == h.size()) i = h.size() - 1;
    double f = (hh - h[i - 1]) / (h[i] - h[i - 1]);
    auto L = [&](const std::vector<double>& y) { return y[i - 1] + f * (y[i] - y[i - 1]); };
    return {L(T), L(rho), L(mu), L(k), L(cp)};
}
double PropertyTable::h_of_T(double TT) const {
    if (!(TT >= T.front() && TT <= T.back())) throw std::runtime_error("temperature outside the property table");
    std::size_t i = std::upper_bound(T.begin(), T.end(), TT) - T.begin();
    if (i == T.size()) i = T.size() - 1;
    double f = (TT - T[i - 1]) / (T[i] - T[i - 1]);
    return h[i - 1] + f * (h[i] - h[i - 1]);
}

namespace {
void thomas(std::vector<double> a, std::vector<double> b, std::vector<double> c, std::vector<double>& d) {
    std::size_t n = d.size();
    for (std::size_t i = 1; i < n; ++i) { double m = a[i] / b[i - 1]; b[i] -= m * c[i - 1]; d[i] -= m * d[i - 1]; }
    d[n - 1] /= b[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
}
}  // namespace

ThermalResult march_heated_tube(const PropertyTable& props, const ThermalSettings& s, const std::vector<double>& profile_x,
                                const ThermalResult* inlet) {
    auto require = [](bool ok, const char* what) { if (!ok) throw std::runtime_error(std::string("pipe_thermal: ") + what); };
    require(s.diameter > 0 && s.mass_flux > 0, "diameter and mass flux must be > 0");
    require(s.x_end > 0, "x_end must be > 0");
    require(s.x_heat_start >= 0 && s.x_heat_end >= s.x_heat_start, "need 0 <= heat start <= heat end");
    const bool walled = s.wall_flux != 0 || s.wall_bc == ThermalSettings::WallBC::temperature || !s.wall_profile_x.empty();
    if (!s.wall_profile_x.empty()) {
        require(s.wall_profile_x.size() == s.wall_profile_v.size() && s.wall_profile_x.size() >= 2, "wall profile needs at least two (x, value) rows");
        for (std::size_t j = 1; j < s.wall_profile_x.size(); ++j) require(s.wall_profile_x[j] > s.wall_profile_x[j - 1], "wall profile x must increase");
        require(s.wall_profile_x.front() <= s.x_heat_start && s.wall_profile_x.back() >= std::min(s.x_heat_end, s.x_end),
                "wall profile must cover the heated section");
        require(s.wall_flux == 0, "give a uniform wall value or a wall profile, not both");
    }
    require(!walled || s.x_heat_start < std::min(s.x_heat_end, s.x_end), "the heated section lies outside the tube");
    require(s.wall_bc == ThermalSettings::WallBC::flux || s.wall_flux == 0, "give a wall heat flux or a wall temperature, not both");
    require(s.cells >= 8 && s.cluster > 0, "need at least 8 cells and cluster > 0");
    require(s.x_end >= 1e-8 * s.diameter, "x_end must be at least 1e-8 D (shorter steps leave the mass-constraint pressure to roundoff)");
    {   // steps land on every break (heated-section ends, profile knots, x_end); breaks closer than 1e-8 D would force steps whose
        // mass-constraint pressure is roundoff, so they are rejected rather than skipped (identical breaks are fine)
        std::vector<double> b{0.0, s.x_end};
        if (walled) { b.push_back(s.x_heat_start); b.push_back(s.x_heat_end); b.insert(b.end(), s.wall_profile_x.begin(), s.wall_profile_x.end()); }
        std::sort(b.begin(), b.end());
        for (std::size_t j = 1; j < b.size(); ++j)
            if (b[j] > b[j - 1] && b[j] < s.x_end && b[j] - b[j - 1] < 1e-8 * s.diameter)
                throw std::runtime_error("pipe_thermal: heated-section ends, profile knots and x_end must be 0 or at least 1e-8 D apart");
    }
    require(s.dx_first_over_d > 0 && s.dx_max_over_d >= s.dx_first_over_d && s.dx_growth >= 1, "need 0 < dx_first <= dx_max and dx_growth >= 1");
    require(s.picard >= 1 && s.picard_tol_h > 0 && s.picard_tol_u > 0, "picard must be >= 1 with positive tolerances");
    require(s.turbulence_convection >= 0 && s.turbulence_convection <= 1, "the convection factor must lie between 0 and 1");
    require(!(s.local_damping && (s.turbulence != Turbulence::mixing_length || !s.turbulent)), "local damping applies to the mixing length only");
    require(s.buoyancy_time_factor > 0, "the time-scale factor must be > 0");
    require(s.prandtl_t > 0 && s.eps_wall_factor > 0, "Pr_t and the wall dissipation factor must be > 0");
    require(s.develop_over_d >= 0 && s.inlet_intensity > 0 && s.inlet_viscosity_ratio > 0, "invalid development or inlet turbulence settings");
    const bool transport = s.turbulence != Turbulence::mixing_length && s.turbulent;
    const bool mk = s.turbulence == Turbulence::mk, sa = s.turbulence == Turbulence::sa;
    require(!(sa && s.buoyancy_production), "Spalart-Allmaras has no k and no time scale, so it cannot take the buoyancy production term");
    if (s.develop_over_d > 0 && !inlet) {   // unheated, isothermal development run; its outlet becomes the inlet
        ThermalSettings d = s;
        d.develop_over_d = 0; d.turbulence_convection = 1; d.wall_flux = 0; d.wall_bc = ThermalSettings::WallBC::flux; d.wall_profile_x.clear(); d.wall_profile_v.clear(); d.g_x = 0; d.x_heat_start = 0; d.x_heat_end = 0; d.x_end = s.develop_over_d * s.diameter;
        ThermalResult dev = march_heated_tube(props, d, {});
        ThermalResult res = march_heated_tube(props, s, profile_x, &dev);
        res.develop_nonconverged_steps = dev.nonconverged_steps;   // reported separately: the development run is part of the result
        return res;
    }
    const int n = s.cells;
    const double R = s.diameter / 2;
    std::vector<double> r(n + 1), face(n + 2), V(n + 1);
    for (int i = 0; i <= n; ++i) r[i] = R * std::tanh(s.cluster * double(i) / n) / std::tanh(s.cluster);  // fine at the wall
    r[0] = 0; r[n] = R;
    face[0] = 0; face[n + 1] = R;
    for (int i = 1; i <= n; ++i) face[i] = 0.5 * (r[i - 1] + r[i]);
    for (int i = 0; i <= n; ++i) V[i] = 0.5 * (face[i + 1] * face[i + 1] - face[i] * face[i]);   // integral of r dr
    const double area = 0.5 * R * R, mdot = s.mass_flux * area;   // per radian

    const double h_in = props.h_of_T(s.inlet_T);
    auto P_in = props.at(h_in);
    // velocity tolerance scales with the inlet bulk velocity above 1 m/s: an absolute 1e-9 m/s is round-off level for fast flows
    // (at U_b = 612 m/s every step hit the cap while converged to 1e-6 m/s). Flows slower than 1 m/s keep the absolute value.
    const double tol_u = s.picard_tol_u * std::max(1.0, s.mass_flux / P_in.rho);
    const double h_wall = s.wall_bc == ThermalSettings::WallBC::temperature && s.wall_profile_x.empty() ? props.h_of_T(s.wall_T) : 0;
    std::vector<double> u(n + 1, s.mass_flux / P_in.rho), h(n + 1, h_in), v(n + 1, 0), rv(n + 1, 0), mut(n + 1, 0);
    u[n] = 0;
    { double q = 0; for (int i = 0; i <= n; ++i) q += V[i] * P_in.rho * u[i]; for (auto& x : u) x *= mdot / q; }
    std::vector<PropertyTable::State> st(n + 1, P_in);
    // ---- transport-model fields: k [m2/s2] and e = epsilon [m2/s3] (MK) or omega [1/s] (SST)
    const double cmu = 0.09, sigk = 1.4, sige = 1.3, ce1 = 1.4, ce2 = 1.8;                         // MK
    const double sk1 = 0.85, sk2 = 1.0, so1 = 0.5, so2 = 0.856, b1 = 0.075, b2 = 0.0828, bstar = 0.09, a1 = 0.31;  // SST
    const double al1 = b1 / bstar - so1 * 0.41 * 0.41 / std::sqrt(bstar), al2 = b2 / bstar - so2 * 0.41 * 0.41 / std::sqrt(bstar);
    const double c_t = 0.333;   // GGDH constant, Otero et al. 2019
    std::vector<double> kk(n + 1, 0), ee(n + 1, 0), prt(n + 1, s.prandtl_t);
    if (transport) {
        double k0 = 1.5 * std::pow(s.inlet_intensity * s.mass_flux / P_in.rho, 2), nut0 = s.inlet_viscosity_ratio * P_in.mu / P_in.rho;
        for (int i = 0; i < n; ++i) { kk[i] = k0; ee[i] = mk ? cmu * k0 * k0 / nut0 : k0 / nut0; }
        if (sa) { std::fill(kk.begin(), kk.end() - 1, nut0); std::fill(ee.begin(), ee.end(), 1.0); }   // k holds nu~; e is unused
    }
    if (inlet) {
        if (inlet->u_out.size() != u.size()) throw std::runtime_error("inlet profile size mismatch");
        u = inlet->u_out;
        if (transport) { kk = inlet->k_out; ee = inlet->e_out; }
    }
    auto wall_shear = [&](const std::vector<double>& uu) {
        double h1 = r[n] - r[n - 1], h2 = r[n] - r[n - 2];
        return st[n].mu * std::abs((uu[n - 1] * h2 * h2 - uu[n - 2] * h1 * h1) / (h1 * h2 * (h2 - h1)));
    };
    auto grad = [&](const std::vector<double>& f, int i) {   // central d/dr; 0 at the axis
        if (i == 0) return 0.0;
        if (i == n) return (f[n] - f[n - 1]) / (r[n] - r[n - 1]);
        return (f[i + 1] - f[i - 1]) / (r[i + 1] - r[i - 1]);
    };
    // wall coordinate used by MK damping: y+ with wall properties, or the semi-local y* (density correction)
    auto ywall = [&](int i, double tau_w) {
        double y = R - r[i];
        return s.density_correction ? y * std::sqrt(tau_w * st[i].rho) / st[i].mu : y * std::sqrt(tau_w * st[n].rho) / st[n].mu;
    };
    // SST blending functions F1, F2 at node i
    auto sst_blend = [&](int i, double& F1, double& F2) {
        double y = R - r[i];
        double cd = 2 * so2 * st[i].rho / ee[i] * grad(kk, i) * grad(ee, i);
        double g1 = 500 * st[i].mu / (st[i].rho * ee[i] * y * y);
        double g2 = 4 * so2 * st[i].rho * kk[i] / (y * y * std::max(cd, 1e-20));
        double g3 = std::sqrt(kk[i]) / (bstar * ee[i] * y);
        double ga = std::min(std::max(g1, g3), g2); F1 = std::tanh(ga * ga * ga * ga);
        ga = std::max(2 * g3, g1); F2 = std::tanh(ga * ga);
    };
    auto eddy_viscosity = [&](const std::vector<double>& uu) {
        double tw = wall_shear(uu);
        for (int i = 0; i < n; ++i) {
            if (sa) {
                double chi3 = std::pow(kk[i] * st[i].rho / st[i].mu, 3);
                mut[i] = st[i].rho * kk[i] * chi3 / (chi3 + 7.1 * 7.1 * 7.1);
            } else if (mk) {
                double ret = st[i].rho * kk[i] * kk[i] / (st[i].mu * ee[i]);
                double fmu = (1 - std::exp(-ywall(i, tw) / 70)) * (1 + 3.45 / std::sqrt(ret));
                mut[i] = cmu * fmu * st[i].rho * kk[i] * kk[i] / ee[i];
            } else {
                double F1, F2; sst_blend(i, F1, F2);
                double S = std::abs(grad(uu, i));
                mut[i] = st[i].rho * kk[i] * std::min(1.0 / ee[i], a1 / std::max(S * F2, 1e-30));
            }
            mut[i] = std::min(std::max(mut[i], 0.0), 1e4 * st[i].mu);
        }
        mut[n] = 0;
    };
    auto update_prt = [&]() {
        for (int i = 0; i <= n; ++i) {
            double mg = mut[i] / st[i].mu;
            if (s.prandtl_model == PrandtlT::constant || mg <= 0) { prt[i] = s.prandtl_t; continue; }
            // Kays-Crawford: 1/Pr_t = 1/(2 Pr_t,inf) + C Pe_t/sqrt(Pr_t,inf) - (C Pe_t)^2 [1 - exp(-1/(C Pe_t sqrt(Pr_t,inf)))], C = 0.3,
            // Pr_t,inf = 0.85. "kays" uses Pe_t = 0.7 mu_t/mu: the correlation quoted by Otero et al. (2019) with rounded constants
            // 0.5882, 0.228, 0.0441, 5.165 is exactly this at Pr = 0.7; the unrounded constants keep the limit Pr_t -> 0.85 (the
            // rounded ones do not). "kays_crawford" uses the local Pe_t = Pr mu_t/mu. 1 - exp(-z) = -expm1(-z) avoids cancellation.
            if (s.prandtl_model == PrandtlT::kays || s.prandtl_model == PrandtlT::kays_crawford) {
                const double pinf = 0.85, C = 0.3;
                double pe = mg * (s.prandtl_model == PrandtlT::kays ? 0.7 : st[i].mu * st[i].cp / st[i].k), X = C * pe;
                // X/sqrt(Pr_t,inf) and X^2 expm1(-a), a = 1/(X sqrt(Pr_t,inf)), cancel to O(1) as X grows: for a < 1e-3 use the
                // series X^2 expm1(-a) = -X/sqrt(p) + 1/(2p) - a/(6p) + a^2/(24p), which sums to 1/p - a/(6p) + a^2/(24p) overall
                const double aa = 1 / (X * std::sqrt(pinf));
                prt[i] = aa < 1e-3 ? 1 / (1 / pinf - aa / (6 * pinf) + aa * aa / (24 * pinf))
                                   : 1 / (0.5 / pinf + X / std::sqrt(pinf) + X * X * std::expm1(-aa));
            } else {
                const double pinf = 1.0, C = 3.0;   // Pr_t,inf = 1 as in Otero et al. 2019
                double pr = st[i].mu * st[i].cp / st[i].k, pe = mg * pr;
                double gis = 1 / (pinf + 0.1 * std::pow(pr, 0.83)), sq = std::sqrt(2 * (1 / pinf - gis));
                prt[i] = 1 / (gis + C * pe * sq + C * pe * C * pe * std::expm1(-sq / (C * pe)));
            }
        }
    };
    // wall value at x inside the heated section: uniform, or interpolated from the axial profile
    auto wall_value = [&](double x) {
        double uniform = s.wall_bc == ThermalSettings::WallBC::temperature ? s.wall_T : s.wall_flux;
        if (s.wall_profile_x.empty()) return uniform;
        const auto& px = s.wall_profile_x; const auto& pv = s.wall_profile_v;
        std::size_t j = std::upper_bound(px.begin(), px.end(), x) - px.begin();
        if (j == 0) return pv.front();
        if (j == px.size()) return pv.back();
        double t = (x - px[j - 1]) / (px[j] - px[j - 1]);
        return pv[j - 1] + t * (pv[j] - pv[j - 1]);
    };
    // flux over the step ending at x: uniform, or a varying profile at the step midpoint (second-order heat input)
    auto wall_flux = [&](double xm) { return xm > s.x_heat_start && xm < s.x_heat_end ? wall_value(xm) : 0.0; };
    auto update_mut = [&](const std::vector<double>& uu) {
        std::fill(mut.begin(), mut.end(), 0.0);
        if (!s.turbulent) return;
        if (transport) { eddy_viscosity(uu); return; }
        double h1 = r[n] - r[n - 1], h2 = r[n] - r[n - 2];
        double dudr_w = std::abs((uu[n - 1] * h2 * h2 - uu[n - 2] * h1 * h1) / (h1 * h2 * (h2 - h1)));
        double tau_w = st[n].mu * dudr_w;
        for (int i = 0; i < n; ++i) {
            double y = R - r[i], eta = std::min(y / R, 1.0), om = 1 - eta;
            double l = R * (0.14 - 0.08 * om * om - 0.06 * om * om * om * om);       // Nikuradse
            double dudr = i == 0 ? 0 : std::abs(uu[i + 1] - uu[i - 1]) / (r[i + 1] - r[i - 1]);
            double tau = tau_w;
            if (s.local_damping) {   // tau = (mu + mu_t(tau)) |du/dr|: one equation per node for m = tau/(mu |du/dr|); f(m) = 1 + c (1 - exp(-b sqrt(m)))^2 - m
                double c = st[i].rho * l * l * dudr / st[i].mu, b = y * std::sqrt(dudr * st[i].rho / st[i].mu) / s.van_driest_a, m = 1 + c;   // is concave with f(1) > 0 >= f(1 + c), so Newton from 1 + c is monotone
                for (int k = 0; k < 50 && c > 0; ++k) {
                    double q = std::sqrt(m), e = std::exp(-b * q), f = 1 + c * (1 - e) * (1 - e) - m, step = f / (c * (1 - e) * e * b / q - 1);
                    m -= step; if (std::abs(step) < 1e-13 * m) break;
                }
                tau = m * st[i].mu * dudr;
            }
            double ystar = y * std::sqrt(tau * st[i].rho) / st[i].mu;                // semi-local wall coordinate
            l *= 1 - std::exp(-ystar / s.van_driest_a);
            mut[i] = st[i].rho * l * l * dudr;
        }
    };

    ThermalResult out;
    std::vector<double> want = profile_x; std::sort(want.begin(), want.end()); std::size_t next = 0;
    double x = 0, dx = s.dx_first_over_d * s.diameter, dp = 0, heat_in = 0;
    double enthalpy_flux0 = 0; int nonconverged_steps = 0, rejected_steps = 0;
    for (int i = 0; i <= n; ++i) enthalpy_flux0 += V[i] * P_in.rho * u[i] * h[i];
    std::vector<double> a(n + 1), b(n + 1), c(n + 1), d1(n + 1), d2(n + 1);
    // Conservative marching transport equation for a turbulence scalar phi (per unit volume, like the energy equation):
    //   [G phi - G_old phi_old]/dx + radial convection = fd (1/r) d/dr[ r Gam d(fs phi)/dr ] + src - sink*phi,
    // with phi = phi_wall at the wall and symmetry at the axis. fs = fd = 1 is the conventional form.
    auto solve_scalar = [&](std::vector<double>& phi, const std::vector<double>& phi_old, const std::vector<double>& gn,
                            const std::vector<double>& G, const std::vector<double>& fm, const std::vector<double>& gam,
                            const std::vector<double>& fs, const std::vector<double>& fd, const std::vector<double>& src,
                            const std::vector<double>& sink, double phi_wall) {
        for (int i = 0; i <= n; ++i) {
            if (i == n) { a[i] = c[i] = 0; b[i] = 1; d1[i] = phi_wall; continue; }
            double De = fd[i] * face[i + 1] * 0.5 * (gam[i] + gam[i + 1]) / ((r[i + 1] - r[i]) * V[i]);
            double Dw = i == 0 ? 0 : fd[i] * face[i] * 0.5 * (gam[i] + gam[i - 1]) / ((r[i] - r[i - 1]) * V[i]);
            const double cf = s.turbulence_convection;
            double Fe = cf * fm[i + 1] / V[i], Fw = i == 0 ? 0 : cf * fm[i] / V[i];
            double diag = cf * G[i] / dx + (De + Dw) * fs[i] + sink[i], east = -De * fs[i + 1], west = i == 0 ? 0 : -Dw * fs[i - 1];
            if (Fe > 0) diag += Fe; else east += Fe;
            if (Fw > 0) west -= Fw; else diag -= Fw;
            a[i] = west; b[i] = diag; c[i] = east;
            d1[i] = cf * gn[i] * phi_old[i] / dx + src[i];
        }
        phi = d1; thomas(a, b, c, phi);
        for (int i = 0; i < n; ++i) phi[i] = std::max(phi[i], 1e-14);
    };
    auto solve_turbulence = [&](const std::vector<double>& us, const std::vector<double>& fm, const std::vector<double>& gn,
                                const std::vector<double>& k_old, const std::vector<double>& e_old) {
        std::vector<double> G(n + 1), gam(n + 1), fs(n + 1, 1.0), fd(n + 1, 1.0), src(n + 1, 0), sink(n + 1, 0);
        std::vector<double> dudr(n + 1), drdr(n + 1), F1(n + 1, 1), rho(n + 1);
        for (int i = 0; i <= n; ++i) { G[i] = st[i].rho * us[i]; dudr[i] = grad(us, i); rho[i] = st[i].rho; }
        for (int i = 0; i <= n; ++i) drdr[i] = grad(rho, i);
        const double tw = wall_shear(us), y1 = R - r[n - 1];
        if (sa) {   // rho D nu~/Dt = rho cb1 S~ nu~ - rho cw1 fw (nu~/y)^2 + diffusion + cb2 term (no trip terms)
            const double cb1 = 0.1355, cb2 = 0.622, sig = 2.0 / 3, kap2 = 0.41 * 0.41, cw1 = cb1 / kap2 + (1 + cb2) / sig;
            const bool dc = s.density_correction;
            std::vector<double> w(n + 1), ext(n + 1);   // w: the scalar whose gradient enters the cb2 term
            for (int i = 0; i <= n; ++i) {
                double nu = st[i].mu / rho[i];
                gam[i] = (nu + kk[i]) / sig * (dc ? rho[i] : 1.0); fd[i] = dc ? 1.0 : rho[i];
                w[i] = dc ? std::sqrt(rho[i]) * kk[i] : kk[i]; ext[i] = 0.5 / sig * kk[i] * (nu + kk[i]);
            }
            for (int i = 0; i < n; ++i) {
                double y = R - r[i], k2y2 = kap2 * y * y, chi = kk[i] * rho[i] / st[i].mu, chi3 = chi * chi * chi, S = std::abs(dudr[i]);
                double fv2 = 1 - chi / (1 + chi * chi3 / (chi3 + 7.1 * 7.1 * 7.1)), Sh = std::max(S + fv2 * kk[i] / k2y2, std::max(0.3 * S, 1e-10));
                double rr = std::min(kk[i] / (Sh * k2y2), 10.0), g = rr + 0.3 * (std::pow(rr, 6) - rr), fw = g * std::pow(65 / (std::pow(g, 6) + 64), 1.0 / 6);
                double gw = grad(w, i), c = cw1 * fw * rho[i] / (y * y);
                src[i] = cb1 * rho[i] * Sh * kk[i] + cb2 / sig * gw * gw * (dc ? 1.0 : rho[i]) + c * kk[i] * kk[i];
                sink[i] = 2 * c * kk[i];        // destruction, Newton-linearized
                if (dc) {                       // (1/sigma)(1/r) d/dr[ r nu~/2 (nu + nu~) drho/dr ]
                    double fe = face[i + 1] * 0.5 * (ext[i] + ext[i + 1]) * (rho[i + 1] - rho[i]) / (r[i + 1] - r[i]);
                    double fw_ = i == 0 ? 0 : face[i] * 0.5 * (ext[i] + ext[i - 1]) * (rho[i] - rho[i - 1]) / (r[i] - r[i - 1]);
                    src[i] += (fe - fw_) / V[i];
                }
            }
            std::vector<double> nt; solve_scalar(nt, k_old, gn, G, fm, gam, fs, fd, src, sink, 0.0);
            for (int i = 0; i <= n; ++i) kk[i] = 0.5 * (kk[i] + nt[i]);   // damps a period-2 Picard cycle (gain near -1); same fixed point
            return;
        }
        // buoyancy production (GGDH, radial term): G_k = g_x C_t T_tau nu_t (du/dr)(drho/dr), T_tau = k/eps or 1/omega
        auto Gk = [&](int i) {
            if (!s.buoyancy_production || s.g_x == 0) return 0.0;
            double ttau = s.buoyancy_time_factor * (mk ? kk[i] / ee[i] : 1 / ee[i]);
            return s.g_x * c_t * ttau * mut[i] / st[i].rho * dudr[i] * drdr[i];
        };
        // ---- epsilon or omega
        for (int i = 0; i < n; ++i) {
            double P = mut[i] * dudr[i] * dudr[i], gk = Gk(i);
            if (mk) {
                double ret = st[i].rho * kk[i] * kk[i] / (st[i].mu * ee[i]);
                double f2 = (1 - 2.0 / 9 * std::exp(-(ret / 6) * (ret / 6))) * std::pow(1 - std::exp(-ywall(i, tw) / 5), 2);
                gam[i] = st[i].mu + mut[i] / sige;
                if (s.density_correction) { gam[i] /= std::sqrt(st[i].rho); fs[i] = std::pow(st[i].rho, 1.5); fd[i] = 1 / st[i].rho; }
                // destruction C_e2 f2 rho eps^2/k, Newton-linearized about the current iterate: 2 c eps_it eps - c eps_it^2
                // (a lagged c eps_it eps sink lets the Picard iteration oscillate when heating starts)
                double cdes = ce2 * f2 * st[i].rho / kk[i];
                src[i] = ce1 * ee[i] / kk[i] * P + cdes * ee[i] * ee[i];
                sink[i] = 2 * cdes * ee[i];
                (void)gk;
            } else {
                double f1, f2; sst_blend(i, f1, f2); F1[i] = f1;
                double al = al1 * f1 + al2 * (1 - f1), be = b1 * f1 + b2 * (1 - f1), so = so1 * f1 + so2 * (1 - f1);
                gam[i] = st[i].mu + so * mut[i];
                if (s.density_correction) { gam[i] /= std::sqrt(st[i].rho); fs[i] = std::sqrt(st[i].rho); }
                double cd = (1 - f1) * 2 * so2 * st[i].rho / ee[i] * grad(kk, i) * grad(ee, i);
                // destruction beta rho omega^2, Newton-linearized as for epsilon
                src[i] = al * st[i].rho * dudr[i] * dudr[i] + std::max(cd, 0.0) + be * st[i].rho * ee[i] * ee[i];
                sink[i] = 2 * be * st[i].rho * ee[i] + std::max(-cd, 0.0) / ee[i];
            }
        }
        gam[n] = mk ? st[n].mu : st[n].mu; if (s.density_correction) gam[n] /= std::sqrt(st[n].rho);
        if (mk && s.density_correction) { fs[n] = std::pow(st[n].rho, 1.5); fd[n] = 1 / st[n].rho; }
        if (!mk && s.density_correction) fs[n] = std::sqrt(st[n].rho);
        // wall values: MK eps_w = nu d2k/dy2 = 2 nu k_1/y_1^2 (k ~ y^2); SST omega_w = 60 nu/(beta_1 y_1^2) (Menter)
        double e_wall = mk ? s.eps_wall_factor * st[n].mu / st[n].rho * kk[n - 1] / (y1 * y1) : 60 * st[n].mu / (b1 * st[n].rho * y1 * y1);
        std::vector<double> e_new; solve_scalar(e_new, e_old, gn, G, fm, gam, fs, fd, src, sink, e_wall);
        ee = e_new;
        // ---- k
        std::fill(fs.begin(), fs.end(), 1.0); std::fill(fd.begin(), fd.end(), 1.0);
        for (int i = 0; i <= n; ++i) {
            double sig = mk ? 1 / sigk : sk1 * F1[i] + sk2 * (1 - F1[i]);
            gam[i] = st[i].mu + (i < n ? sig * mut[i] : 0);
            if (s.density_correction) { gam[i] /= std::sqrt(st[i].rho); fs[i] = st[i].rho; fd[i] = 1 / std::sqrt(st[i].rho); }
            if (i == n) continue;
            double P = mut[i] * dudr[i] * dudr[i], gk = Gk(i);
            if (!mk) P = std::min(P, 20 * bstar * kk[i] * st[i].rho * ee[i]);
            src[i] = P + std::max(gk, 0.0);
            sink[i] = (mk ? st[i].rho * ee[i] / kk[i] : bstar * st[i].rho * ee[i]) + std::max(-gk, 0.0) / kk[i];
        }
        std::vector<double> k_new; solve_scalar(k_new, k_old, gn, G, fm, gam, fs, fd, src, sink, 0.0);
        kk = k_new;
    };

    // step ends: the heated section's ends and the wall-profile knots are landed on exactly, so the heat input of every step
    // is that of the requested distribution (a linear profile segment is integrated exactly by its midpoint value)
    std::vector<double> breaks{s.x_heat_start, s.x_heat_end};
    breaks.insert(breaks.end(), s.wall_profile_x.begin(), s.wall_profile_x.end());
    double qw = 0, P = 0; int iterations = 0; bool converged = false; std::vector<double> us, hs;
    while (x < s.x_end) {
        // land exactly (x = x_next below) on x_end and on the nearest break within 1.001 dx, so no sliver step is left
        double dx_keep = dx;   // the planned step: carried on after a step shortened to land on a break
        double nb = s.x_end;
        for (double xb : breaks) if (xb > x && xb < nb) nb = xb;   // every break is landed on (spacing validated above)
        double x_next = nb < x + 1.001 * dx ? nb : x + dx;
        dx = x_next - x;
        // a station whose Picard iteration does not converge is rejected and retried with half the step: the per-station
        // Picard gain grows with dx (the inertia rho u/dx leaves the diagonal), and with buoyancy on fine grids it can pass 1
        const double dx_plan = dx_keep, dx0 = dx, x_next0 = x_next;
        const std::vector<double> kk0 = kk, ee0 = ee, rv0 = rv, mut0 = mut, prt0 = prt; const auto st0 = st;
        for (int attempt = 0;; ++attempt) {
            const double xm = x + 0.5 * dx;   // the step lies wholly inside or outside the heated section (it lands on its ends)
            const bool heated = xm > s.x_heat_start && xm < s.x_heat_end;
            const bool fixed_T = heated && s.wall_bc == ThermalSettings::WallBC::temperature;
            qw = fixed_T ? 0.0 : wall_flux(xm);   // fixed wall temperature: set below from the wall-cell balance
            const double h_wall_x = fixed_T ? (s.wall_profile_x.empty() ? h_wall : props.h_of_T(wall_value(x + dx))) : 0.0;
            std::vector<double> un = u, hn = h, gn(n + 1), kn = kk, en = ee;
            for (int i = 0; i <= n; ++i) gn[i] = st[i].rho * un[i];            // rho u at the previous station
            us = u; hs = h; P = 0; iterations = 0; converged = false;
            for (int it = 0; it < s.picard; ++it) {
                ++iterations;
                std::vector<double> h_prev = hs, u_prev = us, k_prev = kk;
                for (int i = 0; i <= n; ++i) st[i] = props.at(hs[i]);
                const std::vector<double> mut_prev = mut;
                update_mut(us);
                // retries of a station that did not converge also average mu_t with the previous sweep (damps a cycle; same fixed point);
                // so does the damping on the local stress, where mu_t rises faster than |du/dr| and the plain iteration oscillates
                if ((attempt > 0 || s.local_damping) && it > 0) for (int i = 0; i <= n; ++i) mut[i] = 0.5 * (mut[i] + mut_prev[i]);
                update_prt();
                // ---- momentum
                for (int i = 0; i <= n; ++i) {
                    if (i == n) { a[i] = c[i] = 0; b[i] = 1; d1[i] = d2[i] = 0; continue; }
                    double ru = st[i].rho * us[i];
                    double De = face[i + 1] * (0.5 * (st[i].mu + st[i + 1].mu) + 0.5 * (mut[i] + mut[i + 1])) / ((r[i + 1] - r[i]) * V[i]);
                    double Dw = i == 0 ? 0 : face[i] * (0.5 * (st[i].mu + st[i - 1].mu) + 0.5 * (mut[i] + mut[i - 1])) / ((r[i] - r[i - 1]) * V[i]);
                    double ce = 0, cw = 0;
                    if (i > 0 && rv[i] != 0) {
                        double rvi = rv[i] / r[i];   // rho v
                        if (rvi > 0) cw = -rvi / (r[i] - r[i - 1]); else ce = rvi / (r[i + 1] - r[i]);   // upwind
                    }
                    a[i] = -Dw + cw; c[i] = -De + ce; b[i] = ru / dx + De + Dw - ce - cw;
                    d1[i] = ru * un[i] / dx + st[i].rho * s.g_x; d2[i] = -1;   // body force rho g_x
                }
                std::vector<double> U1 = d1, U2 = d2;
                thomas(a, b, c, U1); thomas(a, b, c, U2);
                double q1 = 0, q2 = 0;
                for (int i = 0; i <= n; ++i) { q1 += V[i] * st[i].rho * U1[i]; q2 += V[i] * st[i].rho * U2[i]; }
                P = (mdot - q1) / q2;
                for (int i = 0; i <= n; ++i) us[i] = U1[i] + P * U2[i];
                // ---- face mass fluxes (per radian) from discrete continuity, starting at the axis:
                //      fm[i] is the outward radial flux through face i (between nodes i-1 and i); fm[n+1] = 0 by the mass constraint.
                std::vector<double> fm(n + 2, 0.0);
                for (int i = 0; i <= n; ++i) fm[i + 1] = fm[i] - V[i] * (st[i].rho * us[i] - gn[i]) / dx;
                for (int i = 1; i <= n; ++i) rv[i] = i < n ? 0.5 * (fm[i] + fm[i + 1]) : 0.0;   // r rho v at nodes (momentum)
                // ---- energy in conservative form: [G h - G_old h_old]/dx + (radial convective flux divergence) = diffusion + wall flux.
                //      Summed over all control volumes the fluxes telescope, so the enthalpy gain equals the heat input exactly.
                for (int i = 0; i <= n; ++i) {
                    double G = st[i].rho * us[i];
                    auto gam = [&](int j) { return st[j].k / st[j].cp + mut[j] / prt[j]; };
                    double De = i == n ? 0 : face[i + 1] * 0.5 * (gam(i) + gam(i + 1)) / ((r[i + 1] - r[i]) * V[i]);
                    double Dw = i == 0 ? 0 : face[i] * 0.5 * (gam(i) + gam(i - 1)) / ((r[i] - r[i - 1]) * V[i]);
                    double Fe = i == n ? 0 : fm[i + 1] / V[i], Fw = i == 0 ? 0 : fm[i] / V[i];   // upwinded convective face fluxes
                    double diag = G / dx + De + Dw, east = -De, west = -Dw;
                    if (Fe > 0) diag += Fe; else east += Fe;
                    if (Fw > 0) west -= Fw; else diag -= Fw;
                    a[i] = west; b[i] = diag; c[i] = east;
                    d1[i] = gn[i] * hn[i] / dx + (i == n ? R * qw / V[n] : 0);
                }
                // fixed wall temperature: the wall node is Dirichlet, and the flux that enters the fluid is what the wall control
                // volume's own equation needs, R q / V_n = b_n h_n + a_n h_{n-1} - g_n h_n,old / dx, so the energy balance stays exact
                const double an = a[n], bn = b[n];
                if (fixed_T) { a[n] = c[n] = 0; b[n] = 1; d1[n] = h_wall_x; }
                hs = d1; thomas(a, b, c, hs);
                if (fixed_T) qw = V[n] / R * (bn * hs[n] + an * hs[n - 1] - gn[n] * hn[n] / dx);
                // ---- turbulence transport (k, eps/omega) with the same mass fluxes
                double dk = 0, de = 0;   // relative changes of k and of eps/omega, each scaled by its maximum
                if (transport) {
                    const std::vector<double> e_prev = ee;
                    solve_turbulence(us, fm, gn, kn, en);
                    double kmax = *std::max_element(kk.begin(), kk.end()), emax = *std::max_element(ee.begin(), ee.end());
                    for (int i = 0; i <= n; ++i) { dk = std::max(dk, std::abs(kk[i] - k_prev[i])); de = std::max(de, std::abs(ee[i] - e_prev[i])); }
                    dk /= std::max(kmax, 1e-30); de /= std::max(emax, 1e-30);
                }
                // Picard convergence: properties, mass flux and enthalpy flux must be evaluated at the same state,
                // otherwise the energy balance carries the lag (0.2% with 4 fixed iterations for sCO2).
                double dh = 0, du = 0;
                for (int i = 0; i <= n; ++i) { dh = std::max(dh, std::abs(hs[i] - h_prev[i])); du = std::max(du, std::abs(us[i] - u_prev[i])); }
                if (it > 0 && dh < s.picard_tol_h && du < tol_u && dk < 1e-6 && de < 1e-6) { converged = true; break; }
            }
            if (converged || attempt == 7) break;
            kk = kk0; ee = ee0; rv = rv0; mut = mut0; prt = prt0; st = st0;
            if (attempt < 6) { dx *= 0.5; x_next = x + dx; dx_keep = dx; ++rejected_steps; }
            else { dx = dx0; x_next = x_next0; }   // 6 halvings did not help: redo the original step, flagged unconverged
        }
        if (!converged) { ++nonconverged_steps; dx_keep = dx_plan; }   // halving did not help: do not compound it
        u = us; h = hs;
        for (int i = 0; i <= n; ++i) st[i] = props.at(h[i]);
        x = x_next; dp += -P * dx; heat_in += qw * R * dx;  // per radian: q_w * R dx
        double m = 0, mh = 0;
        for (int i = 0; i <= n; ++i) { m += V[i] * st[i].rho * u[i]; mh += V[i] * st[i].rho * u[i] * h[i]; }
        ThermalStation o{};
        o.x = x; o.h_bulk = mh / m;
        auto B = props.at(o.h_bulk);
        o.T_bulk = B.T; o.T_wall = st[n].T; o.q_wall = qw;
        o.htc = qw != 0 && o.T_wall != o.T_bulk ? qw / (o.T_wall - o.T_bulk) : 0;   // heating or cooling
        o.nusselt_bulk = o.htc * s.diameter / B.k;
        o.re_bulk = s.mass_flux * s.diameter / B.mu; o.pr_bulk = B.mu * B.cp / B.k;
        double h1 = r[n] - r[n - 1], h2 = r[n] - r[n - 2];
        o.tau_wall = st[n].mu * std::abs((u[n - 1] * h2 * h2 - u[n - 2] * h1 * h1) / (h1 * h2 * (h2 - h1)));
        o.pressure_drop = dp;
        o.u_max = *std::max_element(u.begin(), u.end());
        o.energy_error = heat_in != 0 ? ((mh - enthalpy_flux0) - heat_in) / std::abs(heat_in) : 0;
        o.picard_iterations = iterations;
        out.stations.push_back(o);
        while (next < want.size() && x >= want[next] - 1e-12) {
            ThermalProfile p{x, r, u, {}, {}, mut, kk, prt};
            for (auto& z : st) { p.T.push_back(z.T); p.rho.push_back(z.rho); }
            out.profiles.push_back(p); ++next;
        }
        dx = std::min(dx_keep * s.dx_growth, s.dx_max_over_d * s.diameter);
    }
    out.nonconverged_steps = nonconverged_steps; out.rejected_steps = rejected_steps;
    out.u_out = u; out.k_out = kk; out.e_out = ee;
    return out;
}
