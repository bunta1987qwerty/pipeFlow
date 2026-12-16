#include "march.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

DuctGeometry pipe_geometry() { return {"pipe", 1, 0.0, 0.5, BoundaryKind::symmetry, BoundaryKind::wall}; }
DuctGeometry channel_geometry() { return {"channel", 0, 0.0, 0.5, BoundaryKind::wall, BoundaryKind::wall}; }
DuctGeometry annulus_geometry(double k) {
    if (!(k > 0 && k < 1)) throw std::runtime_error("annulus radius ratio must be in (0,1)");
    double ro = 0.5 / (1 - k);
    return {"annulus", 1, k * ro, ro, BoundaryKind::wall, BoundaryKind::wall};
}

namespace {
std::vector<double> make_grid(const DuctGeometry& g, int n, double beta) {
    std::vector<double> r(n + 1);
    double L = g.r_right - g.r_left;
    bool wl = g.left == BoundaryKind::wall, wr = g.right == BoundaryKind::wall;
    for (int i = 0; i <= n; ++i) {
        double e = double(i) / n, f;
        if (wl && wr) f = 0.5 * (1 + std::tanh(beta * (2 * e - 1)) / std::tanh(beta));
        else if (wr) f = std::tanh(beta * e) / std::tanh(beta);              // fine near e=1 (wall)
        else if (wl) f = 1 - std::tanh(beta * (1 - e)) / std::tanh(beta);    // fine near e=0 (wall)
        else f = e;
        r[i] = g.r_left + L * f;
    }
    r.front() = g.r_left; r.back() = g.r_right;
    return r;
}
double metric(double r, int j) { return j ? r : 1.0; }
// integral of r^j dr from a to b
double vol(double a, double b, int j) { return j ? 0.5 * (b * b - a * a) : b - a; }

void thomas(std::vector<double> a, std::vector<double> b, std::vector<double> c, std::vector<double>& d) {
    std::size_t n = d.size();
    for (std::size_t i = 1; i < n; ++i) {
        double m = a[i] / b[i - 1];
        b[i] -= m * c[i - 1]; d[i] -= m * d[i - 1];
    }
    d[n - 1] /= b[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
}

// |du/dr| at a wall node from a one-sided quadratic through the wall and two neighbours.
double wall_gradient(const std::vector<double>& r, const std::vector<double>& u, bool right) {
    std::size_t n = r.size() - 1;
    std::size_t i0 = right ? n : 0, i1 = right ? n - 1 : 1, i2 = right ? n - 2 : 2;
    double h1 = r[i1] - r[i0], h2 = r[i2] - r[i0];
    double d = (u[i1] * h2 * h2 - u[i2] * h1 * h1 - u[i0] * (h2 * h2 - h1 * h1)) / (h1 * h2 * (h2 - h1));
    return std::abs(d);
}
// Roughness shift dy+ that makes the inner layer (1 + l+^2 du+/dy+) du+/dy+ = 1 with l+ = 0.40 (y+ + dy+)(1 - exp(-(y+ + dy+)/26))
// reproduce Colebrook's roughness function. dU+(dy+) = int_0^inf (g(y+; 0) - g(y+; dy+)) dy+ is tabulated once and inverted.
double colebrook_shift(double ksp) {
    static std::vector<double> dys, dus;
    if (dys.empty()) {
        const double k = 0.40, A = 26;
        auto g = [&](double y) { double l = k * y * (1 - std::exp(-y / A)); return 2 / (1 + std::sqrt(1 + 4 * l * l)); };
        std::vector<double> y;
        for (int i = 0; i < 2000; ++i) y.push_back(i * 1e-3);
        for (int i = 0; i <= 24000; ++i) y.push_back(2.0 * std::pow(1e6 / 2.0, i / 24000.0));
        dys.push_back(0); dus.push_back(0);
        for (int j = 0; j <= 160; ++j) {
            double d = 1e-3 * std::pow(1e6, j / 160.0), du = 0;   // 1e-3 .. 1e3
            for (std::size_t i = 1; i < y.size(); ++i)
                du += 0.5 * (y[i] - y[i - 1]) * (g(y[i]) - g(y[i] + d) + g(y[i - 1]) - g(y[i - 1] + d));
            dys.push_back(d); dus.push_back(du);
        }
    }
    double target = 2 * std::sqrt(8.0) / std::log(10.0) * std::log1p(0.3046 * ksp);
    if (target >= dus.back()) return dys.back();
    std::size_t j = std::upper_bound(dus.begin(), dus.end(), target) - dus.begin();
    double t = (target - dus[j - 1]) / (dus[j] - dus[j - 1]);
    return dys[j - 1] + t * (dys[j] - dys[j - 1]);
}
}  // namespace

MarchResult march_duct(const DuctGeometry& g, const MarchSettings& s, const std::vector<double>& profile_x) {
    auto require = [](bool ok, const char* what) { if (!ok) throw std::runtime_error(std::string("pipe_march: ") + what); };
    require(s.reynolds > 0, "Reynolds number must be > 0");
    require(s.cells >= 8, "need at least 8 cells");
    require(s.cluster > 0, "cluster must be > 0");
    require(s.x_end > 0, "x_end must be > 0");
    require(s.dx_first > 0 && s.dx_max >= s.dx_first && s.dx_growth >= 1, "need 0 < dx_first <= dx_max and dx_growth >= 1");
    require(s.picard >= 1 && s.picard_tol > 0, "picard must be >= 1 with a positive picard_tol");
    require(s.roughness >= 0 && s.roughness <= 0.1, "roughness k_s/D_h must be in [0, 0.1] (Nikuradse's data end at 0.033)");
    require(s.roughness == 0 || s.model == TurbulenceModel::mixing_length, "roughness needs the mixing-length model");
    const int n = s.cells;
    const double nu = 1.0 / s.reynolds;
    auto r = make_grid(g, n, s.cluster);
    std::vector<double> V(n + 1), face(n + 2);
    face[0] = r[0]; face[n + 1] = r[n];
    for (int i = 1; i <= n; ++i) face[i] = 0.5 * (r[i - 1] + r[i]);
    for (int i = 0; i <= n; ++i) V[i] = vol(face[i], face[i + 1], g.j);
    std::vector<bool> dirichlet(n + 1, false);
    dirichlet[0] = g.left == BoundaryKind::wall; dirichlet[n] = g.right == BoundaryKind::wall;
    const double area = vol(r[0], r[n], g.j);

    std::vector<double> u(n + 1, 1.0), v(n + 1, 0.0), nut(n + 1, 0.0);
    for (int i = 0; i <= n; ++i) if (dirichlet[i]) u[i] = 0;
    {   // scale the plug so that the discrete bulk velocity is exactly 1
        double q = 0; for (int i = 0; i <= n; ++i) q += V[i] * u[i];
        for (auto& x : u) x *= area / q;
    }
    MarchResult out;
    std::vector<double> want = profile_x; std::sort(want.begin(), want.end());
    std::size_t next_profile = 0;
    if (next_profile < want.size() && want[next_profile] <= 0) out.profiles.push_back({0, r, u, nut}), ++next_profile;

    auto wall_distance = [&](int i, bool& to_right) {
        double dl = g.left == BoundaryKind::wall ? r[i] - r[0] : 1e300;
        double dr = g.right == BoundaryKind::wall ? r[n] - r[i] : 1e300;
        to_right = dr <= dl; return std::min(dl, dr);
    };
    // Nikuradse's mixing length for wall distance y and layer scale, with van Driest damping
    auto mixing_length = [&](double y, double scale, double ut) {
        double eta = std::min(y / scale, 1.0), om = 1 - eta;
        double l = scale * (0.14 - 0.08 * om * om - 0.06 * om * om * om * om);
        return l * (1 - std::exp(-y * ut / nu / s.van_driest_a));
    };
    double dyw[2] = {0, 0}, nutw[2] = {0, 0};   // roughness shift and wall eddy viscosity, left and right wall
    auto update_nut = [&](const std::vector<double>& uu) {
        if (s.model == TurbulenceModel::laminar) return;
        int imax = int(std::max_element(uu.begin(), uu.end()) - uu.begin());
        double umax = uu[imax];
        // outer length scale for each wall: 99% thickness, capped at the distance to the velocity peak
        double scale[2] = {0, 0}, utau[2] = {0, 0};
        dyw[0] = dyw[1] = nutw[0] = nutw[1] = 0;
        for (int side = 0; side < 2; ++side) {
            bool right = side == 1;
            if ((right ? g.right : g.left) != BoundaryKind::wall) continue;
            utau[side] = std::sqrt(nu * wall_gradient(r, uu, right));
            double cap = std::abs(r[right ? n : 0] - r[imax]);
            double d99 = cap;
            // the 0.99 u_max crossing is interpolated between nodes: snapping it to a node made nu_t jump by ~2% whenever the
            // crossing moved a cell, a discontinuity no Picard iteration can converge (fully developed nu_t flickered by 2%)
            const double u99 = 0.99 * umax;
            if (right) { for (int i = n; i > imax; --i) if (uu[i] >= u99) {
                double rc = i < n ? r[i + 1] + (u99 - uu[i + 1]) / (uu[i] - uu[i + 1]) * (r[i] - r[i + 1]) : r[i];
                d99 = r[n] - rc; break; } }
            else { for (int i = 0; i < imax; ++i) if (uu[i] >= u99) {
                double rc = i > 0 ? r[i - 1] + (u99 - uu[i - 1]) / (uu[i] - uu[i - 1]) * (r[i] - r[i - 1]) : r[i];
                d99 = rc - r[0]; break; } }
            scale[side] = std::max(std::min(d99, cap), 1e-12);
            if (s.roughness > 0) {
                // k_s+ needs u_tau, which includes the wall eddy viscosity that the shift creates: solve
                // F(u_tau) = u_tau^2 - (nu + nu_t,w(u_tau)) du/dr|_w = 0 by bisection in log u_tau (substitution diverges once
                // nu_t,w >> nu). F < 0 at the smooth-wall value; the upper end is expanded until F > 0.
                double gw = wall_gradient(r, uu, right), lo = std::sqrt(nu * gw), hi = 2 * lo;
                auto eval = [&](double ut) {
                    double ksp = s.roughness * ut / nu;
                    double dyp = s.roughness_model == MarchSettings::RoughnessModel::colebrook ? colebrook_shift(ksp)
                               : std::max(0.0, 0.9 * (std::sqrt(ksp) - ksp * std::exp(-ksp / 6)));
                    dyw[side] = dyp * nu / ut;
                    nutw[side] = std::pow(mixing_length(dyw[side], scale[side], ut), 2) * gw;
                    return ut * ut - (nu + nutw[side]) * gw;
                };
                if (lo > 0) {
                    for (int k = 0; k < 60 && eval(hi) < 0; ++k) hi *= 2;
                    for (int k = 0; k < 100 && hi - lo > 1e-13 * hi; ++k) { double m = std::sqrt(lo * hi); (eval(m) < 0 ? lo : hi) = m; }
                    eval(hi); utau[side] = hi;
                } else { dyw[side] = nutw[side] = 0; }
            }
        }
        for (int i = 0; i <= n; ++i) {
            bool right; double y = wall_distance(i, right);
            int side = right ? 1 : 0;
            if (dirichlet[i] || scale[side] == 0) { nut[i] = dirichlet[i] ? nutw[side] : 0; continue; }
            double l = mixing_length(y + dyw[side], scale[side], utau[side]);
            double dudr = (i == 0 || i == n) ? 0 : (uu[i + 1] - uu[i - 1]) / (r[i + 1] - r[i - 1]);
            nut[i] = l * l * std::abs(dudr);
        }
    };

    double x = 0, dx = s.dx_first, dp = 0;
    std::vector<double> a(n + 1), b(n + 1), c(n + 1), d1(n + 1), d2(n + 1);
    while (x < s.x_end) {
        const bool last = x + 1.001 * dx >= s.x_end;   // the last step lands exactly on x_end (no sliver step)
        if (last) dx = s.x_end - x;
        std::vector<double> un = u, us = u;
        double P = 0;
        // rough walls: nu_t,w = l_0^2 du/dr|_w with du/dr|_w ~ tau_w/(nu + nu_t,w) gives a Picard gain near -1 (period-2 cycle);
        // under-relaxing nu_t by 1/2 removes it. Smooth walls keep the plain iteration.
        // Sweeps run until the velocity changes by less than picard_tol (U_b = 1), at most s.picard.
        const bool relax = s.roughness > 0;
        int sweeps = 0; bool converged = false;
        for (int it = 0; it < s.picard; ++it) {
            ++sweeps;
            const std::vector<double> u_prev = us;
            if (relax && it > 0) {
                std::vector<double> prev = nut; update_nut(us);
                for (int i = 0; i <= n; ++i) nut[i] = 0.5 * (nut[i] + prev[i]);
            } else update_nut(us);
            for (int i = 0; i <= n; ++i) {
                if (dirichlet[i]) { a[i] = c[i] = 0; b[i] = 1; d1[i] = d2[i] = 0; continue; }
                double De = 0, Dw = 0, conv_e = 0, conv_w = 0;
                if (i < n) {
                    double nf = nu + 0.5 * (nut[i] + nut[i + 1]);
                    De = metric(face[i + 1], g.j) * nf / ((r[i + 1] - r[i]) * V[i]);
                }
                if (i > 0) {
                    double nf = nu + 0.5 * (nut[i] + nut[i - 1]);
                    Dw = metric(face[i], g.j) * nf / ((r[i] - r[i - 1]) * V[i]);
                }
                if (i > 0 && i < n && v[i] != 0) {
                    double span = r[i + 1] - r[i - 1];
                    double pe = std::abs(v[i]) * span / (2 * (nu + nut[i]));
                    if (pe <= 1) { conv_e = v[i] / span; conv_w = -v[i] / span; }  // central
                    else if (v[i] > 0) { conv_w = -v[i] / (r[i] - r[i - 1]); }    // upwind
                    else { conv_e = v[i] / (r[i + 1] - r[i]); }
                }
                double diag_conv = -(conv_e + conv_w);
                a[i] = -Dw + conv_w; c[i] = -De + conv_e;
                b[i] = us[i] / dx + De + Dw + diag_conv;
                d1[i] = us[i] * un[i] / dx; d2[i] = -1;
            }
            std::vector<double> U1 = d1, U2 = d2;
            thomas(a, b, c, U1); thomas(a, b, c, U2);
            double q1 = 0, q2 = 0;
            for (int i = 0; i <= n; ++i) { q1 += V[i] * U1[i]; q2 += V[i] * U2[i]; }
            P = (area - q1) / q2;
            for (int i = 0; i <= n; ++i) us[i] = U1[i] + P * U2[i];
            // transverse velocity from continuity, integrated from the left boundary (v = 0 there)
            double flux = 0; v[0] = 0;
            for (int i = 1; i <= n; ++i) {
                double fa = metric(r[i - 1], g.j) * (us[i - 1] - un[i - 1]) / dx;
                double fb = metric(r[i], g.j) * (us[i] - un[i]) / dx;
                flux -= 0.5 * (fa + fb) * (r[i] - r[i - 1]);
                double m = metric(r[i], g.j);
                v[i] = m > 0 ? flux / m : 0;
            }
            if (dirichlet[n]) v[n] = 0;
            double du = 0; for (int i = 0; i <= n; ++i) du = std::max(du, std::abs(us[i] - u_prev[i]));
            if (it > 0 && du < s.picard_tol) { converged = true; break; }
        }
        if (!converged) ++out.nonconverged_stations;
        u = us; x = last ? s.x_end : x + dx; dp += -2 * P * dx;
        Station st{};
        st.x = x; st.pressure_drop = dp; st.sweeps = sweeps; st.converged = converged;
        int imax = int(std::max_element(u.begin(), u.end()) - u.begin());
        st.u_max = u[imax];
        {   // closure convergence: nu_t of the final profile against the nu_t its last sweep used (also sets nutw for c_f)
            std::vector<double> used = nut; update_nut(u);
            double dm = 0, nm = 1e-300;
            for (int i = 0; i <= n; ++i) { dm = std::max(dm, std::abs(nut[i] - used[i])); nm = std::max(nm, std::abs(nut[i])); }
            st.nut_change = s.model == TurbulenceModel::laminar ? 0 : dm / nm;
        }
        st.cf_left = dirichlet[0] ? 2 * (nu + nutw[0]) * wall_gradient(r, u, false) : 0;
        st.cf_right = dirichlet[n] ? 2 * (nu + nutw[1]) * wall_gradient(r, u, true) : 0;
        double ds = 0, th = 0;
        for (int i = n; i > imax; --i) {
            double f0 = u[i] / st.u_max, f1 = u[i - 1] / st.u_max, h = r[i] - r[i - 1];
            ds += 0.5 * h * ((1 - f0) + (1 - f1));
            th += 0.5 * h * (f0 * (1 - f0) + f1 * (1 - f1));
        }
        st.delta_star = ds; st.theta = th;
        double q = 0; for (int i = 0; i <= n; ++i) q += V[i] * u[i];
        st.mass_error = std::abs(q - area) / area;
        out.stations.push_back(st);
        while (next_profile < want.size() && x >= want[next_profile] - 1e-12) {
            update_nut(u);
            out.profiles.push_back({x, r, u, nut}); ++next_profile;
        }
        dx = std::min(dx * s.dx_growth, s.dx_max);
    }
    return out;
}
