#include "rect.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
// Banded matrix with equal lower/upper bandwidth m, LU without pivoting (the matrices here are diagonally dominant
// M-matrices, or the Neumann Laplacian with one pinned unknown); fill-in stays inside the band.
struct Band {
    int n, m; std::vector<double> a;
    Band(int n_, int m_) : n(n_), m(m_), a(static_cast<size_t>(n_) * (2 * m_ + 1), 0.0) {}
    double& at(int r, int c) { return a[static_cast<size_t>(r) * (2 * m + 1) + (c - r + m)]; }
    void clear() { std::fill(a.begin(), a.end(), 0.0); }
    void factor() {
        for (int k = 0; k < n; ++k) {
            double p = at(k, k);
            if (p == 0) throw std::runtime_error("zero pivot");
            for (int r = k + 1; r <= std::min(n - 1, k + m); ++r) {
                double& lr = at(r, k); if (lr == 0) continue;
                lr /= p;
                for (int c = k + 1; c <= std::min(n - 1, k + m); ++c) at(r, c) -= lr * at(k, c);
            }
        }
    }
    // y = A x (A not yet factored)
    void mult(const std::vector<double>& x, std::vector<double>& y) const {
        for (int r = 0; r < n; ++r) {
            double t = 0; const double* row = &a[static_cast<size_t>(r) * (2 * m + 1)];
            for (int c = std::max(0, r - m); c <= std::min(n - 1, r + m); ++c) t += row[c - r + m] * x[c];
            y[r] = t;
        }
    }
    // y = A x for a 5-point stencil (nonzeros only on diagonals 0, +-1, +-m): 5 reads per row instead of 2m+1
    void mult5(const std::vector<double>& x, std::vector<double>& y) const {
        const size_t w = 2 * m + 1;
        for (int r = 0; r < n; ++r) {
            const double* row = &a[static_cast<size_t>(r) * w + m];   // row[d] = A(r, r+d)
            double t = row[0] * x[r];
            if (r >= 1) t += row[-1] * x[r - 1];
            if (r + 1 < n) t += row[1] * x[r + 1];
            if (r >= m) t += row[-m] * x[r - m];
            if (r + m < n) t += row[m] * x[r + m];
            y[r] = t;
        }
    }
    // max-norm of A (5-point stencil, unfactored): the largest absolute row sum
    double norm5() const {
        const size_t w = 2 * m + 1; double nm = 0;
        for (int r = 0; r < n; ++r) {
            const double* row = &a[static_cast<size_t>(r) * w + m];
            double t = std::abs(row[0]);
            if (r >= 1) t += std::abs(row[-1]);
            if (r + 1 < n) t += std::abs(row[1]);
            if (r >= m) t += std::abs(row[-m]);
            if (r + m < n) t += std::abs(row[m]);
            nm = std::max(nm, t);
        }
        return nm;
    }
    // two right-hand sides in one pass over the factors (the solve is limited by memory traffic, not arithmetic)
    void solve2(std::vector<double>& b, std::vector<double>& e) {
        const size_t w = 2 * m + 1;
        for (int r = 0; r < n; ++r) {
            const double* row = &a[static_cast<size_t>(r) * w + m - r];   // row[c] = A(r, c)
            double tb = b[r], te = e[r];
            for (int c = std::max(0, r - m); c < r; ++c) { tb -= row[c] * b[c]; te -= row[c] * e[c]; }
            b[r] = tb; e[r] = te;
        }
        for (int r = n - 1; r >= 0; --r) {
            const double* row = &a[static_cast<size_t>(r) * w + m - r];
            double tb = b[r], te = e[r];
            for (int c = r + 1, ce = std::min(n - 1, r + m); c <= ce; ++c) { tb -= row[c] * b[c]; te -= row[c] * e[c]; }
            b[r] = tb / row[r]; e[r] = te / row[r];
        }
    }
    void solve(std::vector<double>& b) {
        for (int r = 0; r < n; ++r) for (int c = std::max(0, r - m); c < r; ++c) b[r] -= at(r, c) * b[c];
        for (int r = n - 1; r >= 0; --r) {
            for (int c = r + 1; c <= std::min(n - 1, r + m); ++c) b[r] -= at(r, c) * b[c];
            b[r] /= at(r, r);
        }
    }
};
// faces from 0 (symmetry plane) to L (wall), clustered toward the wall
std::vector<double> faces(int n, double L, double c) {
    std::vector<double> f(n + 1);
    for (int i = 0; i <= n; ++i) { double s = double(i) / n; f[i] = c > 0 ? L * (1 + std::tanh(c * (s - 1)) / std::tanh(c)) : L * s; }
    f[0] = 0; f[n] = L; return f;
}
}  // namespace

RectResult march_rect(const RectSettings& s, const std::vector<double>& profile_x) {
    if (!(s.alpha > 0 && s.alpha <= 1)) throw std::runtime_error("alpha must be in (0, 1]");
    auto require = [](bool ok, const char* what) { if (!ok) throw std::runtime_error(std::string("pipe_rect: ") + what); };
    require(s.ny >= 4 && s.nz >= 4, "need at least 4 cells in each direction");
    require(s.cluster >= 0, "cluster must be >= 0");
    require(s.x_end > 0, "x_end must be > 0");
    require(s.dx_first > 0 && s.dx_max >= s.dx_first && s.dx_growth >= 1, "need 0 < dx_first <= dx_max and dx_growth >= 1");
    require(s.picard >= 1 && s.picard_tol > 0, "picard must be >= 1 with a positive tolerance");
    RectResult res;
    const double b = (1 + s.alpha) / (4 * s.alpha), a = s.alpha * b;   // D_h = 4ab/(a+b) = 1
    res.a = a; res.b = b;
    const int ny = s.ny, nz = s.nz, N = ny * nz;
    auto yf = faces(ny, a, s.cluster), zf = faces(nz, b, s.cluster);
    std::vector<double> yc(ny), zc(nz), dy(ny), dz(nz);
    for (int i = 0; i < ny; ++i) { yc[i] = 0.5 * (yf[i] + yf[i + 1]); dy[i] = yf[i + 1] - yf[i]; }
    for (int j = 0; j < nz; ++j) { zc[j] = 0.5 * (zf[j] + zf[j + 1]); dz[j] = zf[j + 1] - zf[j]; }
    auto id = [ny](int i, int j) { return i + ny * j; };
    // distances between centres (and to the wall from the last centre)
    auto hy = [&](int i) { return i < ny - 1 ? yc[i + 1] - yc[i] : a - yc[ny - 1]; };   // face i+1/2
    auto hz = [&](int j) { return j < nz - 1 ? zc[j + 1] - zc[j] : b - zc[nz - 1]; };
    const double area_q = a * b;

    // Neumann Poisson matrix for the potential (fixed for the run): factor once; unknown 0 pinned
    Band P(N, ny);
    for (int j = 0; j < nz; ++j) for (int i = 0; i < ny; ++i) {
        int k = id(i, j);
        if (k == 0) { P.at(0, 0) = 1; continue; }
        if (i < ny - 1) { double c = dz[j] / hy(i); P.at(k, id(i + 1, j)) += c; P.at(k, k) -= c; }
        if (i > 0) { double c = dz[j] / hy(i - 1); P.at(k, id(i - 1, j)) += c; P.at(k, k) -= c; }
        if (j < nz - 1) { double c = dy[i] / hz(j); P.at(k, id(i, j + 1)) += c; P.at(k, k) -= c; }
        if (j > 0) { double c = dy[i] / hz(j - 1); P.at(k, id(i, j - 1)) += c; P.at(k, k) -= c; }
    }
    P.factor();

    std::vector<double> u(N, 1.0), un(N, 1.0), phi(N, 0.0), Vf((ny + 1) * nz, 0.0), Wf(ny * (nz + 1), 0.0);
    auto V = [&](int i, int j) -> double& { return Vf[i + (ny + 1) * j]; };   // face i (between cells i-1 and i)
    auto W = [&](int i, int j) -> double& { return Wf[i + ny * j]; };
    auto potential_velocity = [&]() {
        for (int j = 0; j < nz; ++j) { V(0, j) = 0; V(ny, j) = 0; for (int i = 1; i < ny; ++i) V(i, j) = (phi[id(i, j)] - phi[id(i - 1, j)]) / hy(i - 1); }
        for (int i = 0; i < ny; ++i) { W(i, 0) = 0; W(i, nz) = 0; for (int j = 1; j < nz; ++j) W(i, j) = (phi[id(i, j)] - phi[id(i, j - 1)]) / hz(j - 1); }
    };
    auto centre_u = [&]() {   // symmetric fit u = c0 + c1 y^2 + c2 z^2 through the three cells nearest the axis
        double u00 = u[id(0, 0)], u10 = u[id(1, 0)], u01 = u[id(0, 1)];
        double c1 = (u10 - u00) / (yc[1] * yc[1] - yc[0] * yc[0]), c2 = (u01 - u00) / (zc[1] * zc[1] - zc[0] * zc[0]);
        return u00 - c1 * yc[0] * yc[0] - c2 * zc[0] * zc[0];
    };
    Band A(N, ny), LU(N, ny);
    bool have_lu = false, stale = false;   // LU holds a factorization of some earlier A (kept across stations; refreshed when it goes stale)
    std::vector<double> res_v(N), Ar_v(N), res2_v(N), Ar2_v(N);
    std::vector<double> r1(N), r2(N), src(N), x1(N, 0.0), x2(N, 0.0);
    double x = 0, dx = s.dx_first, dp = 0;
    size_t next_profile = 0;
    std::vector<double> px = profile_x; std::sort(px.begin(), px.end());
    while (x < s.x_end) {
        const bool last = x + 1.001 * dx >= s.x_end;   // the last step lands exactly on x_end (no sliver step)
        if (last) dx = s.x_end - x;
        double G = 0;
        int sweeps = 0, factorizations = 0; bool converged = false;
        for (int it = 0; it < s.picard; ++it) {
            ++sweeps;
            std::vector<double> u_prev = u;
            potential_velocity();
            A.clear();
            for (int j = 0; j < nz; ++j) for (int i = 0; i < ny; ++i) {
                int k = id(i, j); double ar = dy[i] * dz[j];
                double d = 2 * u[k] / dx;   // Newton linearization of u^2: 2 u* u - u*^2 (quadratic Picard convergence)
                // diffusion (wall faces: u = 0 at half-cell distance; symmetry faces: no flux)
                double ce = dz[j] / hy(i) / ar; d += ce; if (i < ny - 1) A.at(k, id(i + 1, j)) -= ce;
                if (i > 0) { double cw = dz[j] / hy(i - 1) / ar; d += cw; A.at(k, id(i - 1, j)) -= cw; }
                double cn = dy[i] / hz(j) / ar; d += cn; if (j < nz - 1) A.at(k, id(i, j + 1)) -= cn;
                if (j > 0) { double cs = dy[i] / hz(j - 1) / ar; d += cs; A.at(k, id(i, j - 1)) -= cs; }
                // transverse convection in conservative form, (1/A_k) sum_f F_f u_f with first-order upwind face values. The face
                // fluxes come from the potential, so sum_f F_f = -A_k (u - u_old)/dx (discrete continuity) and the fluxes telescope:
                // summed over the cross-section the scheme reproduces the integral momentum balance exactly.
                double Fe = V(i + 1, j) * dz[j], Fw = V(i, j) * dz[j], Fn = W(i, j + 1) * dy[i], Fs = W(i, j) * dy[i];
                if (Fe > 0) d += Fe / ar; else if (i < ny - 1) A.at(k, id(i + 1, j)) += Fe / ar;    // outflow east
                if (Fw > 0) { if (i > 0) A.at(k, id(i - 1, j)) -= Fw / ar; } else d -= Fw / ar;    // inflow from west
                if (Fn > 0) d += Fn / ar; else if (j < nz - 1) A.at(k, id(i, j + 1)) += Fn / ar;
                if (Fs > 0) { if (j > 0) A.at(k, id(i, j - 1)) -= Fs / ar; } else d -= Fs / ar;
                A.at(k, k) += d;
                r1[k] = (un[k] * un[k] + u[k] * u[k]) / dx; r2[k] = 1.0;   // conservative d(u^2)/dx = (u^2 - u_old^2)/dx
            }
            // solve A r1 = b1, A r2 = 1 by defect correction r <- r + LU0^{-1}(b - A r), where LU0 factors an
            // earlier A (possibly from an earlier station: A changes slowly along the duct). The previous solutions are
            // the starting guesses; a stale solution is accepted only if its max-norm residual is below 1e-13 of the
            // right-hand side, for both systems. Otherwise (or if the correction converges slowly) A is refactored and
            // solved directly. The direct solve cannot always meet that test: near the walls of thin ducts on fine grids
            // the entries of A exceed b by many orders of magnitude, so rounding in A x alone leaves a larger residual.
            // Its accuracy is therefore checked by the normwise backward error ||b - A x|| / (||A|| ||x|| + ||b||) (the
            // relative change of A and b that x solves exactly), required below 1e-12 and reported as max_backward_error.
            // Both tests bound the residual, not the forward error, which also depends on the conditioning of A.
            // Both systems are corrected together, so each pass over LU0 serves two right-hand sides.
            auto defect_solve = [&]() -> int {
                double bn1 = 0, bn2 = 0;
                for (int k = 0; k < N; ++k) { bn1 = std::max(bn1, std::abs(r1[k])); bn2 = std::max(bn2, std::abs(r2[k])); }
                for (int m = 0; m < 12; ++m) {
                    A.mult5(x1, Ar_v); A.mult5(x2, Ar2_v); double rn1 = 0, rn2 = 0;
                    for (int k = 0; k < N; ++k) {
                        res_v[k] = r1[k] - Ar_v[k]; rn1 = std::max(rn1, std::abs(res_v[k]));
                        res2_v[k] = r2[k] - Ar2_v[k]; rn2 = std::max(rn2, std::abs(res2_v[k]));
                    }
                    if (rn1 <= 1e-13 * bn1 && rn2 <= 1e-13 * bn2) return m;
                    LU.solve2(res_v, res2_v);
                    for (int k = 0; k < N; ++k) { x1[k] += res_v[k]; x2[k] += res2_v[k]; }
                }
                return -1;
            };
            bool fresh = !have_lu || stale;
            if (!fresh) {
                int mm = defect_solve();
                fresh = mm < 0;
                stale = !fresh && mm > 6;   // still converged, but slowly: refactor at the next sweep
            }
            if (fresh) {
                LU = A; LU.factor(); ++factorizations; have_lu = true; stale = false;
                x1 = r1; x2 = r2; LU.solve2(x1, x2);
                A.mult5(x1, Ar_v); A.mult5(x2, Ar2_v);
                double an = A.norm5(), rn1 = 0, rn2 = 0, xn1 = 0, xn2 = 0, bn1 = 0, bn2 = 0;
                for (int k = 0; k < N; ++k) {
                    rn1 = std::max(rn1, std::abs(r1[k] - Ar_v[k])); xn1 = std::max(xn1, std::abs(x1[k])); bn1 = std::max(bn1, std::abs(r1[k]));
                    rn2 = std::max(rn2, std::abs(r2[k] - Ar2_v[k])); xn2 = std::max(xn2, std::abs(x2[k])); bn2 = std::max(bn2, std::abs(r2[k]));
                }
                double eta = std::max(rn1 / (an * xn1 + bn1), rn2 / (an * xn2 + bn2));
                require(std::isfinite(eta) && eta < 1e-12, "direct solve backward error above 1e-12 (or not finite)");
                res.max_backward_error = std::max(res.max_backward_error, eta);
            }
            r1 = x1; r2 = x2;
            double q1 = 0, q2 = 0;
            for (int j = 0; j < nz; ++j) for (int i = 0; i < ny; ++i) { double ar = dy[i] * dz[j]; q1 += r1[id(i, j)] * ar; q2 += r2[id(i, j)] * ar; }
            // r2 solves A r2 = 1 with A an advection-diffusion operator, so it is positive and q2 > 0; guard anyway
            require(std::isfinite(q1) && std::isfinite(q2) && q2 > 0, "non-finite or non-positive flux integrals in the linear solve");
            G = (q1 - area_q) / q2;                       // A u = b - G  ->  u = r1 - G r2
            for (int k = 0; k < N; ++k) u[k] = r1[k] - G * r2[k];
            for (int j = 0; j < nz; ++j) for (int i = 0; i < ny; ++i) src[id(i, j)] = -(u[id(i, j)] - un[id(i, j)]) / dx * dy[i] * dz[j];
            src[0] = 0; P.solve(src); phi = src;
            double du = 0; for (int k = 0; k < N; ++k) du = std::max(du, std::abs(u[k] - u_prev[k]));
            if (it > 0 && du < s.picard_tol) { converged = true; break; }
        }
        x = last ? s.x_end : x + dx; dp -= 2 * G * dx;   // G = dP/dx+ < 0
        RectStation st{}; st.x = x; st.dp = dp; st.dpdx = -G; st.u_center = centre_u();
        double sh = 0, mom = 0, mass = 0;
        for (int j = 0; j < nz; ++j) sh += u[id(ny - 1, j)] / hy(ny - 1) * dz[j];
        for (int i = 0; i < ny; ++i) sh += u[id(i, nz - 1)] / hz(nz - 1) * dy[i];
        for (int j = 0; j < nz; ++j) for (int i = 0; i < ny; ++i) { double ar = dy[i] * dz[j]; mom += u[id(i, j)] * u[id(i, j)] * ar; mass += u[id(i, j)] * ar; }
        st.fre_wall = 2 * sh / (a + b); st.beta = mom / area_q; st.mass_error = mass / area_q - 1;
        st.sweeps = sweeps; st.factorizations = factorizations; st.converged = converged;
        if (!converged) ++res.nonconverged_stations;
        res.stations.push_back(st);
        while (next_profile < px.size() && x >= px[next_profile] - 1e-12) {
            RectProfile p; p.x = x; p.y = yc; p.z = zc;
            for (int i = 0; i < ny; ++i) p.u_mid_y.push_back(u[id(i, 0)]);
            for (int j = 0; j < nz; ++j) p.u_mid_z.push_back(u[id(0, j)]);
            res.profiles.push_back(p); ++next_profile;
        }
        un = u; dx = std::min(dx * s.dx_growth, s.dx_max);
    }
    return res;
}
