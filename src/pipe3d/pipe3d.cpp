#ifndef BUILD
#define BUILD "unknown"
#endif
#include <unistd.h>
#include <cstdint>
#include <cstring>
#include <sys/mman.h>
#include <new>
#include <utility>
#include <limits>
template<class T> struct FirstTouchAllocator {
    using value_type = T;
    FirstTouchAllocator() noexcept = default;
    template<class U> FirstTouchAllocator(const FirstTouchAllocator<U>&) noexcept {}
    T* allocate(std::size_t n) {
        if (n > std::numeric_limits<std::size_t>::max()/sizeof(T)) throw std::bad_alloc();
        if (!n) return nullptr;
        void* p = mmap(nullptr, n*sizeof(T), PROT_READ|PROT_WRITE, MAP_PRIVATE|MAP_ANONYMOUS, -1, 0);
        if (p==MAP_FAILED) throw std::bad_alloc();
        return static_cast<T*>(p);
    }
    void deallocate(T* p, std::size_t n) noexcept { if (p) (void)munmap(p,n*sizeof(T)); }
    template<class U> void construct(U* p) { ::new ((void*)p) U; }
    template<class U, class...Args> void construct(U* p, Args&&...args) { ::new ((void*)p) U(std::forward<Args>(args)...); }
    template<class U> bool operator==(const FirstTouchAllocator<U>&) const noexcept { return true; }
    template<class U> bool operator!=(const FirstTouchAllocator<U>&) const noexcept { return false; }
};
// pipe3d: direct numerical simulation of flow in a round pipe with variable properties (low Mach number), heated or not.
//
// Cylindrical (x, r, theta), staggered grid, second-order central differences in conservative form, G = rho u advanced.
// Lengths in R, velocity in the inlet bulk velocity U, properties in their inlet values; enthalpy in H = 1e5 J/kg above inlet.
//   drho/dt + div G = 0,   dG/dt + div(G u) = -grad p + (1/Re) div tau + (rho - 1) g,
//   rho dh/dt + div(G h) - h div G = (1/(Re Pr)) div grad K(h),   K(h) = integral (k/cp) dh  (Kirchhoff transform).
// Time: three-stage Runge-Kutta (Spalart, Moser & Rogers 1991); theta-diffusion is Crank-Nicolson for the cells next to the axis only,
// where it alone would limit the step. Pressure: direct solve (FFT in theta, FFT or cosine transform in x, tridiagonal in r).
// Two domains run together: a short periodic pipe at inlet conditions ("generator") whose planes feed the heated pipe's inlet.
#include <fftw3.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <csignal>
#include <memory>
#include <vector>
using std::vector;
template<class T> using FTVector = vector<T,FirstTouchAllocator<T>>;
static void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }

struct Props {   // tables uniform in h; h in units of H above inlet; everything relative to the inlet state
    double h0 = 0, H = 1e5, rho0 = 1, mu0 = 1, k0 = 1, cp0 = 1, hlo = 0, hhi = 0, di = 0; int n = 0;
    vector<double> rho, mu, K, T, dr;
    bool constant = true;
    void load(const std::string& file, double Tin) {
        std::ifstream f(file); require(bool(f), "cannot open " + file);
        std::string line, cell; vector<std::string> names; vector<vector<double>> col;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::stringstream s(line);
            if (names.empty()) { while (std::getline(s, cell, ',')) { while (!cell.empty() && cell.back() == '\r') cell.pop_back(); names.push_back(cell); } col.resize(names.size()); }
            else for (size_t i = 0; i < names.size() && std::getline(s, cell, ','); ++i) col[i].push_back(std::stod(cell));
        }
        auto c = [&](const char* nm) -> const vector<double>& { for (size_t i = 0; i < names.size(); ++i) if (names[i] == nm) return col[i]; throw std::runtime_error(std::string("column missing: ") + nm); };
        const auto &tT = c("T"), &th = c("h"), &tr = c("rho"), &tm = c("mu"), &tk = c("k"), &tc = c("cp");
        auto at = [&](const vector<double>& x, const vector<double>& y, double v) { size_t i = std::clamp<size_t>(std::upper_bound(x.begin(), x.end(), v) - x.begin(), 1, x.size() - 1); double w = (v - x[i - 1]) / (x[i] - x[i - 1]); return y[i - 1] + w * (y[i] - y[i - 1]); };
        // resampled with cubics through the points (centred slopes): straight lines between the points of the file make rho'(h) jump at each of them, and then the mass flux jumps and the pressure spikes as 1/dt
        auto cub = [&](const vector<double>& y, double v) { const auto& x = th; const size_t m = x.size(); require(m > 3, "property table is too short"); const size_t i = std::clamp<size_t>(std::upper_bound(x.begin(), x.end(), v) - x.begin(), 1, m - 1); auto sl = [&](size_t q) { if (q == 0) return (y[1] - y[0]) / (x[1] - x[0]); if (q == m - 1) return (y[q] - y[q - 1]) / (x[q] - x[q - 1]);
                const double a = x[q] - x[q - 1], b = x[q + 1] - x[q]; return ((y[q] - y[q - 1]) / a * b + (y[q + 1] - y[q]) / b * a) / (a + b); };
            const double d = x[i] - x[i - 1], t = (v - x[i - 1]) / d, u = 1 - t; return u * u * (1 + 2 * t) * y[i - 1] + t * t * (3 - 2 * t) * y[i] + d * t * u * (u * sl(i - 1) - t * sl(i)); };
        h0 = at(tT, th, Tin); rho0 = cub(tr, h0); mu0 = cub(tm, h0); k0 = cub(tk, h0); cp0 = cub(tc, h0);   // the same curves as the table, so that the inlet has density and viscosity 1
        hlo = (th.front() - h0) / H; hhi = (th.back() - h0) / H; n = 40001; di = (n - 1) / (hhi - hlo);
        rho.resize(n); mu.resize(n); K.resize(n); T.resize(n); dr.resize(n); double g0 = k0 / cp0, prev = 0;
        for (int i = 0; i < n; ++i) {
            double h = th.front() + (th.back() - th.front()) * i / (n - 1), g = cub(tk, h) / cub(tc, h) / g0;
            rho[i] = cub(tr, h) / rho0; mu[i] = cub(tm, h) / mu0; T[i] = cub(tT, h);
            K[i] = i ? K[i - 1] + 0.5 * (g + prev) / di : 0; prev = g;
        }
        for (int i = 0; i < n; ++i) { const int a = std::max(i - 1, 0), b = std::min(i + 1, n - 1); dr[i] = (rho[b] - rho[a]) * di / (b - a); }   // continuous slope
        double k00 = lookup(K, 0.0); for (auto& v : K) v -= k00;
        constant = false;
    }
    double lookup(const vector<double>& t, double h) const { double s = std::clamp((h - hlo) * di, 0.0, n - 1.000001); int i = int(s); return t[i] + (s - i) * (t[i + 1] - t[i]); }
    double dK(double h) const { if (constant) return 1; const double s = std::clamp((h - hlo) * di, 0.0, n - 1.000001); const int i = int(s); return (K[i + 1] - K[i]) * di; }
    double drho(double h) const { if (constant) return 0; const double s = (h - hlo) * di; if (s < 0 || s > n - 1.000001) return 0; const int i = int(s); double v, d; rho_c1(i, s - i, v, d); return d * di; }
    void rho_c1(int i, double t, double& v, double& d) const { const double a = dr[i] / di, b = dr[i + 1] / di, D = rho[i + 1] - rho[i], p = 3 * D - 2 * a - b, q = a + b - 2 * D; v = rho[i] + t * (a + t * (p + t * q)); d = a + t * (2 * p + 3 * t * q); }   // density and its slope from one cubic: d rho/dt = rho'(h) dh/dt holds exactly
    double h_of_K(double k) const { int i = int(std::clamp<size_t>(std::upper_bound(K.begin(), K.end(), k) - K.begin(), 1, K.size() - 1)); return hlo + (i - 1 + (k - K[i - 1]) / (K[i] - K[i - 1])) / di; }
};

struct Grid {
    int nx, nr, nt; double Lx, dx, dth; vector<double> rf, rc, dr, drc;   // rc[j+1] holds centre j (ghosts at both ends)
    Grid(int nx_, int nr_, int nt_, double Lx_, double b) : nx(nx_), nr(nr_), nt(nt_), Lx(Lx_), dx(Lx_ / nx_), dth(2 * M_PI / nt_), rf(nr_ + 1), rc(nr_ + 2), dr(nr_), drc(nr_ + 1) {
        for (int j = 0; j <= nr; ++j) rf[j] = b > 0 ? std::tanh(b * j / nr) / std::tanh(b) : double(j) / nr;
        for (int j = 0; j < nr; ++j) { dr[j] = rf[j + 1] - rf[j]; rc[j + 1] = 0.5 * (rf[j] + rf[j + 1]); }
        rc[0] = -rc[1]; rc[nr + 1] = 2 - rc[nr];
        for (int j = 0; j <= nr; ++j) drc[j] = rc[j + 1] - rc[j];
    }
    double c(int j) const { return rc[j + 1]; }
};
static const double GA[3] = {8. / 15, 5. / 12, 3. / 4}, ZE[3] = {0, -17. / 60, -5. / 12}, AL[3] = {8. / 15, 2. / 15, 1. / 3};

struct Poisson {
    const Grid& g; bool periodic; int nm; FTVector<double> P; vector<double> lx, lt; fftw_plan ft, bt, fx, bx; vector<double*> buf;
    Poisson(const Grid& g_, bool per) : g(g_), periodic(per), nm(g_.nt / 2 + 1), P(size_t(g_.nr) * g_.nx * 2 * nm), lx(g_.nx), lt(nm) {
        const size_t pstride = size_t(g.nx) * 2 * nm;
#pragma omp parallel for schedule(static)
        for (int j = 0; j < g.nr; ++j) std::fill(P.data()+size_t(j)*pstride, P.data()+size_t(j+1)*pstride, 0.0);
        int th = omp_get_max_threads(); buf.resize(th); for (auto& b : buf) b = fftw_alloc_real(size_t(g.nx) * 2 * nm);
        int n = g.nt, m = g.nx; double* b = buf[0]; auto* z = reinterpret_cast<fftw_complex*>(b);
        ft = fftw_plan_many_dft_r2c(1, &n, m, b, nullptr, 1, 2 * nm, z, nullptr, 1, nm, FFTW_MEASURE);
        bt = fftw_plan_many_dft_c2r(1, &n, m, z, nullptr, 1, nm, b, nullptr, 1, 2 * nm, FFTW_MEASURE);
        if (periodic) { fx = fftw_plan_many_dft(1, &m, nm, z, nullptr, nm, 1, z, nullptr, nm, 1, FFTW_FORWARD, FFTW_MEASURE); bx = fftw_plan_many_dft(1, &m, nm, z, nullptr, nm, 1, z, nullptr, nm, 1, FFTW_BACKWARD, FFTW_MEASURE); }
        else { fftw_r2r_kind a = FFTW_REDFT10, c = FFTW_REDFT01; fx = fftw_plan_many_r2r(1, &m, 2 * nm, b, nullptr, 2 * nm, 1, b, nullptr, 2 * nm, 1, &a, FFTW_MEASURE); bx = fftw_plan_many_r2r(1, &m, 2 * nm, b, nullptr, 2 * nm, 1, b, nullptr, 2 * nm, 1, &c, FFTW_MEASURE); }
        for (int i = 0; i < m; ++i) lx[i] = (2 * std::cos((periodic ? 2 : 1) * M_PI * i / m) - 2) / (g.dx * g.dx);
        for (int k = 0; k < nm; ++k) lt[k] = (2 * std::cos(2 * M_PI * k / n) - 2) / (g.dth * g.dth);
    }
    // in: rhs in q(i,j,k) through the accessors; out: solution written back
    template <class Get, class Put> void solve(Get get, Put put) {
        const int nx = g.nx, nr = g.nr, nt = g.nt, w = 2 * nm; const double norm = 1.0 / (double(nt) * nx * (periodic ? 1 : 2));
#pragma omp parallel
        {
            double* b = buf[omp_get_thread_num()]; auto* z = reinterpret_cast<fftw_complex*>(b);
#pragma omp for schedule(static)
            for (int j = 0; j < nr; ++j) {
                for (int i = 0; i < nx; ++i) get(i, j, b + size_t(i) * w);
                fftw_execute_dft_r2c(ft, b, z);
                if (periodic) fftw_execute_dft(fx, z, z); else fftw_execute_r2r(fx, b, b);
                std::copy(b, b + size_t(nx) * w, &P[size_t(j) * nx * w]);
            }
            vector<double> cp(size_t(nr) * nm);
#pragma omp for schedule(static)
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < nr; ++j) {
                    double v = 1 / (g.c(j) * g.dr[j]), A = j ? g.rf[j] / g.drc[j] * v : 0, C = j < nr - 1 ? g.rf[j + 1] / g.drc[j + 1] * v : 0, ir2 = 1 / (g.c(j) * g.c(j));
                    double* p = &P[(size_t(j) * nx + i) * w]; const double* q = j ? &P[(size_t(j - 1) * nx + i) * w] : nullptr;
                    for (int m = 0; m < nm; ++m) {
                        double B = -(A + C) + lx[i] + lt[m] * ir2; if (i == 0 && m == 0 && j == 0) B -= 1;   // pins the constant mode
                        double d = 1 / (B - (j ? A * cp[size_t(j - 1) * nm + m] : 0)); cp[size_t(j) * nm + m] = C * d;
                        p[2 * m] = (p[2 * m] - (j ? A * q[2 * m] : 0)) * d; p[2 * m + 1] = (p[2 * m + 1] - (j ? A * q[2 * m + 1] : 0)) * d;
                    }
                }
                for (int j = nr - 2; j >= 0; --j) {
                    double* p = &P[(size_t(j) * nx + i) * w]; const double* q = &P[(size_t(j + 1) * nx + i) * w];
                    for (int m = 0; m < nm; ++m) { double c = cp[size_t(j) * nm + m]; p[2 * m] -= c * q[2 * m]; p[2 * m + 1] -= c * q[2 * m + 1]; }
                }
            }
#pragma omp for schedule(static)
            for (int j = 0; j < nr; ++j) {
                std::copy(&P[size_t(j) * nx * w], &P[size_t(j) * nx * w] + size_t(nx) * w, b);
                if (periodic) fftw_execute_dft(bx, z, z); else fftw_execute_r2r(bx, b, b);
                fftw_execute_dft_c2r(bt, z, b);
                for (int i = 0; i < nx; ++i) put(i, j, b + size_t(i) * w, norm);
            }
        }
    }
};

// MP5 on uniformly spaced cell averages, left state at the right face.
// Suresh & Huynh, NASA TM-107367 (1997), fifth-order polynomial with
// monotonicity/curvature bounds. Reversing arguments gives the right state.
static inline __attribute__((always_inline)) double mp5_choose(bool test,double x,double y) {
    uint64_t a,b; std::memcpy(&a,&x,8); std::memcpy(&b,&y,8);
    const uint64_t m=uint64_t(0)-uint64_t(test); a=(a&m)|(b&~m);
    std::memcpy(&x,&a,8); return x;
}
static inline __attribute__((always_inline)) double mp5_face(double a, double b, double c, double d, double e) {
    auto mm2=[](double x,double y) __attribute__((always_inline)) { return mp5_choose(x*y>0,std::copysign(std::min(std::abs(x),std::abs(y)),x),0.); };
    auto mm4=[](double a,double b,double c,double d) __attribute__((always_inline)) {
        const bool ok=((a>0) & (b>0) & (c>0) & (d>0)) | ((a<0) & (b<0) & (c<0) & (d<0));
        return mp5_choose(ok,std::copysign(std::min(std::min(std::min(std::abs(a),std::abs(b)),std::abs(c)),std::abs(d)),a),0.);
    };
    const double v=(2*a-13*b+47*c+27*d-3*e)/60;
    const double mono=c+mm2(d-c,4*(c-b));
    const double dm=a-2*b+c, dc=b-2*c+d, dp=c-2*d+e;
    const double m=mm4(4*dc-dm,4*dm-dc,dc,dm), p=mm4(4*dc-dp,4*dp-dc,dc,dp);
    const double ul=c+4*(c-b), md=.5*(c+d-p), lc=c+.5*(c-b)+4*m/3;
    const double lo=std::max(std::min(std::min(c,d),md),std::min(std::min(c,ul),lc));
    const double hi=std::min(std::max(std::max(c,d),md),std::max(std::max(c,ul),lc));
    return mp5_choose((v-c)*(v-mono)<=0,v,std::max(lo,std::min(hi,v)));
}

struct Domain {
    static const Grid& tiny() { static const Grid t(2, 2, 2, 1, 0); return t; }
    bool scalar = false; std::unique_ptr<Domain> F;   // F: the enthalpy on a grid twice as fine in x and theta (hgrid=2); it carries only h, the properties and the mass flux through its own faces
    Grid g; Props pr; bool periodic, heated; double Re, Pr, gx, Q, xh0; int jimp; size_t si, sj, N;
    FTVector<double> ux, ur, ut, Gx, Gr, Gt, h, K, rho, rho_old, rt, mu, div, p, pm, a[4], b[4]; vector<double> Kw, muw; Poisson ps; double dpdx = 0, divmax = 0, time = 0, hclip = 0;
    Domain(const Grid& G, const Props& P, bool per, double Re_, double Pr_, double gx_, double Q_, double xh, double rimp, bool only_h = false)
        : scalar(only_h), g(G), pr(P), periodic(per), heated(!P.constant || Q_ != 0), Re(Re_), Pr(Pr_), gx(gx_), Q(Q_), xh0(xh), jimp(0), si(size_t(G.nr + 2) * (G.nt + 2)), sj(G.nt + 2), N(size_t(G.nx + 3) * si), ps(only_h ? tiny() : g, per) {
        while (jimp < g.nr && g.c(jimp) < rimp) ++jimp;
        require(!(heated && periodic), "a heated pipe cannot be periodic in x: its enthalpy and expansion need an inlet and an outlet");
        if (scalar) for (auto* v : {&Gx, &Gr, &Gt, &h, &K, &rho, &mu, &rt}) v->resize(N); else for (auto* v : {&ux, &ur, &ut, &Gx, &Gr, &Gt, &h, &K, &rho, &mu, &div, &p}) v->resize(N);
        const int nq = heated ? 4 : 3;
        if (heated && !scalar) rho_old.resize(N);
        for (int q = scalar ? 3 : 0; q < nq; ++q) { a[q].resize(N); b[q].resize(N); }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < g.nx + 3; ++i) {
            const size_t lo = size_t(i) * si, hi = lo + si;
            if (scalar) { for (size_t c = lo; c < hi; ++c) { Gx[c] = Gr[c] = Gt[c] = h[c] = K[c] = rt[c] = a[3][c] = b[3][c] = 0; rho[c] = mu[c] = 1; } continue; }
            for (size_t c = lo; c < hi; ++c) {
                ux[c] = ur[c] = ut[c] = Gx[c] = Gr[c] = Gt[c] = h[c] = K[c] = div[c] = p[c] = 0;
                rho[c] = mu[c] = 1; if (heated) rho_old[c] = 1;
                for (int q = 0; q < nq; ++q) a[q][c] = b[q][c] = 0;
            }
        }
        Kw.assign(size_t(g.nx + 2) * (g.nt + 2), 0); muw.assign(Kw.size(), 1);
    }
    size_t id(int i, int j, int k) const { return ((size_t(i + 1)) * (g.nr + 2) + (j + 1)) * (g.nt + 2) + (k + 1); }
    // theta halos, axis ghosts (point at theta + pi) and wall ghosts. kind: 0 scalar/ux-like even, 1 ur, 2 ut, +10: no-slip wall (odd at the wall)
    void halo_row(FTVector<double>& f, int kind, bool noslip, int i) {
        const int nt = g.nt, nr = g.nr, hh = nt / 2;
        if (kind == 1) {
            for (int k = 0; k < nt; ++k) { f[id(i, 0, k)] = 0.5 * (f[id(i, 1, k)] - f[id(i, 1, (k + hh) % nt)]); f[id(i, -1, k)] = -f[id(i, 1, (k + hh) % nt)]; f[id(i, nr, k)] = 0; }
        } else {
            double sign = kind == 2 ? -1 : 1, w = noslip ? -1 : 1;
            for (int k = 0; k < nt; ++k) { f[id(i, -1, k)] = sign * f[id(i, 0, (k + hh) % nt)]; f[id(i, nr, k)] = w * f[id(i, nr - 1, k)]; }
        }
        for (int j = -1; j <= nr; ++j) { f[id(i, j, -1)] = f[id(i, j, nt - 1)]; f[id(i, j, nt)] = f[id(i, j, 0)]; }
    }
    void halo(FTVector<double>& f, int kind, bool noslip) {
#pragma omp parallel for schedule(static)
        for (int i = -1; i <= g.nx + 1; ++i) halo_row(f, kind, noslip, i);
    }
    void halo_fields() {
#pragma omp parallel for schedule(static)
        for (int i = -1; i <= g.nx + 1; ++i) {
            halo_row(ux, 0, true, i); halo_row(Gx, 0, true, i);
            halo_row(ur, 1, false, i); halo_row(Gr, 1, false, i);
            halo_row(ut, 2, true, i); halo_row(Gt, 2, true, i);
        }
    }
    void halo_properties() {
#pragma omp parallel for schedule(static)
        for (int i = -1; i <= g.nx + 1; ++i) {
            halo_row(h, 0, false, i); halo_row(K, 0, false, i);
            halo_row(rho, 0, false, i); halo_row(mu, 0, false, i);
        }
    }
    void wrap(FTVector<double>& f) { std::copy(&f[id(g.nx - 1, -1, -1)], &f[id(g.nx - 1, -1, -1)] + si, &f[id(-1, -1, -1)]); std::copy(&f[id(0, -1, -1)], &f[id(0, -1, -1)] + 2 * si, &f[id(g.nx, -1, -1)]); }
    void copyplane(FTVector<double>& f, int from, int to) { std::copy(&f[id(from, -1, -1)], &f[id(from, -1, -1)] + si, &f[id(to, -1, -1)]); }
    double q(int i) const { double x = (i + 0.5) * g.dx; return x > xh0 ? Q : 0; }
    void properties(bool apply_dh = false) {   // optional h update, then properties
        if (!heated) return;
        double worst = 0;
#pragma omp parallel for schedule(static) reduction(max : worst)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) {
            size_t c = id(i, j, k); if (apply_dh) h[c] += a[3][c]; if (pr.constant) { K[c] = h[c]; continue; }
            double s = (h[c] - pr.hlo) * pr.di; if (s < 0 || s > pr.n - 1.000001) { worst = std::max(worst, std::abs(s < 0 ? s : s - pr.n) / pr.di); s = std::clamp(s, 0.0, pr.n - 1.000001); }
            int m = int(s); s -= m; auto f = [&](const vector<double>& t) { return t[m] + s * (t[m + 1] - t[m]); }; double unused; pr.rho_c1(m, s, rho[c], unused); mu[c] = f(pr.mu); K[c] = f(pr.K);
        }
        hclip = std::max(hclip, worst); property_edges();
    }
    void property_edges() {
        for (auto* f : {&h, &K, &rho, &mu}) { if (periodic) wrap(*f); else { copyplane(*f, g.nx - 1, g.nx); } }
        if (!periodic) { for (size_t c = id(-1, -1, -1), e = c + si; c < e; ++c) { h[c] = K[c] = 0; rho[c] = mu[c] = 1; } }
        halo_properties();
#pragma omp parallel for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int k = -1; k <= g.nt; ++k) {
            size_t c = id(i, g.nr - 1, k), w = size_t(i + 1) * (g.nt + 2) + k + 1;
            if (F) { const int kk = (k + g.nt) % g.nt; double x = 0, y = 0; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) { const size_t v = size_t(2 * i + a + 1) * (F->g.nt + 2) + 2 * kk + b + 1; x += F->Kw[v]; y += F->muw[v]; } Kw[w] = x / 4; muw[w] = y / 4; mu[c + sj] = 2 * muw[w] - mu[c]; continue; }
            Kw[w] = K[c] + q(i) * Re * Pr * (1 - g.c(g.nr - 1));
            double hw = pr.constant ? Kw[w] : pr.h_of_K(Kw[w]); muw[w] = pr.constant ? 1 : pr.lookup(pr.mu, hw); mu[c + sj] = 2 * muw[w] - mu[c];   // ghost: the face average is the wall value
        }
    }
    void divergence_plane(int i) {
        for (int j=0;j<g.nr;++j) for(int k=0;k<g.nt;++k) { size_t c=id(i,j,k);
            div[c]=(ux[c+si]-ux[c])/g.dx+(g.rf[j+1]*ur[c+sj]-g.rf[j]*ur[c])/(g.c(j)*g.dr[j])+(ut[c+1]-ut[c])/(g.c(j)*g.dth);
        }
    }
    void velocities_pipelined(int tile) {
#pragma omp parallel for schedule(static)
        for(int j=0;j<g.nr;++j) for(int k=0;k<g.nt;++k) { size_t c=id(g.nx,j,k); ux[c]=Gx[c]*2/(rho[c]+rho[c-si]); }
        for (auto* f : {&ux, &Gx, &ur, &Gr, &ut, &Gt}) if (f != &ux && f != &Gx) copyplane(*f, g.nx - 1, g.nx);
        halo_fields();
        copyplane(ux,g.nx,g.nx+1); copyplane(Gx,g.nx,g.nx+1);
#pragma omp parallel for schedule(static)
        for(int ib=0;ib<g.nx;ib+=tile) divergence_plane(std::min(ib+tile,g.nx)-1);
        copyplane(div,0,-1); copyplane(div,g.nx-1,g.nx); halo(div,0,false);
    }
    void velocities() {   // u = G / rho_face on all faces, ghosts, div u
#pragma omp parallel for schedule(static)
        for (int i = 0; i <= g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) {
            size_t c = id(i, j, k); ux[c] = Gx[c] * 2 / (rho[c] + rho[c - si]); if (i < g.nx) { ur[c] = j ? Gr[c] * 2 / (rho[c] + rho[c - sj]) : 0; ut[c] = Gt[c] * 2 / (rho[c] + rho[c - 1]); }
        }
        for (auto* f : {&ux, &Gx, &ur, &Gr, &ut, &Gt}) if (periodic) wrap(*f); else if (f != &ux && f != &Gx) copyplane(*f, g.nx - 1, g.nx);
        halo_fields();
        if (!periodic) { copyplane(ux, g.nx, g.nx + 1); copyplane(Gx, g.nx, g.nx + 1); }
if (heated) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { size_t c = id(i, j, k);
            div[c] = (ux[c + si] - ux[c]) / g.dx + (g.rf[j + 1] * ur[c + sj] - g.rf[j] * ur[c]) / (g.c(j) * g.dr[j]) + (ut[c + 1] - ut[c]) / (g.c(j) * g.dth); }
        }
        if (heated) { if (periodic) wrap(div); else { copyplane(div, 0, -1); copyplane(div, g.nx - 1, g.nx); } halo(div, 0, false); }
    }
    struct HRow { vector<double> theta_row, theta_mp5, fx0, fx1, fr0, fr1, ft; HRow(int nt) : theta_row(size_t(nt) + 4), fx0(nt), fx1(nt), fr0(nt), fr1(nt), ft(nt + 1) {} };
    // ---- the enthalpy on its own grid, twice as fine in x and theta (hgrid=2) ----
    // Fine mass flux from the coarse one: faces that lie on coarse faces take its value with a linear slope (the mean is kept); the four faces inside a coarse cell are then chosen, with the smallest
    // correction, so that each fine cell has the divergence of the coarse one minus what its own expansion differs from the mean of the four. After the projection this is continuity in every fine cell.
    void fine_flux() {
        Domain& f = *F; const int nx = g.nx, nr = g.nr, nt = g.nt; const double hx = g.dx / 2, ht = g.dth / 2;
#pragma omp parallel for schedule(static)
        for (int i = 0; i <= nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) {
            const int kp = (k + 1) % nt, km = (k + nt - 1) % nt; const double v = Gx[id(i, j, k)], st = (Gx[id(i, j, kp)] - Gx[id(i, j, km)]) / 8; f.Gx[f.id(2 * i, j, 2 * k)] = v - st; f.Gx[f.id(2 * i, j, 2 * k + 1)] = v + st;
            if (i == nx) continue;
            const int ip = std::min(i + 1, nx - 1), im = std::max(i - 1, 0); const double wx = 0.25 / (ip - im);
            const double gt = Gt[id(i, j, k)], sx = wx * (Gt[id(ip, j, k)] - Gt[id(im, j, k)]); f.Gt[f.id(2 * i, j, 2 * k)] = gt - sx; f.Gt[f.id(2 * i + 1, j, 2 * k)] = gt + sx;
            if (j) { const double gr = Gr[id(i, j, k)], rx = wx * (Gr[id(ip, j, k)] - Gr[id(im, j, k)]), rth = (Gr[id(i, j, kp)] - Gr[id(i, j, km)]) / 8; for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) f.Gr[f.id(2 * i + a, j, 2 * k + b)] = gr + (a ? rx : -rx) + (b ? rth : -rth); }
            else for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) { f.Gr[f.id(2 * i + a, 0, 2 * k + b)] = 0; f.Gr[f.id(2 * i + a, nr, 2 * k + b)] = 0; }
        }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) { const double ir = 1 / g.c(j), idr = ir / g.dr[j], ix = 1 / hx, it = ir / ht; f.Gt[f.id(2 * i, j, 2 * nt)] = f.Gt[f.id(2 * i, j, 0)]; f.Gt[f.id(2 * i + 1, j, 2 * nt)] = f.Gt[f.id(2 * i + 1, j, 0)];
            for (int k = 0; k < nt; ++k) { const size_t c[2][2] = {{f.id(2 * i, j, 2 * k), f.id(2 * i, j, 2 * k + 1)}, {f.id(2 * i + 1, j, 2 * k), f.id(2 * i + 1, j, 2 * k + 1)}}; double X[2], T[2], e[2][2], m = 0;
                for (int b = 0; b < 2; ++b) X[b] = 0.5 * (f.Gx[c[0][b]] + f.Gx[c[1][b] + f.si]); for (int a = 0; a < 2; ++a) T[a] = 0.5 * (f.Gt[c[a][0]] + f.Gt[c[a][1] + 1]);
                for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) { const size_t q = c[a][b]; const double D = ((a ? f.Gx[q + f.si] - X[b] : X[b] - f.Gx[q])) * ix + (g.rf[j + 1] * f.Gr[q + f.sj] - g.rf[j] * f.Gr[q]) * idr + ((b ? f.Gt[q + 1] - T[a] : T[a] - f.Gt[q])) * it; e[a][b] = -D - f.rt[q]; m += e[a][b] / 4; }
                for (auto& row : e) for (double& v : row) v -= m;   // what is left sums to zero; the mean belongs to the coarse continuity
                const double f1 = -(3 * e[1][0] + 2 * e[1][1] + e[0][1]) / 4, f2 = f1 + e[1][0], f3 = f2 + e[1][1], f4 = f3 + e[0][1];
                f.Gx[c[1][0]] = X[0] + f1 * hx; f.Gx[c[1][1]] = X[1] - f3 * hx; f.Gt[c[1][1]] = T[1] + f2 * ht * g.c(j); f.Gt[c[0][1]] = T[0] - f4 * ht * g.c(j); } }
    }
    // Value of h a mass flux G carries through a face, from the four cells across it: the same choice as in enthalpy_rate (fine_defect would show a difference)
    double face_h(double G, double m2, double m1, double p1, double p2) const {
        if (!koren || std::min(m1, p1) >= guard) return 0.5 * (m1 + p1);
        const double U = G > 0 ? m1 : p1, a = G > 0 ? m1 - m2 : p1 - p2, d = G > 0 ? p1 - m1 : m1 - p1; return a * d > 0 ? U + 0.5 * std::copysign(std::min({2 * std::abs(d), (std::abs(a) + 2 * std::abs(d)) / 3, 2 * std::abs(a)}), d) : U;
    }
    // The expansion of a fine cell depends on the fluxes through the faces inside the coarse cell, and these on the expansion. Those four faces touch only the four fine cells of one coarse cell, so the two are made
    // consistent there, cell by cell: each correction of the fluxes changes the rates rt, what remains is corrected again. At the end div G + rt is the same number in all four cells: the error of continuity of the coarse cell.
    void settle_inner_fluxes() {
        Domain& f = *F; const int nx = g.nx, nr = g.nr, nt = g.nt; const double hx = g.dx / 2, ht = g.dth / 2; double worst = 0; long most = 0; const size_t S = f.si;
#pragma omp parallel for schedule(static) reduction(max : worst, most)
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) { const double ir = 1 / g.c(j), idr = ir / g.dr[j], ix = 1 / hx, it = ir / ht; f.Gt[f.id(2 * i, j, 2 * nt)] = f.Gt[f.id(2 * i, j, 0)]; f.Gt[f.id(2 * i + 1, j, 2 * nt)] = f.Gt[f.id(2 * i + 1, j, 0)];
            for (int k = 0; k < nt; ++k) { const size_t c[4] = {f.id(2 * i, j, 2 * k), f.id(2 * i, j, 2 * k + 1), f.id(2 * i + 1, j, 2 * k), f.id(2 * i + 1, j, 2 * k + 1)}; double e[4], w[4], m = 0, big = 0;
                for (int q = 0; q < 4; ++q) { const size_t u = c[q]; w[q] = pr.drho(f.h[u]) / f.rho[u]; e[q] = -((f.Gx[u + S] - f.Gx[u]) * ix + (g.rf[j + 1] * f.Gr[u + f.sj] - g.rf[j] * f.Gr[u]) * idr + (f.Gt[u + 1] - f.Gt[u]) * it + f.rt[u]); m += e[q] / 4; }
                for (double& v : e) { v -= m; big = std::max(big, std::abs(v)); }
                const double* h = f.h.data(); int n = 0;
                for (; n < 40 && big > 1e-12; ++n) { const double f1 = -(3 * e[2] + 2 * e[3] + e[1]) / 4, f2 = f1 + e[2], f3 = f2 + e[3], f4 = f3 + e[1]; double d[4] = {0, 0, 0, 0};
                    auto pass = [&](FTVector<double>& G, int s, int t, size_t st, double add, double scale) { const size_t u = c[t]; const double g0 = G[u], g1 = g0 + add * scale, m2 = h[c[s] - st], m1 = h[c[s]], p1 = h[u], p2 = h[u + st];   // from cell s into cell t
                        const double v0 = face_h(g0, m2, m1, p1, p2), v1 = face_h(g1, m2, m1, p1, p2); G[u] = g1; d[s] += w[s] * (g1 * (m1 - v1) - g0 * (m1 - v0)) / scale; d[t] -= w[t] * (g1 * (p1 - v1) - g0 * (p1 - v0)) / scale; };
                    pass(f.Gx, 0, 2, S, f1, hx); pass(f.Gx, 1, 3, S, -f3, hx); pass(f.Gt, 2, 3, 1, f2, ht * g.c(j)); pass(f.Gt, 0, 1, 1, -f4, ht * g.c(j));
                    m = 0; for (int q = 0; q < 4; ++q) { f.rt[c[q]] += d[q]; e[q] = -d[q]; m += e[q] / 4; } big = 0; for (double& v : e) { v -= m; big = std::max(big, std::abs(v)); } }
                worst = std::max(worst, big); most = std::max(most, long(n)); } }
        inner_left = worst; inner_most = int(most);
    }
    double fine_defect() const { const Domain& f = *F; double m = 0;   // largest error of continuity in a fine cell
#pragma omp parallel for schedule(static) reduction(max : m)
        for (int i = 0; i < f.g.nx; ++i) for (int j = 0; j < f.g.nr; ++j) for (int k = 0; k < f.g.nt; ++k) { const size_t c = f.id(i, j, k); m = std::max(m, std::abs((f.Gx[c + f.si] - f.Gx[c]) / f.g.dx + (g.rf[j + 1] * f.Gr[c + f.sj] - g.rf[j] * f.Gr[c]) / (g.c(j) * g.dr[j]) + (f.Gt[c + 1] - f.Gt[c]) / (g.c(j) * f.g.dth) + f.rt[c])); } return m; }
    void coarsen(const FTVector<double>& f, FTVector<double>& c) const {   // mean of the four fine cells
#pragma omp parallel for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { const size_t u = F->id(2 * i, j, 2 * k), v = u + F->si; c[id(i, j, k)] = 0.25 * (f[u] + f[u + 1] + f[v] + f[v + 1]); }
    }
    void coarse_properties() { F->properties(); coarse_from_fine(); }
    void coarse_from_fine() { coarsen(F->h, h); coarsen(F->rho, rho); coarsen(F->mu, mu); coarsen(F->K, K); hclip = std::max(hclip, F->hclip); property_edges(); }
    void refine_enthalpy(double b, double xh, double rimp) { F = std::make_unique<Domain>(Grid(2 * g.nx, g.nr, 2 * g.nt, g.Lx, b), pr, false, Re, Pr, 0, Q, xh, rimp, true); spread_h(); }
    void spread_h() {   // fine enthalpy from the coarse one: linear in each cell, slopes limited so that no new extremes arise; the mean is kept
        auto lim = [](double l, double r) { return l * r > 0 ? std::copysign(std::min({2 * std::abs(l), 2 * std::abs(r), 0.5 * std::abs(l + r)}), l) : 0.0; };
#pragma omp parallel for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { const size_t c = id(i, j, k); const int kp = (k + 1) % g.nt, km = (k + g.nt - 1) % g.nt; const double v = h[c], sx = i + 1 < g.nx ? 0.25 * lim(v - (i ? h[c - si] : 0), h[c + si] - v) : 0, st = 0.25 * lim(v - h[id(i, j, km)], h[id(i, j, kp)] - v);
            for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) F->h[F->id(2 * i + a, j, 2 * k + b)] = v + (a ? sx : -sx) + (b ? st : -st); }
    }
    void h_rhs() {   // on the fine grid: what rhs() does for the enthalpy on the common one
        const int nt = g.nt; const double kap = 1 / (Re * Pr), idt = 1 / g.dth; if (L.empty()) { L.resize(4); L[3].resize(size_t(g.nx) * std::max(jimp, 1) * nt); } a[3].swap(b[3]);
#pragma omp parallel
        { HRow wk(nt);
#pragma omp for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) { const size_t c0 = id(i, j, 0); enthalpy_rate(i, j, &b[3][c0], wk);
            if (j < jimp) for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; L[3][(size_t(i) * jimp + j) * nt + k] = kap * idt * idt / (g.c(j) * g.c(j)) * (K[c + 1] - 2 * K[c] + K[c - 1]) / rho[c]; } } }
    }
    void h_advance(int s, double dt) {
        const int nt = g.nt; const double al = AL[s] * dt;
#pragma omp parallel
        { vector<double> A(nt), B(nt), C(nt), w(nt), d(nt);
#pragma omp for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) { const size_t c0 = id(i, j, 0); const double *n1 = &b[3][c0], *n0 = &a[3][c0];
            for (int k = 0; k < nt; ++k) d[k] = dt * (GA[s] * n1[k] + ZE[s] * n0[k]);
            if (j < jimp) { const double* l = &L[3][(size_t(i) * jimp + j) * nt]; const double e = 0.5 * al / std::pow(g.dth * g.c(j), 2) / (Re * Pr); auto gam = [&](size_t u) { double dh = h[u] - h[u - 1]; return std::abs(dh) > 1e-9 ? (K[u] - K[u - 1]) / dh : 1.0; };
                for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; A[k] = -e * gam(c) / rho[c]; C[k] = -e * gam(c + 1) / rho[c]; B[k] = 1 - A[k] - C[k]; d[k] += al * l[k]; } cyclic(nt, A.data(), B.data(), C.data(), d.data(), w.data()); }
            std::copy(d.begin(), d.end(), &a[3][c0]); } }   // dh kept aside: h of the neighbours is still needed
        properties(true);
    }
    // dh/dt on one row of cells from the present G, h, K: (h div G - div(flux)) / rho; without the theta-conduction where that is implicit (j < jimp)
    void enthalpy_rate(int i, int j, double* R3, HRow& wk) const {
        const double idx = 1 / g.dx, idt = 1 / g.dth, kap = 1 / (Re * Pr); const int nt = g.nt, nr = g.nr; const size_t si = this->si, sj = this->sj;
        const double *Gx = this->Gx.data(), *Gr = this->Gr.data(), *Gt = this->Gt.data(), *rho = this->rho.data(), *h = this->h.data(), *K = this->K.data();
        const double ir = 1 / g.c(j), f1 = g.rf[j + 1], f0 = g.rf[j], idr = 1 / g.dr[j], id1 = 1 / g.drc[j + 1], id0 = 1 / g.drc[j], ex = j < jimp ? 0 : 1; const size_t c0 = id(i, j, 0);
        auto &theta_row = wk.theta_row, &fx0 = wk.fx0, &fx1 = wk.fx1, &fr0 = wk.fr0, &fr1 = wk.fr1, &ft = wk.ft;
                const double qw = q(i); const bool wall = j == nr - 1; const double gd = guard;
                // advected h on a face, from the four cells across it: mean of the two neighbours, or Koren's limited upwind-biased value (no new extrema)
                auto sel = [](bool test, double x, double y) { uint64_t a,b; std::memcpy(&a,&x,8);std::memcpy(&b,&y,8); uint64_t m=uint64_t(0)-uint64_t(test); a=(a&m)|(b&~m); std::memcpy(&x,&a,8); return x; };
                auto lim = [&](double G, double m2, double m1, double p1, double p2) { bool pos=G>0; const double U=sel(pos,m1,p1), a=sel(pos,m1-m2,p1-p2), d=sel(pos,p1-m1,m1-p1);
                    const double v=std::min(std::min(2*std::abs(d),(std::abs(a)+2*std::abs(d))/3),2*std::abs(a)); const double lv=U + sel(a*d>0,0.5*std::copysign(v,d),0.0); return sel(std::min(m1,p1)<gd,lv,0.5*(m1+p1)); };   // guarded: limited only where a neighbour is within `guard` of the inlet value, the mean of the two cells elsewhere
                if (koren) {
                    const double* H = h + c0; const ptrdiff_t S = si, J = sj; double* hp = theta_row.data(); std::copy(H, H+nt, hp+2); hp[0]=H[nt-2]; hp[1]=H[nt-1]; hp[nt+2]=H[0]; hp[nt+3]=H[1];
                    const double* xm2 = H - (i > 0 ? 2*S : S); const double* xp2 = H + (i+1 < g.nx ? 2*S : S);
                    const double* rm2 = H - (j > 0 ? 2*J : J); const double* rp2 = H + (j+2 <= nr ? 2*J : J);
if (!mp5 || !(periodic || (i+1>=3 && i+1<=g.nx-3))) {
#pragma omp simd
                    for(int k=0;k<nt;++k) { size_t c=c0+k; fx1[k]=Gx[c+si]*lim(Gx[c+si],H[k-S],H[k],H[k+S],xp2[k]); }
                    }
                    if(i == 0 && !periodic) {
#pragma omp simd
                        for(int k=0;k<nt;++k) fx0[k]=Gx[c0+k]*H[k-S];
                    } else if (!mp5 || !(periodic || (i>=3 && i<=g.nx-3))) {
#pragma omp simd
                        for(int k=0;k<nt;++k) { size_t c=c0+k; fx0[k]=Gx[c]*lim(Gx[c],xm2[k],H[k-S],H[k],H[k+S]); }
                    }
                    if(wall) std::fill(fr1.begin(),fr1.end(),0.0); else if (!mp5 || !(j+1>=3 && j+1<=nr-3)) {
#pragma omp simd
                        for(int k=0;k<nt;++k) {size_t c=c0+k; fr1[k]=Gr[c+sj]*lim(Gr[c+sj],H[k-J],H[k],H[k+J],rp2[k]);}
                    }
                    if(!j) std::fill(fr0.begin(),fr0.end(),0.0); else if (!mp5 || !(j>=3 && j<=nr-3)) {
#pragma omp simd
                        for(int k=0;k<nt;++k) {size_t c=c0+k;fr0[k]=Gr[c]*lim(Gr[c],rm2[k],H[k-J],H[k],H[k+J]);}
                    }
if (!mp5) {
#pragma omp simd
                    for(int k=0;k<nt;++k) {size_t c=c0+k; ft[k]=Gt[c]*lim(Gt[c],hp[k],hp[k+1],hp[k+2],hp[k+3]);}
                    ft[nt]=ft[0];
                    }
                    // MP5 is evaluated only when selected. Koren values above
                    // remain the fallback within two faces of physical boundaries.
                    // For radial stretching this is the requested uniform-index
                    // reconstruction, not a proven fifth-order nonuniform formula.
                    if (mp5) {
                        // Separate periodic scratch avoids a signed remainder per
                        // sample while keeping every face's input exactly the same.
                        wk.theta_mp5.resize(size_t(nt)+6);
                        double *pad=wk.theta_mp5.data();
                        std::copy(H,H+nt,pad+3);
                        for (int z=0;z<3;++z) {
                            pad[z]=H[(z-3+3*nt)%nt];
                            pad[nt+3+z]=H[z%nt];
                        }
                        auto face = [&](double flux, auto sample) __attribute__((always_inline)) {
                            const double pos=mp5_face(sample(-2),sample(-1),sample(0),sample(1),sample(2));
                            const double neg=mp5_face(sample(3),sample(2),sample(1),sample(0),sample(-1));
                            return flux * mp5_choose(flux>0,pos,mp5_choose(flux<0,neg,0.));
                        };
                        auto xface = [&](int f, int k, double flux) __attribute__((always_inline)) {
                            auto sample=[&](int off) __attribute__((always_inline)) { int q=f-1+off; if(periodic) q=(q%g.nx+g.nx)%g.nx; return h[id(q,j,k)]; };
                            return face(flux,sample);
                        };
                        auto rface = [&](int f, int k, double flux) __attribute__((always_inline)) {
                            auto sample=[&](int off) __attribute__((always_inline)) { return h[id(i,f-1+off,k)]; };
                            return face(flux,sample);
                        };
                        if(periodic || (i+1>=3 && i+1<=g.nx-3)) {
#pragma omp simd
                            for (int k=0;k<nt;++k) fx1[k]=xface(i+1,k,Gx[c0+k+si]);
                        }
                        if(periodic || (i>=3 && i<=g.nx-3)) {
#pragma omp simd
                            for (int k=0;k<nt;++k) fx0[k]=xface(i,k,Gx[c0+k]);
                        }
                        if(j+1>=3 && j+1<=nr-3) {
#pragma omp simd
                            for (int k=0;k<nt;++k) fr1[k]=rface(j+1,k,Gr[c0+k+sj]);
                        }
                        if(j>=3 && j<=nr-3) {
#pragma omp simd
                            for (int k=0;k<nt;++k) fr0[k]=rface(j,k,Gr[c0+k]);
                        }
#pragma omp simd
                        for (int k=0;k<nt;++k) {
                            const double pos=mp5_face(pad[k],pad[k+1],pad[k+2],pad[k+3],pad[k+4]);
                            const double neg=mp5_face(pad[k+5],pad[k+4],pad[k+3],pad[k+2],pad[k+1]);
                            const double flux=Gt[c0+k];
                            ft[k]=flux*mp5_choose(flux>0,pos,mp5_choose(flux<0,neg,0.));
                        }
                        ft[nt]=ft[0];
                    }
#pragma omp simd
                    for(int k=0;k<nt;++k) {size_t c=c0+k;
                        auto df = [&](size_t d, size_t st, double i1) { return kap * (K[d] - K[d - st]) * i1; };
                        double F = (fx1[k] - df(c + si, si, idx) - fx0[k] + df(c, si, idx)) * idx + ((wall ? -f1 * qw : f1 * (fr1[k] - df(c + sj, sj, id1))) - f0 * (fr0[k] - df(c, sj, id0))) * ir * idr + (ft[k+1] - df(c + 1, 1, ex * ir * idt) - ft[k] + df(c, 1, ex * ir * idt)) * ir * idt;
                        double dG=(Gx[c+si]-Gx[c])*idx+(f1*Gr[c+sj]-f0*Gr[c])*ir*idr+(Gt[c+1]-Gt[c])*ir*idt;
                        R3[k]=(h[c]*dG-F)/rho[c]; }

                } else
#pragma omp simd
                for (int k = 0; k < nt; ++k) { const size_t c = c0 + k;   // ---- enthalpy, divided by rho
                    auto ad = [&](size_t d, size_t s, const double* G, double i1) { return 0.5 * G[d] * (h[d] + h[d - s]) - kap * (K[d] - K[d - s]) * i1; };
                    double F = (ad(c + si, si, Gx, idx) - ad(c, si, Gx, idx)) * idx + ((wall ? -f1 * qw : f1 * ad(c + sj, sj, Gr, id1)) - f0 * ad(c, sj, Gr, id0)) * ir * idr + (ad(c + 1, 1, Gt, ex * ir * idt) - ad(c, 1, Gt, ex * ir * idt)) * ir * idt;
                    double dG = (Gx[c + si] - Gx[c]) * idx + (f1 * Gr[c + sj] - f0 * Gr[c]) * ir * idr + (Gt[c + 1] - Gt[c]) * ir * idt;
                    R3[k] = (h[c] * dG - F) / rho[c];
                }
    }
    // explicit terms into b[0..3]; the implicitly treated theta-diffusion (j < jimp) goes separately into L
    void rhs(vector<FTVector<double>>& L) {
        const double nu = 1 / Re, idx = 1 / g.dx, idt = 1 / g.dth, kap = 1 / (Re * Pr), tt = 2. / 3; const int nt = g.nt, nr = g.nr;
        const double *ux = this->ux.data(), *ur = this->ur.data(), *ut = this->ut.data(), *Gx = this->Gx.data(), *Gr = this->Gr.data(), *Gt = this->Gt.data(), *mu = this->mu.data(), *div = this->div.data(), *rho = this->rho.data(), *K = this->K.data();
        const size_t si = this->si, sj = this->sj;
#pragma omp parallel
        {
            HRow wk(nt);
#pragma omp for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < nr; ++j) {
            const double r = g.c(j), ir = 1 / r, f1 = g.rf[j + 1], f0 = g.rf[j], if1 = 1 / f1, if0 = j ? 1 / f0 : 0, idr = 1 / g.dr[j], id1 = 1 / g.drc[j + 1], id0 = 1 / g.drc[j], rm = j ? g.c(j - 1) : -r, idrm = j ? 1 / g.dr[j - 1] : 0, irm = 1 / rm;
            const double v1 = idr + ir, v0 = j ? idr - ir : 0, ex = j < jimp ? 0 : 1; const size_t c0 = id(i, j, 0);
            double *R0 = &b[0][c0], *R1 = &b[1][c0], *R2 = &b[2][c0];
#pragma omp simd
            for (int k = 0; k < nt; ++k) { const size_t c = c0 + k;   // ---- u_x at the left x-face of the cell
                auto fx = [&](size_t d) { return 0.25 * (Gx[d] + Gx[d + si]) * (ux[d] + ux[d + si]) - nu * mu[d] * (2 * (ux[d + si] - ux[d]) * idx - tt * div[d]); };
                auto fr = [&](size_t d, double i1) { return 0.25 * (Gr[d] + Gr[d - si]) * (ux[d] + ux[d - sj]) - nu * 0.25 * (mu[d] + mu[d - si] + mu[d - sj] + mu[d - sj - si]) * ((ux[d] - ux[d - sj]) * i1 + (ur[d] - ur[d - si]) * idx); };
                auto ft = [&](size_t d) { return 0.25 * (Gt[d] + Gt[d - si]) * (ux[d] + ux[d - 1]) - nu * 0.25 * (mu[d] + mu[d - si] + mu[d - 1] + mu[d - 1 - si]) * (ex * (ux[d] - ux[d - 1]) * ir * idt + (ut[d] - ut[d - si]) * idx); };
                R0[k] = -(fx(c) - fx(c - si)) * idx - (f1 * fr(c + sj, id1) - f0 * fr(c, id0)) * ir * idr - (ft(c + 1) - ft(c)) * ir * idt + gx * (0.5 * (rho[c] + rho[c - si]) - 1);
            }
            auto trt = [&](size_t d, double i1, double irf, double e) { return nu * 0.25 * (mu[d] + mu[d - 1] + mu[d - sj] + mu[d - sj - 1]) * ((ut[d] - ut[d - sj]) * i1 - 0.5 * (ut[d] + ut[d - sj]) * irf + e * (ur[d] - ur[d - 1]) * irf * idt); };   // tau_r_theta on the r-theta edge
            if (j > 0) {
#pragma omp simd
                for (int k = 0; k < nt; ++k) { const size_t c = c0 + k;   // ---- u_r at the inner r-face
                    auto fx = [&](size_t d) { return 0.25 * (Gx[d] + Gx[d - sj]) * (ur[d] + ur[d - si]) - nu * 0.25 * (mu[d] + mu[d - si] + mu[d - sj] + mu[d - sj - si]) * ((ur[d] - ur[d - si]) * idx + (ux[d] - ux[d - sj]) * id0); };
                    auto fr = [&](size_t d, double i1) { return 0.25 * (Gr[d] + Gr[d + sj]) * (ur[d] + ur[d + sj]) - nu * mu[d] * (2 * (ur[d + sj] - ur[d]) * i1 - tt * div[d]); };
                    auto ftt = [&](size_t d, double i1) { return 0.25 * (Gt[d] + Gt[d + 1]) * (ut[d] + ut[d + 1]) - nu * mu[d] * (2 * i1 * ((ut[d + 1] - ut[d]) * idt + 0.5 * (ur[d] + ur[d + sj])) - tt * div[d]); };
                    auto ft = [&](size_t d) { return 0.25 * (Gt[d] + Gt[d - sj]) * (ur[d] + ur[d - 1]) - trt(d, id0, if0, ex); };
                    R1[k] = -(fx(c + si) - fx(c)) * idx - (r * fr(c, idr) - rm * fr(c - sj, idrm)) * if0 * id0 - (ft(c + 1) - ft(c)) * if0 * idt + 0.5 * (ftt(c, ir) + ftt(c - sj, irm)) * if0;
                }
            } else for (int k = 0; k < nt; ++k) R1[k] = 0;
#pragma omp simd
            for (int k = 0; k < nt; ++k) { const size_t c = c0 + k;   // ---- u_theta at the lower theta-face
                auto fx = [&](size_t d) { return 0.25 * (Gx[d] + Gx[d - 1]) * (ut[d] + ut[d - si]) - nu * 0.25 * (mu[d] + mu[d - si] + mu[d - 1] + mu[d - 1 - si]) * ((ut[d] - ut[d - si]) * idx + (ux[d] - ux[d - 1]) * ir * idt); };
                auto fr = [&](size_t d, double i1, double irf) { return 0.25 * (Gr[d] + Gr[d - 1]) * (ut[d] + ut[d - sj]) - trt(d, i1, irf, 1.0); };
                auto ftt = [&](size_t d) { return 0.25 * (Gt[d] + Gt[d + 1]) * (ut[d] + ut[d + 1]) - nu * mu[d] * (2 * ir * (ex * (ut[d + 1] - ut[d]) * idt + 0.5 * (ur[d] + ur[d + sj])) - tt * div[d]); };
                R2[k] = -(fx(c + si) - fx(c)) * idx - (v1 * fr(c + sj, id1, if1) - v0 * fr(c, id0, if0)) - (ftt(c) - ftt(c - 1)) * ir * idt;
            }
            // (1/r^2) d(r^2 F)/dr = (F1 - F0)/dr + (F1 + F0)/r: exact for F constant (uniform flow across the axis) and for F ~ r. Innermost ring: (3 F1 + F0) / f1, with F0 on the axis added here
            if (j == 0) for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; const int hh = nt / 2;
                auto hr = [&](int q) { q = (q + nt) % nt; return 0.5 * if1 * (ur[c0 + sj + q] + ur[c0 + sj + (q + hh) % nt]); };   // d u_r / dr on the axis
                R2[k] -= if1 * (0.25 * (Gr[c] + Gr[c - 1]) * (ut[c] + ut[c - sj]) - nu * 0.25 * (mu[c] + mu[c - 1] + mu[c - sj] + mu[c - sj - 1]) * (hr(k) - hr(k - 1)) * idt); }   // tau_r_theta there is mu d/dtheta (d u_r / dr)
            if (heated && !F) enthalpy_rate(i, j, &b[3][c0], wk);
            if (j < jimp) for (int k = 0; k < nt; ++k) { const size_t c = c0 + k, l = (size_t(i) * jimp + j) * nt + k; double e = nu * idt * idt * ir * ir;
                auto m4 = [&](size_t d, size_t s) { return 0.25 * (mu[d] + mu[d - s] + mu[d - 1] + mu[d - 1 - s]); };
                L[0][l] = e * (m4(c + 1, si) * (ux[c + 1] - ux[c]) - m4(c, si) * (ux[c] - ux[c - 1]));
                L[1][l] = j ? nu * idt * idt * if0 * if0 * (m4(c + 1, sj) * (ur[c + 1] - ur[c]) - m4(c, sj) * (ur[c] - ur[c - 1])) : 0;
                L[2][l] = 2 * e * (mu[c] * (ut[c + 1] - ut[c]) - mu[c - 1] * (ut[c] - ut[c - 1]));
                if (heated && !F) L[3][l] = kap * idt * idt * ir * ir * (K[c + 1] - 2 * K[c] + K[c - 1]) / rho[c];
            }
        }
        }
    }
    // d rho / dt = rho'(h) dh/dt with the predicted G, at the end of the sub-step. The difference (rho - rho_old) / (al dt) instead carries a term 0.5 rho'' (dh)^2 / (al dt)
    // that depends on the sub-step length: the mass flux then wobbles between sub-steps and heat is lost, about 1% of the wall heat at dt = 4e-3.
    void expansion_rate() {
        if (F) { fine_flux(); F->expansion_rate(); settle_inner_fluxes(); if (rt.empty()) rt.resize(rho.size()); coarsen(F->rt, rt); return; }
        const int nt = g.nt; if (rt.empty()) rt.resize(rho.size());
#pragma omp parallel
        { HRow wk(nt);
#pragma omp for schedule(static)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) { const size_t c0 = id(i, j, 0); Gt[c0 + nt] = Gt[c0]; double* o = &rt[c0]; enthalpy_rate(i, j, o, wk); const double e = j < jimp ? 1 / (Re * Pr * std::pow(g.dth * g.c(j), 2)) : 0;
            for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; o[k] = pr.drho(h[c]) * (o[k] + e * (K[c + 1] - 2 * K[c] + K[c - 1]) / rho[c]); } } }
    }
    static void cyclic(int n, double* A, double* B, double* C, double* d, double* w) {   // periodic tridiagonal (Sherman-Morrison)
        double gm = -B[0], al = C[n - 1], be = A[0]; B[0] -= gm; B[n - 1] -= al * be / gm; for (int k = 0; k < n; ++k) w[k] = 0; w[0] = gm; w[n - 1] = al;
        for (int k = 1; k < n; ++k) { double m = A[k] / B[k - 1]; B[k] -= m * C[k - 1]; d[k] -= m * d[k - 1]; w[k] -= m * w[k - 1]; }
        d[n - 1] /= B[n - 1]; w[n - 1] /= B[n - 1]; for (int k = n - 2; k >= 0; --k) { d[k] = (d[k] - C[k] * d[k + 1]) / B[k]; w[k] = (w[k] - C[k] * w[k + 1]) / B[k]; }
        double f = (d[0] + be * d[n - 1] / gm) / (1 + w[0] + be * w[n - 1] / gm); for (int k = 0; k < n; ++k) d[k] -= f * w[k];
    }
    vector<FTVector<double>> L;
    void stage(int s, double dt, const Domain* gen) {
        const int nx = g.nx, nr = g.nr, nt = g.nt, nq = heated && !F ? 4 : 3; const double al = AL[s] * dt; if (L.empty()) {
            const size_t stride = size_t(std::max(jimp, 1)) * nt, len = size_t(nx) * stride;
            L.resize(4); for (auto& v : L) v.resize(len);
#pragma omp parallel for schedule(static)
            for (int i = 0; i < nx; ++i) for (auto& v : L) std::fill(v.data() + size_t(i)*stride, v.data() + size_t(i+1)*stride, 0.0);
        }
        for (int q = 0; q < nq; ++q) a[q].swap(b[q]);   // a: previous stage, b: this one
        Domain& H = F ? *F : *this;   // the grid of the enthalpy, for its budget
        auto total = [&](bool e) { double t = 0;
#pragma omp parallel for schedule(static) reduction(+ : t)
            for (int i = 0; i < H.g.nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < H.g.nt; ++k) { const size_t c = H.id(i, j, k); t += H.rho[c] * (e ? H.h[c] : 1) * g.c(j) * g.dr[j]; } return t * H.g.dx * H.g.dth; };
        const bool mon = watch && heated && !periodic; if (mon && s == 0) { bal.E0 = total(true); bal.M0 = total(false); bal.fe = bal.fm = 0; }
        rhs(L); if (F) F->h_rhs(); auto& rold = rho_old;
        if (mon) { double B = 0;   // minus the sum of the discrete flux divergence: only the boundary fluxes are left
#pragma omp parallel for schedule(static) reduction(+ : B)
            for (int i = 0; i < H.g.nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < H.g.nt; ++k) { const size_t c = H.id(i, j, k); const double r = g.c(j), dG = (H.Gx[c + H.si] - H.Gx[c]) / H.g.dx + (g.rf[j + 1] * H.Gr[c + H.sj] - g.rf[j] * H.Gr[c]) / (r * g.dr[j]) + (H.Gt[c + 1] - H.Gt[c]) / (r * H.g.dth); B -= (H.h[c] * dG - H.b[3][c] * H.rho[c]) * r * g.dr[j]; }
            double in = 0, out = 0; for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { const double dA = g.c(j) * g.dr[j] * g.dth; in += Gx[id(0, j, k)] * dA; out += Gx[id(nx, j, k)] * dA; }
            B *= H.g.dx * H.g.dth; bal.fe += dt * (GA[s] * B + ZE[s] * bal.last); bal.last = B; if (rate) bal.fm += dt * GA[s] * (in - out); static double pm = 0; if (rate) bal.fm += dt * ZE[s] * pm; pm = in - out; }
        const int i0 = periodic ? 0 : 1;
#pragma omp parallel
        {
            vector<double> A(nt), B(nt), C(nt), w(nt), d(nt);
#pragma omp for schedule(static)
            for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int q = 0; q < nq; ++q) {
                if ((q == 0 && i < i0) || (q == 1 && j == 0)) continue;
                const size_t c0 = id(i, j, 0); double* X = q == 0 ? &Gx[c0] : q == 1 ? &Gr[c0] : q == 2 ? &Gt[c0] : &h[c0]; const double *n1 = &b[q][c0], *n0 = &a[q][c0], *P = &p[c0];
                const size_t off = q == 0 ? si : q == 1 ? sj : 1; const double idl = q == 0 ? 1 / g.dx : q == 1 ? 1 / g.drc[j] : q == 2 ? 1 / (g.c(j) * g.dth) : 0;
#pragma omp simd
                for (int k = 0; k < nt; ++k) d[k] = dt * (GA[s] * n1[k] + ZE[s] * n0[k]) - al * idl * (q < 3 ? P[k] - P[ptrdiff_t(k) - ptrdiff_t(off)] : 0);
                if (j < jimp) {
                    const double* l = &L[q][(size_t(i) * jimp + j) * nt]; double rr = q == 1 ? g.rf[j] : g.c(j), e = 0.5 * al / (g.dth * g.dth * rr * rr) * (q == 3 ? 1 / (Re * Pr) : (q == 2 ? 2 : 1) / Re);
                    for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; double m0, m1, ro;
                        if (q == 3) { auto gam = [&](size_t u) { double dh = h[u] - h[u - 1]; return std::abs(dh) > 1e-9 ? (K[u] - K[u - 1]) / dh : 1.0; }; m0 = gam(c); m1 = gam(c + 1); ro = rho[c]; }
                        else if (q == 2) { m0 = mu[c - 1]; m1 = mu[c]; ro = 0.5 * (rho[c] + rho[c - 1]); }
                        else { m0 = 0.25 * (mu[c] + mu[c - off] + mu[c - 1] + mu[c - 1 - off]); m1 = 0.25 * (mu[c + 1] + mu[c + 1 - off] + mu[c] + mu[c - off]); ro = 0.5 * (rho[c] + rho[c - off]); }
                        A[k] = -e * m0 / ro; C[k] = -e * m1 / ro; B[k] = 1 - A[k] - C[k]; d[k] = (d[k] + al * l[k]) / (q == 3 ? 1 : ro); }
                    cyclic(nt, A.data(), B.data(), C.data(), d.data(), w.data());
                    if (q < 3) for (int k = 0; k < nt; ++k) { const size_t c = c0 + k; d[k] *= 0.5 * (rho[c] + rho[c - (q == 2 ? 1 : off)]); }
                }
                if (q < 3) for (int k = 0; k < nt; ++k) X[k] += d[k]; else std::copy(d.begin(), d.end(), &a[3][c0]);   // dh kept aside: h of neighbours is still needed
            }
        }
        if (heated) {
            // Preserve the old density without copying it; properties rewrites the current field.
            rho.swap(rho_old);
            if (F) { F->h_advance(s, dt); coarse_from_fine(); } else properties(true);
        }
        const bool inst = heated && rate; auto expansion = [&](size_t c) { return inst ? rt[c] : (rho[c] - rold[c]) / al; };   // d rho / dt
        if (periodic) std::copy(&Gx[id(0, -1, -1)], &Gx[id(0, -1, -1)] + si, &Gx[id(nx, -1, -1)]);
        else {
            for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) Gx[id(0, j, k)] = gen ? gen->Gx[id(0, j, k)] : inlet(j);
            double uo = 0, ar = 0;
            for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { double dA = g.c(j) * g.dr[j] * g.dth; uo += ux[id(nx, j, k)] * dA; ar += dA; }
            uo /= ar; const size_t e = si; vector<double>& prev = outprev; if (prev.empty()) prev.assign(size_t(nr) * nt, 0);
            for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t c = id(nx, j, k); const size_t l = size_t(j) * nt + k; const auto& ro = heated ? rold : rho;
                const double up = ux[c - e] * 0.5 * (ro[c - e] + ro[c - 2 * e]), N = -uo * (Gx[c] - up) / g.dx;   // all at the start of the sub-step, advanced with the same RK3 as the interior
                Gx[c] += dt * (GA[s] * N + ZE[s] * prev[l]); prev[l] = N; }
        }
        constexpr int tile=16;
        auto defect = [&](size_t c, int j) { return (Gx[c + si] - Gx[c]) / g.dx + (g.rf[j + 1] * Gr[c + sj] - g.rf[j] * Gr[c]) / (g.c(j) * g.dr[j]) + (Gt[c + 1] - Gt[c]) / (g.c(j) * g.dth) + (heated ? expansion(c) : 0); };
        // The expansion depends on the mass flux, and the projection changes the mass flux. One pass uses the flux before the projection; where the density varies strongly (|grad ln rho| / k above about 0.4
        // for a wave number k) the error then grows by a factor per step, whatever dt is, and the run blows up. Each further pass takes the expansion from the corrected flux. The passes before the last are relaxed,
        // which keeps the iteration contracting for larger density gradients; the last one is not, so the flux satisfies continuity with the expansion it used.
        // With passes > 1, further passes follow until the largest defect is at most 0.4 of the first one or at rounding level (the ripple needs 0.5 to grow with two passes), at most 12.
        double first = 0; bool final_pass = false;
        for (int pass = 0; !final_pass; ++pass) { final_pass = !inst || pass + 1 >= passes;
        if (inst) expansion_rate();
        if (!periodic) { double in = 0, st = 0, out = 0; for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { const double dA = g.c(j) * g.dr[j] * g.dth; in += Gx[id(0, j, k)] * dA; out += Gx[id(nx, j, k)] * dA; }
#pragma omp parallel for reduction(+ : st)
            for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) if (heated) { size_t c = id(i, j, k); st += expansion(c) * g.c(j) * g.dr[j] * g.dth * g.dx; }
            double f = (in - st) / out; for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) Gx[id(nx, j, k)] *= f;
        }
#pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) { Gt[id(i, j, nt)] = Gt[id(i, j, 0)]; for (int k = 0; k < nt; ++k) { Gr[id(i, 0, k)] = 0; Gr[id(i, nr, k)] = 0; } }
        auto& phi = a[0];   // scratch until the next swap makes it "b"
        if (heated) {
            double worst = 0;
#pragma omp parallel for schedule(static) reduction(max : worst)
            for (int i=0; i<nx; ++i) for(int j=0;j<nr;++j) { size_t c0=id(i,j,0); double w = 0;
#pragma omp simd reduction(max : w)
                for(int k=0;k<nt;++k) { const double d = defect(c0+k,j)/al; div[c0+k]=d; w = std::max(w, std::abs(d)); }
                worst = std::max(worst, w);
            }
            if (!pass) first = worst; else if (final_pass && worst > 0.4 * first && worst * al > 1e-10 && pass < 11) final_pass = false;
            most_passes = std::max(most_passes, pass + 1);
        }
        const double relax = final_pass ? 1 : 0.8;
        ps.solve([&](int i, int j, double* o) { size_t c0 = id(i, j, 0); if(heated) std::copy(div.data()+c0,div.data()+c0+nt,o); else for (int k = 0; k < nt; ++k) o[k] = defect(c0 + k, j) / al; },
                 [&](int i, int j, const double* o, double nrm) { size_t c0 = id(i, j, 0); for (int k = 0; k < nt; ++k) phi[c0 + k] = o[k] * nrm * relax; phi[c0 - 1] = phi[c0 + nt - 1]; });
        if (periodic) std::copy(&phi[id(nx - 1, -1, -1)], &phi[id(nx - 1, -1, -1)] + si, &phi[id(-1, -1, -1)]);
        if (!periodic && heated) {
#pragma omp parallel for schedule(static)
            for (int ib=0; ib<nx; ib+=tile) {
                int last=std::min(ib+tile,nx);
                for(int i=ib;i<last;++i) {
                    for(int j=0;j<nr;++j) { size_t c0=id(i,j,0); for(int k=0;k<nt;++k) {size_t c=c0+k;
                        if (i >= i0) Gx[c]-=al*(phi[c]-phi[c-si])/g.dx;
                        if (j) Gr[c]-=al*(phi[c]-phi[c-sj])/g.drc[j];
                        Gt[c]-=al*(phi[c]-phi[c-1])/(g.c(j)*g.dth); p[c]+=phi[c];
                        if (final_pass) { ux[c]=Gx[c]*2/(rho[c]+rho[c-si]); ur[c]=j ? Gr[c]*2/(rho[c]+rho[c-sj]) : 0; ut[c]=Gt[c]*2/(rho[c]+rho[c-1]); }
                    } p[c0-1]=p[c0+nt-1]; }
                    if (final_pass) { halo_row(ux,0,true,i); halo_row(ur,1,false,i); halo_row(ut,2,true,i);
                    if (i>ib) divergence_plane(i-1); }
                }
            }
        } else {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) { size_t c0 = id(i, j, 0); for (int k = 0; k < nt; ++k) { size_t c = c0 + k;
            if (i >= i0) Gx[c] -= al * (phi[c] - phi[c - si]) / g.dx; if (j) Gr[c] -= al * (phi[c] - phi[c - sj]) / g.drc[j]; Gt[c] -= al * (phi[c] - phi[c - 1]) / (g.c(j) * g.dth); p[c] += phi[c]; } p[c0 - 1] = p[c0 + nt - 1]; }
        }
        }   // passes
        if (periodic) std::copy(&p[id(nx - 1, -1, -1)], &p[id(nx - 1, -1, -1)] + si, &p[id(-1, -1, -1)]);
        if (periodic && force) {   // constant mass flux; the correction is the mean pressure gradient
            double m = 0, A = 0; for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { double dA = g.c(j) * g.dr[j]; m += Gx[id(0, j, k)] * dA; A += dA; }
            double d = 1 - m / A; if (s == 0) dpdx = 0; dpdx += d / dt;
#pragma omp parallel for schedule(static)
            for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) Gx[id(i, j, k)] += d;
        }
        if (periodic) std::copy(&Gx[id(0, -1, -1)], &Gx[id(0, -1, -1)] + si, &Gx[id(nx, -1, -1)]);
        else if (gen) for (auto pq : {std::pair(&ur, &gen->ur), std::pair(&Gr, &gen->Gr), std::pair(&ut, &gen->ut), std::pair(&Gt, &gen->Gt)}) std::copy(&(*pq.second)[id(-1, -1, -1)], &(*pq.second)[id(-1, -1, -1)] + si, &(*pq.first)[id(-1, -1, -1)]);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) Gt[id(i, j, nt)] = Gt[id(i, j, 0)];
        if (!pm.empty()) {   // pressure of the whole step: that of one sub-step is off by up to several times the mean gradient; the flow feels the three with the weights AL
#pragma omp parallel for schedule(static)
            for (size_t c = 0; c < p.size(); ++c) pm[c] = (s ? pm[c] : 0) + AL[s] * p[c];
        }
        double dm = 0;
        if (s == 2) {
#pragma omp parallel for schedule(static) reduction(max : dm)
            for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) dm = std::max(dm, std::abs(defect(id(i, j, k), j)));
            divmax = dm; time += dt;
        }
        if (F) { expansion_rate(); if (s == 2) fine_div = fine_defect(); }   // the last projection changed the flux: its own expansion once more
        if (!periodic && heated) velocities_pipelined(tile); else velocities();
        if (mon) { double in = 0, out = 0; for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { const double dA = g.c(j) * g.dr[j] * g.dth; in += Gx[id(0, j, k)] * dA; out += Gx[id(nx, j, k)] * dA; } if (!rate) bal.fm += al * (in - out);
            if (s == 2) { double Q = 0; for (int i = 0; i < nx; ++i) Q += q(i) * 2 * M_PI * g.dx; bal.energy = Q ? (total(true) - bal.E0 - bal.fe) / dt / Q : 0; bal.mass = (total(false) - bal.M0 - bal.fm) / dt / in; } }
    }
    // bal: energy and mass that appear or vanish in one step, as a share of the wall heat and of the inlet mass flux
    std::string scalar_file; double fine_div = 0, inner_left = 0; int inner_most = 0; int passes = 2, most_passes = 0; double guard = 1e300; bool force = true, koren = true, mp5 = false, rate = false, watch = false; struct Balance { double E0 = 0, M0 = 0, fe = 0, fm = 0, last = 0, energy = 0, mass = 0; } bal; vector<double> outprev; double inlet(int j) const { return 2 * (1 - g.c(j) * g.c(j)); }
    void start() { for (auto pq : {std::pair(&Gx, &ux), std::pair(&Gr, &ur), std::pair(&Gt, &ut)}) *pq.first = *pq.second; if (heated) { if (F) coarse_properties(); else properties();
#pragma omp parallel for
            for (int i = 0; i <= g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { size_t c = id(i, j, k); Gx[c] *= 0.5 * (rho[c] + rho[c - si]); } }
        velocities(); if (F) expansion_rate(); }
    // rate of the explicit diffusion terms (viscosity and conduction), estimated cell by cell from local coefficients, not a proven bound: the RK3 limit on the real axis is 2.51 / rate. theta is implicit for j < jimp
    double diffusion_rate() const { double m = 0; const double kap = 1 / (Re * Pr);
#pragma omp parallel for reduction(max : m)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) { const double w = 4 * (1 / (g.dx * g.dx) + 1 / (g.dr[j] * g.dr[j]) + (j < jimp ? 0 : 1 / std::pow(g.c(j) * g.dth, 2)));
            for (int k = 0; k < g.nt; ++k) { const size_t c = id(i, j, k); m = std::max(m, w * std::max(scalar ? 0.0 : 4. / 3 * mu[c] / Re, heated && !F ? kap * pr.dK(h[c]) : 0.0) / rho[c]); } }
        return F ? std::max(m, F->diffusion_rate()) : m; }
    double cfl(double dt) const { double m = 0;
        if (scalar) {
#pragma omp parallel for reduction(max : m)
            for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { const size_t c = id(i, j, k); m = std::max(m, (std::abs(Gx[c]) / g.dx + std::abs(Gr[c]) / g.dr[j] + std::abs(Gt[c]) / (g.c(j) * g.dth)) / rho[c]); }
            return m * dt; }
        if (F) m = F->cfl(1);
#pragma omp parallel for reduction(max : m)
        for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { size_t c = id(i, j, k); m = std::max(m, std::abs(ux[c]) / g.dx + std::abs(ur[c]) / g.dr[j] + std::abs(ut[c]) / (g.c(j) * g.dth)); }
        return m * dt; }
    double wall_shear() const { double s = 0; for (int i = 0; i < g.nx; ++i) for (int k = 0; k < g.nt; ++k) s += (heated ? muw[size_t(i + 1) * (g.nt + 2) + k + 1] : 1) * 0.5 * (ux[id(i, g.nr - 1, k)] + ux[id(i + 1, g.nr - 1, k)]); return s / (double(g.nx) * g.nt) / (1 - g.c(g.nr - 1)) / Re; }
};
#include "pipe3d_main.inc"
