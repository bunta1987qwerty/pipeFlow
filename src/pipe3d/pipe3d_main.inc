// command line: key=value ...   (mode=run | stokes | poiseuille | bench)
struct Args { std::map<std::string, std::string> m; std::map<std::string, bool> used;
    Args(int n, char** v) { for (int i = 1; i < n; ++i) { std::string s = v[i]; auto e = s.find('='); require(e != std::string::npos, "expected key=value, got " + s); m[s.substr(0, e)] = s.substr(e + 1); } }
    std::string s(const std::string& k, const std::string& d) { used[k] = true; return m.count(k) ? m[k] : d; }
    double d(const std::string& k, double v) { used[k] = true; return m.count(k) ? std::stod(m[k]) : v; }
    int i(const std::string& k, int v) { return int(std::lround(d(k, v))); }
    bool has(const std::string& k) const { return m.count(k) > 0; }
    void done() { for (auto& p : m) require(used.count(p.first), "unknown option " + p.first); } };
static void save(const std::string& f, const Domain& D, bool first) { std::ofstream o(f, first ? std::ios::binary : std::ios::binary | std::ios::app); int n[3] = {D.g.nx, D.g.nr, D.g.nt}; o.write((char*)n, 12); o.write((char*)&D.time, 8);
    for (auto* v : {&D.Gx, &D.Gr, &D.Gt, &D.h, &D.p}) o.write((const char*)v->data(), v->size() * 8); require(bool(o), "write failed: " + f); }
// one picture frame: cell-centred ux, ur, ut and temperature of the heated pipe, single precision; written under another name first, so that a reader sees only complete files
static void frame(const std::string& f, const Domain& D, double b, double Lx) { const auto& g = D.g; const size_t N = size_t(g.nx) * g.nr * g.nt; std::vector<float> v(4 * N);
#pragma omp parallel for
    for (int i = 0; i < g.nx; ++i) for (int j = 0; j < g.nr; ++j) for (int k = 0; k < g.nt; ++k) { const size_t c = D.id(i, j, k), o = (size_t(i) * g.nr + j) * g.nt + k;
        v[o] = float(0.5 * (D.ux[c] + D.ux[D.id(i + 1, j, k)])); v[N + o] = float(0.5 * ((j ? D.ur[c] : 0) + (j + 1 < g.nr ? D.ur[D.id(i, j + 1, k)] : 0))); v[2 * N + o] = float(0.5 * (D.ut[c] + D.ut[D.id(i, j, (k + 1) % g.nt)])); v[3 * N + o] = float(D.pr.constant ? D.h[c] : D.pr.lookup(D.pr.T, D.h[c])); }
    std::ofstream o(f + ".tmp", std::ios::binary); const int n[3] = {g.nx, g.nr, g.nt}; const double d[3] = {D.time, b, Lx}; o.write((const char*)n, 12); o.write((const char*)d, 24); o.write((const char*)v.data(), v.size() * 4); o.close(); require(bool(o) && !std::rename((f + ".tmp").c_str(), f.c_str()), "frame not written: " + f); }
static void restore(std::ifstream& i, Domain& D) { int n[3]; i.read((char*)n, 12); require(n[0] == D.g.nx && n[1] == D.g.nr && n[2] == D.g.nt, "restart grid differs"); i.read((char*)&D.time, 8);
    for (auto* v : {&D.Gx, &D.Gr, &D.Gt, &D.h, &D.p}) i.read((char*)v->data(), v->size() * 8); require(bool(i), "restart file is short"); if (D.heated) D.properties(); D.velocities();
    if (!D.periodic) for (size_t c = D.id(-1, -1, -1), e = c + D.si; c < e; ++c) { D.ur[c] = D.Gr[c]; D.ut[c] = D.Gt[c]; } }   // inlet plane, density 1
struct Stats {   // theta- and time-averages at cell centres; x kept for the heated pipe, averaged for the generator
    const Domain& D; bool overx; int mx; double n = 0; vector<double> s, w; static constexpr int NV = 28;   // see the header line in write(); phi is the dissipation mu (2 S:S - 2/3 div^2)
    Stats(const Domain& d, bool o) : D(d), overx(o), mx(o ? 1 : d.g.nx), s(size_t(mx) * d.g.nr * NV), w(size_t(mx) * 3) {}
    // from squares of gradients where they live on the staggered grid: normal strains at the centre, shears on the four edges around it
    double dissipation(int i, int j, int k, double& dv) const { const auto& g = D.g; const double r = g.c(j), it = 1 / g.dth, ix = 1 / g.dx; const size_t c = D.id(i, j, k), I = D.si, J = D.sj;
        const double xx = (D.ux[c + I] - D.ux[c]) * ix, rr = (D.ur[c + J] - D.ur[c]) / g.dr[j], tt = ((D.ut[c + 1] - D.ut[c]) * it + 0.5 * (D.ur[c] + D.ur[c + J])) / r; dv = xx + rr + tt;
        double s = D.mu[c] * (2 * (xx * xx + rr * rr + tt * tt) - 2. / 3 * dv * dv), e = 0, w = 0; auto mu4 = [&](size_t d, size_t a, size_t b) { return 0.25 * (D.mu[d] + D.mu[d - a] + D.mu[d - b] + D.mu[d - a - b]); };
        for (size_t d : {c, c + I}) for (int q = 0; q < 2; ++q) { const size_t m = d + q * J; const double t = (D.ux[m] - D.ux[m - J]) / g.drc[j + q] + (D.ur[m] - D.ur[m - I]) * ix; if (i + int(d != c) == 0 && !D.periodic) continue; e += mu4(m, I, J) * t * t; w += 1; } s += e / w; e = w = 0;   // x-r
        for (size_t d : {c, c + I}) for (int q = 0; q < 2; ++q) { const size_t m = d + q; const double t = (D.ut[m] - D.ut[m - I]) * ix + (D.ux[m] - D.ux[m - 1]) * it / r; if (i + int(d != c) == 0 && !D.periodic) continue; e += mu4(m, I, 1) * t * t; w += 1; } s += e / w; e = w = 0;   // x-theta
        for (int a = 0; a < 2; ++a) for (int q = 0; q < 2; ++q) { if (j + a == 0) continue; const size_t m = c + a * J + q; const double f = g.rf[j + a], t = f * (D.ut[m] / g.c(j + a) - D.ut[m - J] / g.c(j + a - 1)) / g.drc[j + a] + (D.ur[m] - D.ur[m - 1]) * it / f; e += mu4(m, J, 1) * t * t; w += 1; }   // r-theta, not on the axis
        return (s + e / w) / D.Re; }
    void add(double wt = 1) { const auto& g = D.g; n += wt; const auto& P = D.pm.empty() ? D.p : D.pm;   // pm: the pressure of the whole time step
#pragma omp parallel for schedule(static) if (!overx)
        for (int i = 0; i < g.nx; ++i) { int ii = overx ? 0 : i; double f = wt / g.nt / (overx ? g.nx : 1);
            for (int j = 0; j < g.nr; ++j) { double* S = &s[(size_t(ii) * g.nr + j) * NV]; double a[NV] = {};
                for (int k = 0; k < g.nt; ++k) { size_t c = D.id(i, j, k); double u = 0.5 * (D.ux[c] + D.ux[c + D.si]), v = 0.5 * (D.ur[c] + D.ur[c + D.sj]), r = D.rho[c], h = D.h[c], G = 0.5 * (D.Gx[c] + D.Gx[c + D.si]), V = 0.5 * (D.Gr[c] + D.Gr[c + D.sj]);
                    auto sq = [&](const FTVector<double>& a, const FTVector<double>& b, size_t o) { return 0.5 * (a[c] * b[c] + a[c + o] * b[c + o]); };   // mean of the products on the two faces: the product of the means would smooth eddies of a few cells away
                    double q[NV] = {u, r, h, D.pr.constant ? h : D.pr.lookup(D.pr.T, h), G, sq(D.Gx, D.ux, D.si), V * u, V * v, sq(D.Gt, D.ut, 1), V * h, h * h, D.mu[c], G * h,
                        V, D.K[c], sq(D.ux, D.ux, D.si), v * v, sq(D.ut, D.ut, 1), u * v, 0, P[c], P[c] * u, P[c] * v, 0, 0, G * u * u, r * r, r * h}; q[19] = q[3] * q[3]; double dv; q[24] = dissipation(i, j, k, dv); q[23] = P[c] * dv; for (int m = 0; m < NV; ++m) a[m] += q[m]; }
                for (int m = 0; m < NV; ++m) S[m] += a[m] * f; }
            double hw = 0, Tw = 0, tw = 0; for (int k = 0; k < g.nt; ++k) { size_t l = size_t(i + 1) * (g.nt + 2) + k + 1, c = D.id(i, g.nr - 1, k); double x = D.heated ? (D.pr.constant ? D.Kw[l] : D.pr.h_of_K(D.Kw[l])) : 0; hw += x; Tw += D.pr.constant ? x : D.pr.lookup(D.pr.T, x); tw += D.muw[l] * 0.5 * (D.ux[c] + D.ux[c + D.si]) / (1 - g.c(g.nr - 1)) / D.Re; }
            w[ii * 3] += hw * f; w[ii * 3 + 1] += Tw * f; w[ii * 3 + 2] += tw * f; } }
    // running sums next to the checkpoint, so that a restart with resume=1 continues the averages
    void keep(const std::string& f) const { { std::ofstream o(f + ".tmp", std::ios::binary); double hd[4] = {n, double(s.size()), double(w.size()), D.time}; o.write((char*)hd, 32); o.write((char*)s.data(), s.size() * 8); o.write((char*)w.data(), w.size() * 8); require(bool(o), "write failed: " + f); } require(!std::rename((f + ".tmp").c_str(), f.c_str()), "cannot rename " + f); }
    void resume(const std::string& f) { std::ifstream i(f, std::ios::binary); require(bool(i), "resume=1 but cannot open " + f); double hd[4]; i.read((char*)hd, 32); require(bool(i) && hd[1] == s.size() && hd[2] == w.size(), "averages in " + f + " are for another grid"); require(std::abs(hd[3] - D.time) < 1e-9, "averages in " + f + " are from another time than the checkpoint");
        n = hd[0]; i.read((char*)s.data(), s.size() * 8); i.read((char*)w.data(), w.size() * 8); require(bool(i), f + " is short"); }
    void write(const std::string& f) const { const auto& g = D.g; std::ofstream o(f + "_profiles.csv"), q(f + "_wall.csv"); o.precision(9); q.precision(9); o << "x,r,ux,rho,h,T,Gx,Gxux,Grux,Grur,Gtut,Grh,hh,mu,Gxh,Gr,K,uxux,urur,utut,uxur,TT,p,pux,pur,pdiv,phi,Gxuxux,rhorho,rhoh\n"; q << "x,h_wall,T_wall,tau_wall,h_bulk,T_bulk,mass_flux\n";
        for (int i = 0; i < mx; ++i) { double x = (i + 0.5) * g.dx, m = 0, e = 0, A = 0; for (int j = 0; j < g.nr; ++j) { const double* S = &s[(size_t(i) * g.nr + j) * NV]; double dA = g.c(j) * g.dr[j]; A += dA; m += S[4] / n * dA; e += S[12] / n * dA;
                if (overx || i % 4 == 0) { o << x << ',' << g.c(j); for (int v = 0; v < NV; ++v) o << ',' << S[v] / n; o << '\n'; } }
            q << x << ',' << w[i * 3] / n << ',' << w[i * 3 + 1] / n << ',' << w[i * 3 + 2] / n << ',' << e / m << ',' << (D.pr.constant ? e / m : D.pr.lookup(D.pr.T, e / m)) << ',' << m / A << '\n'; } } };
// Time record of every cross-section: one block of float32 per sample: t, then for each x plane 8 numbers (names in FILE.txt). series.py reads it.
static void series(const std::string& f, const Domain& D, double b, double Lx, bool fresh) {
    const auto& g = D.g; const int M = 8; std::vector<float> v(1 + size_t(g.nx) * M); v[0] = float(D.time);
    if (fresh) { std::ofstream t(f + ".txt"); t.precision(17); t << "nx " << g.nx << " lx " << Lx << " nr " << g.nr << " nt " << g.nt << " b " << b << "\nT_wall T_wall_rms tau_wall h_bulk mass_flux k_mean uxur_mean ux_center\n"; require(bool(t), "cannot write " + f + ".txt"); }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < g.nx; ++i) { double T = 0, TT = 0, tw = 0, m = 0, e = 0, A = 0, ke = 0, uv = 0, uc = 0;
        for (int k = 0; k < g.nt; ++k) { const size_t l = size_t(i + 1) * (g.nt + 2) + k + 1, c = D.id(i, g.nr - 1, k); const double hw = D.heated ? (D.pr.constant ? D.Kw[l] : D.pr.h_of_K(D.Kw[l])) : 0, x = D.pr.constant ? hw : D.pr.lookup(D.pr.T, hw);
            T += x; TT += x * x; tw += D.muw[l] * 0.5 * (D.ux[c] + D.ux[c + D.si]) / (1 - g.c(g.nr - 1)) / D.Re; uc += 0.5 * (D.ux[D.id(i, 0, k)] + D.ux[D.id(i, 0, k) + D.si]); }
        for (int j = 0; j < g.nr; ++j) { double u = 0, w = 0, z = 0, q = 0, p = 0, G = 0, H = 0; for (int k = 0; k < g.nt; ++k) { const size_t c = D.id(i, j, k); const double a = 0.5 * (D.ux[c] + D.ux[c + D.si]), r = 0.5 * (D.ur[c] + D.ur[c + D.sj]), t = 0.5 * (D.ut[c] + D.ut[c + 1]), gx = 0.5 * (D.Gx[c] + D.Gx[c + D.si]);
                u += a; w += r; z += t; q += a * a + r * r + t * t; p += a * r; G += gx; H += gx * D.h[c]; }
            const double n = g.nt, dA = g.c(j) * g.dr[j]; u /= n; w /= n; z /= n; A += dA; ke += 0.5 * (q / n - u * u - w * w - z * z) * dA; uv += (p / n - u * w) * dA; m += G / n * dA; e += H / n * dA; }
        const double n = g.nt; T /= n; float* o = &v[1 + size_t(i) * M]; const double y[M] = {T, std::sqrt(std::max(0.0, TT / n - T * T)), tw / n, e / m, m / A, ke / A, uv / A, uc / n}; for (int q = 0; q < M; ++q) o[q] = float(y[q]); }
    std::ofstream o(f, std::ios::binary | (fresh ? std::ios::trunc : std::ios::app)); o.write((const char*)v.data(), v.size() * 4); require(bool(o), "write failed: " + f); }
static double bessj(int m, double x) { return jn(m, x); }
static int stokes(Args& A) {   // decaying eigenmodes of the linear problem, azimuthal number m = 1: crosses the axis
    int nr = A.i("nr", 32), nt = A.i("nt", 32), steps = A.i("steps", 200); double Re = A.d("re", 10), T = A.d("t", 0.1), rimp = A.d("rimp", 0.15), eps = 1e-5; std::string c = A.s("case", "ux"); int m = A.i("m", 1); double b = A.d("b", 0); A.done();
    Props P; Domain D(Grid(4, nr, nt, 1.0, b), P, true, Re, 1, 0, 0, 0, rimp); D.force = false; const auto& g = D.g; double z = 0;   // z: first zero of J_m (ux) or J_{m+1} (stream function)
    { int o = c == "ux" ? m : m + 1; double a = o + 1; while (bessj(o, a) * bessj(o, a + 0.01) > 0) a += 0.01; double b = a + 0.01; for (int i = 0; i < 60; ++i) { double q = 0.5 * (a + b); (bessj(o, a) * bessj(o, q) <= 0 ? b : a) = q; } z = a; }
    auto psi = [&](double r, double th) { return (bessj(m, z * r) - bessj(m, z) * std::pow(r, m)) * std::cos(m * th); };
    auto ex = [&](int q, int j, int k) { double th = (k + 0.5) * g.dth, d = 1e-5; if (c == "ux") return q == 0 ? bessj(m, z * g.c(j)) * std::cos(m * th) : 0.0;
        if (q == 1) { double r = g.rf[j]; return j ? (psi(r, th + d) - psi(r, th - d)) / (2 * d * r) : 0; } if (q == 2) { double r = g.c(j), t0 = k * g.dth; return -(psi(r + d, t0) - psi(r - d, t0)) / (2 * d); } return 0.0; };
    for (int i = 0; i < 4; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t l = D.id(i, j, k); D.ux[l] = eps * ex(0, j, k); D.ur[l] = eps * ex(1, j, k); D.ut[l] = eps * ex(2, j, k); }
    D.start(); for (int n = 0; n < steps; ++n) for (int s = 0; s < 3; ++s) D.stage(s, T / steps, nullptr);
    double f = std::exp(-z * z * T / Re), e = 0, w = 0, mx = 0; for (int q = 0; q < 3; ++q) for (int j = q == 1; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t l = D.id(1, j, k); double v = (q == 0 ? D.ux : q == 1 ? D.ur : D.ut)[l] / eps, x = ex(q, j, k) * f, dV = g.c(j) * g.dr[j]; e += (v - x) * (v - x) * dV; w += x * x * dV; mx = std::max(mx, std::abs(v - x)); }
    std::printf("stokes %s m=%d nr=%d nt=%d: relative L2 error %.3e, max error %.3e, div %.1e\n", c.c_str(), m, nr, nt, std::sqrt(e / w), mx, D.divmax); return 0;
}
static int accel(Args& A) {   // smooth exact divergence-free flow that crosses the axis: acceleration by advection and viscosity against the exact one, ring by ring (must fall as the grid spacing squared, on the axis too)
    const double Re = A.d("re", 200), kk = A.d("k", 4), b = A.d("b", 2), Lx = 2; const int n0 = A.i("n", 16); A.done(); const double kx = 2 * M_PI / Lx; double old[3][4] = {};
    auto U = [&](int q, double x, double y, double z) { const double C = 1 + 0.5 * std::cos(kx * x); return q == 0 ? 1 + 0.5 * std::sin(kk * y + .3) * std::cos(kk * z + .7) : q == 1 ? 0.3 + std::sin(kk * y + .5) * std::cos(kk * z + .2) * C : -0.2 - std::cos(kk * y + .5) * std::sin(kk * z + .2) * C; };
    auto acc = [&](int q, double x, double y, double z) { const double d = 1e-3, u0 = U(q, x, y, z); double s = 0, X[3] = {x, y, z}; for (int m = 0; m < 3; ++m) { double v[4]; int o = 0; for (int w : {-2, -1, 1, 2}) { double Y[3] = {x, y, z}; Y[m] = X[m] + w * d; v[o++] = U(q, Y[0], Y[1], Y[2]); }
        s += -U(m, x, y, z) * (v[0] - 8 * v[1] + 8 * v[2] - v[3]) / (12 * d) + (-v[0] + 16 * v[1] - 30 * u0 + 16 * v[2] - v[3]) / (12 * d * d) / Re; } return s; };
    for (int l = 0; l < 3; ++l) { const int n = n0 << l; Props P; Domain D(Grid(n, n, 2 * n, Lx, b), P, true, Re, 1, 0, 0, 0, 0); const auto& g = D.g; auto& F = D;
        auto at = [&](int q, int i, int j, int k, auto fn) { const double x = (q == 0 ? i : i + 0.5) * g.dx, r = q == 1 ? g.rf[j] : g.c(j), th = (q == 2 ? k : k + 0.5) * g.dth, c = std::cos(th), s = std::sin(th), y = r * c, z = r * s; return q == 0 ? fn(0, x, y, z) : q == 1 ? c * fn(1, x, y, z) + s * fn(2, x, y, z) : -s * fn(1, x, y, z) + c * fn(2, x, y, z); };
        for (int i = 0; i <= n; ++i) for (int j = 0; j < n; ++j) for (int k = 0; k < 2 * n; ++k) { const size_t c = D.id(i, j, k); D.Gx[c] = at(0, i, j, k, U); D.Gr[c] = j ? at(1, i, j, k, U) : 0; D.Gt[c] = at(2, i, j, k, U); } D.velocities(); for (int i = 0; i < n; ++i) D.divergence_plane(i); D.wrap(D.div); D.halo(D.div, 0, false); D.rhs(D.L);
        const double ed[5] = {0, 0.1, 0.2, 0.4, 0.8}; std::printf("accel n=%d\n", n);
        for (int q = 0; q < 3; ++q) { std::printf("  %s rms error for r in 0-0.1, 0.1-0.2, 0.2-0.4, 0.4-0.8:", q == 0 ? "ux" : q == 1 ? "ur" : "ut"); for (int z = 0; z < 4; ++z) { double e = 0, w = 0; for (int i = 0; i < n; ++i) for (int j = q == 1; j < n; ++j) { const double r = q == 1 ? g.rf[j] : g.c(j); if (r < ed[z] || r >= ed[z + 1]) continue; for (int k = 0; k < 2 * n; ++k) { const double x = at(q, i, j, k, acc), v = F.b[q][D.id(i, j, k)] - x; e += v * v; w += x * x; } }
            e = std::sqrt(e / std::max(w, 1e-300)); std::printf("  %.2e", e); if (l) std::printf(" (%.1f)", old[q][z] / e); old[q][z] = e; } std::printf("\n"); } }
    return 0;
}
static int energy(Args& A) {   // inviscid, constant density, periodic, no forcing: the discrete kinetic energy may change only by the time scheme's error (falls as dt^3)
    int nr = A.i("nr", 24), nt = A.i("nt", 32), nx = A.i("nx", 24), steps = A.i("steps", 50); double T = A.d("t", 0.5), b = A.d("b", 2), rimp = A.d("rimp", 0.15), U0 = A.d("u0", 1), lx = A.d("lx", 2); std::string rs = A.s("restart", ""); A.done(); Props P;
    for (int m = 0; m < 4; ++m, steps *= 2) { Domain D(Grid(nx, nr, nt, lx, b), P, true, 1e14, 1, 0, 0, 0, rimp); D.force = false; const auto& g = D.g; unsigned sd = 7; auto rnd = [&] { sd = sd * 1664525u + 1013904223u; return sd / 4294967296.0 - 0.5; };
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t l = D.id(i, j, k); D.ux[l] = U0 + 0.5 * rnd(); D.ur[l] = j ? 0.5 * rnd() : 0; D.ut[l] = 0.5 * rnd(); }
        if (rs.empty()) D.start(); else { std::ifstream f(rs, std::ios::binary); require(bool(f), "cannot open " + rs); restore(f, D); } auto ke = [&] { double e = 0; for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t l = D.id(i, j, k); double V = g.c(j) * g.dr[j], Vr = j ? g.rf[j] * g.drc[j] : 0; e += 0.5 * (V * (D.ux[l] * D.ux[l] + D.ut[l] * D.ut[l]) + Vr * D.ur[l] * D.ur[l]); } return e; };
        for (int s = 0; s < 3; ++s) D.stage(s, 1e-12, nullptr); double e0 = ke(), cf = D.cfl(T / steps); for (int n = 0; n < steps; ++n) for (int s = 0; s < 3; ++s) D.stage(s, T / steps, nullptr);
        std::printf("energy nr=%d nt=%d nx=%d dt %.2e cfl %.2f: relative energy change %+.3e, rate %+.3e per unit volume, div %.1e\n", nr, nt, nx, T / steps, cf, ke() / e0 - 1, 2 * (ke() - e0) / (T * nx * nt), D.divmax); }
    return 0;
}
static volatile std::sig_atomic_t leave = 0;   // SIGTERM: finish the step, save the checkpoint, stop
static int run(Args& A, bool bench) {
    std::signal(SIGTERM, [](int) { leave = 1; });
    int nr = A.i("nr", 64), nt = A.i("nt", 128), nx = A.i("nx", bench ? 128 : 0), ng = A.i("ngen", bench ? 0 : 128), steps = A.i("steps", bench ? 10 : 100), every = A.i("log", 100), se = A.i("stat_every", 10), ck = A.i("ckpt", 5000); const bool has_lx = A.has("lx"), has_lgen = A.has("lgen"); double Lx = A.d("lx", nx ? nx * 80. / 1024 : 0), Lg = A.d("lgen", ng * 80. / 1024), b = A.d("b", 1.5), dtmax = A.d("dt", 4e-3), rimp = A.d("rimp", 0.15), noise = A.d("noise", 0.3), t0 = A.d("stat_from", 1e30);
    const int frames = A.i("frames", 0); const std::string fdir = A.s("frame_dir", "");   // every how many steps, and where; off by default
    require(A.has("table") || !A.has("qw"), "qw needs table=: without a property table the pipe is not heated (a table of constant properties is allowed)");
    const int rec = A.i("series", 0), keepck = A.i("keep", 0); bool newrec = !A.i("resume", 0); int nck = 0;   // series=N: time record every N steps; keep=M: every M-th checkpoint stays, with its time in the name
    const int passes = A.i("passes", 2); require(passes >= 1, "passes must be at least 1");   // expansion and projection, repeated within each sub-step
    double R = A.d("radius", 1e-3), Re = A.d("re", 2617), Tin = A.d("tin", 301.15), qw = A.d("qw", 30870), grav = A.d("g", -9.81); std::string tab = A.s("table", ""), out = A.s("out", "run"), rs = A.s("restart", ""); bool lam = A.i("laminar", 0); std::string adv = A.s("adv", "koren"); const double guard = A.d("guard", 0.05); require(adv == "koren" || adv == "central" || adv == "mp5" || adv == "guarded", "adv must be koren, central, mp5 or guarded"); std::string dr = A.s("drho", "rate"); require(dr == "step" || dr == "rate", "drho must be step or rate"); const bool resume = A.i("resume", 0); const double clipmax = A.d("clipmax", 0.02), target = A.d("cfl", 0), tend = A.d("t_end", 0); A.done(); require(!resume || !rs.empty(), "resume=1 needs restart=");
    Props one, P; if (!tab.empty()) P.load(tab, Tin); double U = tab.empty() ? 1 : Re * P.mu0 / (P.rho0 * R), Pr = tab.empty() ? 1 : P.mu0 * P.cp0 / P.k0, gx = tab.empty() ? 0 : grav * R / (U * U), Q = tab.empty() ? 0 : qw / (P.rho0 * U * P.H);
    std::printf("Re %.1f (radius), U %.5f m/s, G %.2f kg/m2s, Pr %.3f, g* %.5f, q* %.3e; pipe %dx%dx%d, generator %d\n", Re, U, P.rho0 * U, Pr, gx, Q, nx, nr, nt, ng);
    if (nx) std::printf("heated pipe: length %g radii (%g D), cells %.4f long; ", Lx, Lx / 2, Lx / nx); if (ng) std::printf("generator: length %g radii, cells %.4f long; ", Lg, Lg / ng); std::printf("wall clustering b %g\n", b);
    if (!rs.empty()) { std::ifstream f(rs + ".geo"); double L[3]; const bool known = bool(f >> L[0] >> L[1] >> L[2]), given = (!nx || has_lx) && (!ng || has_lgen);   // a field read onto a pipe of another length would be stretched
        require(known || given, "no file " + rs + ".geo: give lx= and lgen= of the restart field, so that it is not stretched");
        auto same = [](double a, double b) { return std::abs(a - b) < 1e-9 * (1 + std::abs(b)); }; if (known) { require(!ng || same(L[0], Lg), "the restart generator is " + std::to_string(L[0]) + " radii long, lgen is " + std::to_string(Lg)); require(!nx || L[1] == 0 || same(L[1], Lx), "the restart pipe is " + std::to_string(L[1]) + " radii long, lx is " + std::to_string(Lx)); require(same(L[2], b), "the restart field has b = " + std::to_string(L[2])); } }
    const double Lw = ng ? Lg : Lx; std::vector<Domain> gen, main; gen.reserve(1); main.reserve(1); if (ng) gen.emplace_back(Grid(ng, nr, nt, Lg, b), one, true, Re, 1, 0, 0, 0, rimp); if (nx) main.emplace_back(Grid(nx, nr, nt, Lx, b), P, false, Re, Pr, gx, Q, 0, rimp);
    for (auto& D : main) { D.koren = adv != "central"; D.mp5 = adv == "mp5"; if (adv == "guarded") D.guard = guard; D.rate = dr == "rate"; D.passes = passes; } for (auto* V : {&gen, &main}) for (auto& D : *V) { const auto& g = D.g; unsigned sd = 12345; auto rnd = [&] { sd = sd * 1664525u + 1013904223u; return sd / 4294967296.0 - 0.5; };
        for (int i = 0; i <= g.nx; ++i) for (int j = 0; j < nr; ++j) { double r = g.c(j), base = lam ? D.inlet(j) : 1.25 * std::pow(1 - r, 1. / 7) , x = i * g.dx, y = 1 - r; for (int k = 0; k < nt; ++k) { size_t c = D.id(i, j, k); double th = k * g.dth, e = lam ? 0 : noise * y * std::exp(-4 * y) * 4;
                D.ux[c] = base + e * rnd();   // plus counter-rotating rolls from psi = A r^2 (1-r^2)^2 cos(m theta), bent in x so that they break down
                double A = lam ? 0 : noise, rf = g.rf[j], tc = (k + 0.5) * g.dth, bend = 0.5 * std::sin(2 * M_PI * 2 * x / Lw), f = rf * rf * std::pow(1 - rf * rf, 2), df = 2 * r * std::pow(1 - r * r, 2) - 4 * r * r * r * (1 - r * r);
                D.ur[c] = j ? -A * 4 * f / rf * std::sin(4 * (tc + bend)) + 0.3 * e * rnd() : 0; D.ut[c] = -A * df * std::cos(4 * (th + bend)) + 0.3 * e * rnd(); } }
        D.start(); }
    if (!rs.empty()) { std::ifstream f(rs, std::ios::binary); require(bool(f), "cannot open " + rs); for (auto& D : gen) restore(f, D); if (f.peek() != EOF) { for (auto& D : main) restore(f, D); } else if (nx && ng && main[0].g.dx == gen[0].g.dx) { auto& D = main[0]; auto& E = gen[0];   // heated pipe started from copies of the generator field
            for (int i = 0; i <= nx; ++i) for (auto pq : {std::pair(&D.Gx, &E.ux), std::pair(&D.Gr, &E.ur), std::pair(&D.Gt, &E.ut)}) std::copy(&(*pq.second)[E.id(i % ng, -1, -1)], &(*pq.second)[E.id(i % ng, -1, -1)] + D.si, &(*pq.first)[D.id(i, -1, -1)]); std::fill(D.h.begin(), D.h.end(), 0.0); D.time = E.time; D.properties(); D.velocities(); } }
    std::vector<Stats> sg, sm; if (ng) sg.emplace_back(gen[0], true); if (nx) sm.emplace_back(main[0], false); for (auto* v : {&gen, &main}) for (auto& D : *v) D.pm.resize(D.p.size()); if (resume) { for (auto& S : sg) S.resume(rs + ".gen"); for (auto& S : sm) S.resume(rs + ".pipe"); std::printf("averages continued: %.0f samples\n", sm.empty() ? sg[0].n : sm[0].n); } double tp = 0, tn = 0, w0 = omp_get_wtime(); std::ofstream hist(out + "_history.csv"); hist << "t,dpdx,tau_gen,T_wall_max,x_max\n";
    if (!bench) { std::ofstream o(out + "_settings.txt", std::ios::app); o.precision(17); o << "build " << BUILD << " threads " << omp_get_max_threads() << " start t " << (ng ? gen[0].time : main[0].time); for (auto& p : A.m) o << " " << p.first << "=" << p.second; o << "\n"; require(bool(o), "cannot write " + out + "_settings.txt"); }   // one line per start: what this run was
    double dt = dtmax, since = 0;
    for (int n = 1; n <= steps; ++n) {
        if (target > 0 && (n == 1 || n % 5 == 0)) { double c = 1e-30, d = 1e-30; for (auto* V : {&gen, &main}) for (auto& D : *V) { c = std::max(c, D.cfl(1)); d = std::max(d, D.diffusion_rate()); }
            dt = std::min({dtmax, target / c, 2.0 / d, n == 1 ? dtmax : 1.05 * dt}); }   // grows by at most 5% at a time
        const double now = ng ? gen[0].time : main[0].time; double ds = dt; if (tend > 0 && now + dt > tend - 1e-6 * dt) ds = tend - now; if (tend > 0 && ds < 1e-9) { std::printf("t_end already reached\n"); break; }
        const bool end = n == steps || (tend > 0 && ds != dt);
        for (auto& D : main) D.watch = n % every == 0 || end;
        for (int s = 0; s < 3; ++s) { for (auto& D : gen) D.stage(s, ds, nullptr); for (auto& D : main) D.stage(s, ds, ng ? &gen[0] : nullptr); }
        double t = ng ? gen[0].time : main[0].time; if (ng) { tp += gen[0].dpdx; tn += 1; }
        since += ds; if (t > t0 && n % se == 0) { const double wt = target > 0 ? since / (se * dtmax) : 1; for (auto& S : sg) S.add(wt); for (auto& S : sm) S.add(wt); } if (n % se == 0) since = 0;
        if (nx && main[0].hclip > clipmax) { std::printf("stopped at n %d, t %.3f: enthalpy left the property table by %.3f (limit clipmax=%.3f); the last checkpoint is kept\n", n, t, main[0].hclip, clipmax); return 2; }
        if (frames && nx && n % frames == 0) { char s[16]; std::snprintf(s, sizeof s, "%06d", n / frames); frame((fdir.empty() ? out + ".frame" : fdir + "/f") + s, main[0], b, Lx); }
        if (rec && nx && n % rec == 0) { series(out + "_series.bin", main[0], b, Lx, newrec); newrec = false; }
        const bool last = end || leave; if (n % every == 0 || last) { double Tm = 0, xm = 0; if (nx) { auto& D = main[0]; for (int i = 0; i < nx; ++i) { double a = 0; for (int k = 0; k < nt; ++k) { double hw = D.Kw[size_t(i + 1) * (nt + 2) + k + 1]; a += P.constant ? hw : P.lookup(P.T, P.h_of_K(hw)); } a /= nt; if (a > Tm) { Tm = a; xm = (i + 0.5) * D.g.dx; } } }
            double cf = 0, dv = 0, vv = 0; if (ng) { auto& D = gen[0]; for (int i = 0; i < ng; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { double v = D.ur[D.id(i, j, k)]; vv += v * v * D.g.c(j) * D.g.dr[j]; } vv = std::sqrt(2 * vv / (double(ng) * nt)); } for (auto* V : {&gen, &main}) for (auto& D : *V) { cf = std::max(cf, D.cfl(ds)); dv = std::max(dv, D.divmax); }
            double hmin = 0, hmax = 0, out0 = 0, vol = 0; if (nx) { auto& D = main[0]; for (int i = 0; i < nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { double x = D.h[D.id(i, j, k)], V = D.g.c(j) * D.g.dr[j]; hmin = std::min(hmin, x); hmax = std::max(hmax, x); vol += V; if (x < -0.01) out0 += V; } }
            std::printf("n %d t %.3f dt %.2e cfl %.3f div %.1e f_gen %.5f (tau %.5f) ur_rms %.4f Tw_max %.2f at z/D %.1f clip %.1e  h %.3f..%.3f cold %.1e  lost: heat %+.3f%% mass %+.1e  passes %d  %.3f s/step\n", n, t, ds, cf, dv, tn ? 4 * tp / tn : 0, ng ? 8 * gen[0].wall_shear() : 0, vv, Tm, xm / 2, nx ? main[0].hclip : 0, hmin, hmax, nx ? out0 / vol : 0, nx ? -100 * main[0].bal.energy : 0, nx ? -main[0].bal.mass : 0, nx ? main[0].most_passes : 0, (omp_get_wtime() - w0) / n); std::fflush(stdout); for (auto& D : main) D.most_passes = 0;
            hist << t << ',' << (tn ? tp / tn : 0) << ',' << (ng ? gen[0].wall_shear() : 0) << ',' << Tm << ',' << xm << std::endl; tp = tn = 0; require(std::isfinite(cf) && cf < 3, "diverged"); for (auto& S : sg) if (S.n) S.write(out + "_gen"); for (auto& S : sm) if (S.n) S.write(out + "_pipe"); }
        if (ck && (n % ck == 0 || last) && !bench) { bool f = true; for (auto* V : {&gen, &main}) for (auto& D : *V) { save(out + ".ckpt.tmp", D, f); f = false; } }
        if (ck && (n % ck == 0 || last) && !bench) { require(!std::rename((out + ".ckpt.tmp").c_str(), (out + ".ckpt").c_str()), "cannot rename the checkpoint"); if (keepck && nck++ % keepck == 0) { char s[32]; std::snprintf(s, sizeof s, ".t%.3f.ckpt", t); std::remove((out + s).c_str()); require(!::link((out + ".ckpt").c_str(), (out + s).c_str()), "cannot keep the checkpoint"); } { std::ofstream o(out + ".ckpt.geo"); o.precision(17); o << (ng ? Lg : 0) << " " << (nx ? Lx : 0) << " " << b << "\n"; } for (auto& S : sg) S.keep(out + ".ckpt.gen"); for (auto& S : sm) S.keep(out + ".ckpt.pipe"); }
        if (end) break;
        if (leave) { std::printf("stopped on request at n %d, t %.3f; checkpoint saved\n", n, t); break; }
    }
    if (bench) { auto& D = nx ? main[0] : gen[0]; double a = 0, c = 0, e = 0; for (int i = 0; i < D.g.nx; ++i) for (int j = 0; j < nr; ++j) for (int k = 0; k < nt; ++k) { size_t l = D.id(i, j, k); a += D.ux[l] * D.ux[l]; c += D.ur[l] * D.ur[l] + D.ut[l] * D.ut[l]; e += D.h[l]; } std::printf("bench checksum: ux2 %.15e  urt2 %.15e  h %.15e\n", a, c, e); }
    return 0;
}
int main(int n, char** v) { try { Args A(n, v); std::string m = A.s("mode", "run"); if (m == "stokes") return stokes(A); if (m == "energy") return energy(A); if (m == "accel") return accel(A); require(m == "run" || m == "bench", "mode must be run, bench, stokes, energy or accel"); return run(A, m == "bench"); } catch (const std::exception& e) { std::fprintf(stderr, "pipe3d: %s\n", e.what()); return 1; } }
