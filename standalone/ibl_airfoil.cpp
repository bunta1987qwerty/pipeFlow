// ibl_airfoil.cpp -- AE 550 final project: integral boundary-layer code for airfoils, complete in one file.
//
// The assignment (course methods):
//   Laminar:      Thwaites (laminar separation at lambda = -0.09)
//   Transition:   Cebeci-Smith, or Abu-Ghannam & Shaw (bonus); forced trip at x/c;
//                 after laminar separation the layer is turbulent from the separation point
//   Turbulent:    Head entrainment + Ludwieg-Tillmann skin friction, RK4; separation at H12 = 2
//   Drag:         Squire-Young from the two trailing-edge (or H12 = 2) states
// What was missing (Sec. "Beyond the course methods"):
//   --restart mayle|horton   gives the laminar separation bubble a length (Mayle), or also a momentum-thickness rise (Horton)
//   --shape SHAPE.csv        calculates the outer flow too, and lets the boundary layer act on it: the idea of XFOIL (M. Drela, 1989),
//                            which the course calculation lacks. Written anew from published equations (see that section); XFOIL's source is not used.
//
// Build:  g++ -std=c++17 -O2 -o ibl_airfoil ibl_airfoil.cpp
// Usage:  ibl_airfoil UPPER.csv LOWER.csv RE_CHORD [--trip X_OVER_C] [--transition cs|ags] [--tu PERCENT]
//                     [--restart separation|mayle|horton] [--out PREFIX]
//         ibl_airfoil --shape SHAPE.csv RE_CHORD --alpha DEGREES | --cl CL [--panels PER_SIDE] [--interaction on|off] [the options above]
//         ibl_airfoil --check        compares the parts with exact solutions
//   Each edge CSV has a header line, then columns x/c, s/c (from the stagnation point), Ue/Uinf.
//   For a symmetric section at zero incidence, give the same file twice.
//   SHAPE.csv: a header line, then x/c, y/c from the upper trailing edge over the nose to the lower trailing edge.
//   Writes PREFIX_upper.csv and PREFIX_lower.csv (all stations; with --shape also PREFIX_wake.csv and PREFIX_cp.csv) and prints events and the drag.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

const double NaN = std::numeric_limits<double>::quiet_NaN();

struct Edge { double x, s, u; };                 // x/c, s/c, Ue/Uinf
struct Station {                                 // one boundary-layer station
    Edge e; double theta, lambda, h12, cf; bool turbulent;
};

// ---------------------------------------------------------------- input and surface refinement
std::vector<Edge> read_edge(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line; std::getline(in, line);    // header
    std::vector<Edge> e;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line); Edge p{};
        if (!(row >> p.x >> p.s >> p.u)) throw std::runtime_error("bad row in " + path);
        if (!std::isfinite(p.x) || !std::isfinite(p.s) || !std::isfinite(p.u) || p.u < 0 || (e.size() > 1 && e.back().u == 0))
            throw std::runtime_error("values must be finite, and Ue > 0 except at a front or rear stagnation point, in " + path);
        if (!e.empty() && p.s <= e.back().s) throw std::runtime_error("s/c must increase in " + path);
        e.push_back(p);
    }
    if (e.size() < 3 || e.front().s != 0) throw std::runtime_error("edge data must start at s=0 with >= 3 rows");
    return e;
}

// Monotone piecewise-cubic Hermite interpolation of Ue(s) to a maximum step ds_max.
std::vector<Edge> refine(const std::vector<Edge>& in, double ds_max) {
    const std::size_t n = in.size();
    std::vector<double> slope(n - 1), m(n);
    for (std::size_t i = 0; i + 1 < n; ++i) slope[i] = (in[i+1].u - in[i].u) / (in[i+1].s - in[i].s);
    m.front() = slope.front(); m.back() = slope.back();
    for (std::size_t i = 1; i + 1 < n; ++i) {
        if (slope[i-1] * slope[i] <= 0) { m[i] = 0; continue; }
        double h0 = in[i].s - in[i-1].s, h1 = in[i+1].s - in[i].s;
        double w1 = 2*h1 + h0, w2 = h1 + 2*h0;
        m[i] = (w1 + w2) / (w1/slope[i-1] + w2/slope[i]);
    }
    std::vector<Edge> out{in.front()};
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const Edge &a = in[i], &b = in[i+1];
        double ds = b.s - a.s; int k = static_cast<int>(std::ceil(ds / ds_max));
        for (int j = 1; j <= k; ++j) {
            double t = double(j)/k, t2 = t*t, t3 = t2*t;
            double u = (2*t3 - 3*t2 + 1)*a.u + (t3 - 2*t2 + t)*ds*m[i] + (-2*t3 + 3*t2)*b.u + (t3 - t2)*ds*m[i+1];
            out.push_back({a.x + t*(b.x - a.x), a.s + t*ds, std::max(0.0, u)});
        }
    }
    return out;
}

// ---------------------------------------------------------------- transition criteria
// Cebeci-Smith: Re_theta >= 1.174 (1 + 22400/Re_s) Re_s^0.46. Returns Re_theta minus the threshold.
double cebeci_smith(const Station& p, double re) {
    double re_s = re*p.e.u*p.e.s, re_t = re*p.e.u*p.theta;
    return re_t - 1.174*(1 + 22400/re_s)*std::pow(re_s, 0.46);
}
// Abu-Ghannam & Shaw (1980), eqs. 11-13, local lambda limited to the data range |lambda| <= 0.1.
double ags_threshold(double lambda, double tu) {
    double l = std::clamp(lambda, -0.1, 0.1);
    double F = l < 0 ? 6.91 + 12.75*l + 63.64*l*l : 6.91 + 2.48*l - 12.27*l*l;
    return 163 + std::exp(F - F*tu/6.91);
}
double abu_ghannam_shaw(const Station& p, double re, double tu) {
    return re*p.e.u*p.theta - ags_threshold(p.lambda, tu);
}

Station lerp(const Station& a, const Station& b, double t) {
    auto L = [t](double p, double q) { return p + t*(q - p); };
    return {{L(a.e.x, b.e.x), L(a.e.s, b.e.s), L(a.e.u, b.e.u)}, L(a.theta, b.theta), L(a.lambda, b.lambda),
            L(a.h12, b.h12), L(a.cf, b.cf), false};
}

// ---------------------------------------------------------------- laminar layer: Thwaites
// theta^2 = 0.45 nu / Ue^6 * integral(Ue^5 ds), integrated exactly for Ue linear between stations.
// Marches until natural transition (criterion >= 0), the trip, laminar separation, or the end of data.
std::vector<Station> thwaites(const std::vector<Edge>& e, double re,
                              const std::function<double(const Station&)>& criterion,
                              std::optional<double> trip_s) {
    std::vector<Station> out;
    double integral = 0;
    for (std::size_t i = 1; i < e.size(); ++i) {
        const Edge &a = e[i-1], &b = e[i];
        if (b.u <= 0) break;
        double ds = b.s - a.s, seg = 0;
        for (int p = 0; p <= 5; ++p) seg += std::pow(a.u, p) * std::pow(b.u, 5 - p);
        integral += ds*seg/6;
        double theta2 = 0.45*integral / (re*std::pow(b.u, 6));
        double dudx;
        if (i + 1 < e.size() && e[i+1].u > 0) {            // three-point derivative, nonuniform spacing
            double l = b.s - a.s, r = e[i+1].s - b.s;
            dudx = (r/(l + r))*(b.u - a.u)/l + (l/(l + r))*(e[i+1].u - b.u)/r;
        } else dudx = (b.u - a.u)/ds;
        double lambda = re*theta2*dudx;
        auto attached = [&](const Edge& p, double th, double la) {              // Thwaites' H12 and shear correlations
            double h = la < 0 ? 2.088 + 0.0731/(la + 0.14) : 2.61 - 3.75*la + 5.24*la*la;
            double l = la < 0 ? 0.22 + 1.402*la + 0.018*la/(la + 0.107) : 0.22 + 1.57*la - 1.8*la*la;
            return Station{p, th, la, h, 2*l/(re*p.u*th), false};
        };
        double theta = std::sqrt(theta2);
        if (lambda <= -0.09) {                              // laminar separation: interpolate to lambda = -0.09
            Station sep{b, theta, lambda, NaN, NaN, false};
            if (!out.empty()) {
                const Station& q = out.back();
                double f = (-0.09 - q.lambda)/(lambda - q.lambda);
                sep = {{q.e.x + f*(b.x - q.e.x), q.e.s + f*(b.s - q.e.s), q.e.u + f*(b.u - q.e.u)}, q.theta + f*(theta - q.theta), -0.09, NaN, NaN, false};
                Station last = attached(sep.e, sep.theta, -0.09);               // does transition or the trip come first in this last step?
                if (criterion(last) >= 0 || (trip_s && *trip_s <= sep.e.s)) sep = last;
            }
            out.push_back(sep);
            break;
        }
        out.push_back(attached(b, theta, lambda));
        if (criterion(out.back()) >= 0 || (trip_s && b.s >= *trip_s)) break;
    }
    return out;
}

// ---------------------------------------------------------------- turbulent layer: Head + Ludwieg-Tillmann
// d(theta)/ds = cf/2 - (H+2) theta/Ue dUe/ds ;  d(Ue theta H1)/ds = 0.0306 Ue (H1-3)^-0.6169
// H1 = 3.0445 + 0.8702 (H-1.1)^-1.2721 ;  cf = 0.246 10^(-0.678 H) Re_theta^-0.268
double H1_of_H(double h) { return 3.0445 + 0.8702/std::pow(h - 1.1, 1.2721); }
double H_of_H1(double h1) { return 1.1 + std::pow(0.8702/(h1 - 3.0445), 1/1.2721); }
double ludwieg_tillmann(double h, double re_theta) { return 0.246*std::pow(10.0, -0.678*h)*std::pow(re_theta, -0.268); }
double entrainment(double h1) { return 0.0306/std::pow(h1 - 3, 0.6169); }

std::vector<Station> head(const std::vector<Edge>& e, double re, double theta0, double h0 = 1.4, double h_sep = 2.0) {
    struct S { double theta, w; };                     // w = Ue theta H1
    auto observe = [re](const Edge& p, S s) {
        double h = H_of_H1(s.w/(p.u*s.theta));
        double cf = ludwieg_tillmann(h, re*p.u*s.theta);
        return Station{p, s.theta, NaN, h, cf, true};
    };
    auto rhs = [&](const Edge& p, S s, double dudx) {
        Station o = observe(p, s);
        double h1 = s.w/(p.u*s.theta);
        return S{o.cf/2 - (o.h12 + 2)*s.theta*dudx/p.u, p.u*entrainment(h1)};
    };
    S s{theta0, e.front().u*theta0*H1_of_H(h0)};
    std::vector<Station> out{observe(e.front(), s)};
    for (std::size_t i = 1; i < e.size(); ++i) {
        const Edge &a = e[i-1], &b = e[i];
        if (b.u == 0) break;
        double ds = b.s - a.s, dudx = (b.u - a.u)/ds;
        Edge mid{(a.x + b.x)/2, (a.s + b.s)/2, (a.u + b.u)/2};
        S k1 = rhs(a, s, dudx);
        S k2 = rhs(mid, {s.theta + ds/2*k1.theta, s.w + ds/2*k1.w}, dudx);
        S k3 = rhs(mid, {s.theta + ds/2*k2.theta, s.w + ds/2*k2.w}, dudx);
        S k4 = rhs(b, {s.theta + ds*k3.theta, s.w + ds*k3.w}, dudx);
        s.theta += ds*(k1.theta + 2*k2.theta + 2*k3.theta + k4.theta)/6;
        s.w += ds*(k1.w + 2*k2.w + 2*k3.w + k4.w)/6;
        Station next = observe(b, s);
        if (next.h12 >= h_sep) {                        // turbulent separation: interpolate to H12 = 2
            const Station& q = out.back();
            double f = (h_sep - q.h12)/(next.h12 - q.h12);
            Station sep = lerp(q, next, f); sep.h12 = h_sep; sep.lambda = NaN; sep.turbulent = true;
            out.push_back(sep);
            break;
        }
        out.push_back(next);
    }
    return out;
}

// Edge stations downstream of surface position s0, starting with an interpolated point at s0.
std::vector<Edge> downstream_from(const std::vector<Edge>& e, double s0, const Edge* exact = nullptr) {
    auto it = std::lower_bound(e.begin(), e.end(), s0, [](const Edge& p, double s) { return p.s < s; });
    if (it == e.end()) throw std::runtime_error("restart beyond edge data");
    std::vector<Edge> out;
    if (it->s > s0) {
        if (exact) out.push_back(*exact);
        else { const Edge& a = *(it - 1); double f = (s0 - a.s)/(it->s - a.s);
               out.push_back({a.x + f*(it->x - a.x), s0, a.u + f*(it->u - a.u)}); }
    }
    out.insert(out.end(), it, e.end());
    return out;
}

// ---------------------------------------------------------------- laminar separation bubble (beyond the course)
// Mayle (1991), short bubble: transition begins at s_sep + 300 Re_theta^0.7 nu/Ue and is complete at s_sep + 700 Re_theta^0.7 nu/Ue.
double mayle(const Station& sep, double re, double factor) {
    double re_theta = re*sep.e.u*sep.theta;
    return sep.e.s + factor*std::pow(re_theta, 0.7)/(re*sep.e.u);
}
// Horton-type reattachment: first s behind the transition onset where s - s_onset = 85.23 theta_sep (1-g)/(g^4-0.497),
// g = Ue/Ue_sep. Coenen's Eq. 2.30 prints 4g for g^4; the growth of theta below (Eq. 2.31) and (theta/Ue) dUe/ds = -0.0059 at
// reattachment give 85.23 and 0.497 only with g^4.
// The momentum thickness grows across the turbulent part of the bubble. Returns {s, theta}.
std::pair<double, double> horton(const std::vector<Edge>& e, const Station& sep, double s_onset) {
    // Ue is linear between stations; each interval is searched in 20 steps, within the range 0.497 < g^4 < 1 of the relation.
    for (std::size_t i = 1; i < e.size(); ++i) {
        const Edge &a = e[i-1], &b = e[i];
        if (b.s <= s_onset) continue;
        auto g_at = [&](double s) { return (a.u + (b.u - a.u)*(s - a.s)/(b.s - a.s))/sep.e.u; };
        auto valid = [&](double s) { double g = g_at(s); return g < 1 && g*g*g*g > 0.497; };
        auto residual = [&](double s) { double g = g_at(s); return s - s_onset - 85.23*sep.theta*(1 - g)/(g*g*g*g - 0.497); };
        double s0 = std::max(a.s, s_onset), step = (b.s - s0)/20;
        for (int j = 0; j < 20; ++j) {
            double lo = s0 + j*step, hi = lo + step;
            if (!valid(lo) || !valid(hi) || residual(lo) > 0 || residual(hi) < 0) continue;
            for (int k = 0; k < 60; ++k) { double mid = (lo + hi)/2; (residual(mid) < 0 ? lo : hi) = mid; }
            double s = (lo + hi)/2, g = g_at(s);
            return {s, sep.theta*(1 + 0.0058*(s - s_onset)/sep.theta*(1 + g + g*g + g*g*g))/(g*g*g)};
        }
    }
    throw std::runtime_error("Horton relation: no reattachment found");
}

// ---------------------------------------------------------------- delta, delta3 and H32 from a profile matched to theta and H12
// Laminar: Pohlhausen's quartic, parameter found from H12. Turbulent: power law u = y^(1/n), n = 2/(H12-1).
struct Thickness { double delta99, delta3, h32; };
Thickness thickness(const Station& p) {
    if (!std::isfinite(p.h12)) return {NaN, NaN, NaN};
    if (p.turbulent) {
        double a = (p.h12 - 1)/2, i2 = 1/(1 + a) - 1/(1 + 2*a), i3 = 1/(1 + a) - 1/(1 + 3*a), delta = p.theta/i2;
        return {delta*std::pow(0.99, 1/a), delta*i3, i3/i2};
    }
    auto u = [](double y, double L) { return 2*y - 2*y*y*y + y*y*y*y + L/6*y*(1 - y)*(1 - y)*(1 - y); };
    double d1, d2, d3;
    auto integrate = [&](double L) {                                                     // Simpson's rule
        const int n = 120; d1 = d2 = d3 = 0;
        for (int i = 0; i <= n; ++i) {
            double q = u(double(i)/n, L), w = (i == 0 || i == n ? 1 : i % 2 ? 4 : 2)/(3.0*n);
            d1 += w*(1 - q); d2 += w*q*(1 - q); d3 += w*q*(1 - q*q);
        }
        return d1/d2;
    };
    if (p.h12 > integrate(-12) || p.h12 < integrate(12)) return {NaN, NaN, NaN};          // no attached quartic has this H12
    double lo = -12, hi = 12, a = 0, b = 1;
    for (int k = 0; k < 48; ++k) { double mid = (lo + hi)/2; (integrate(mid) > p.h12 ? lo : hi) = mid; }
    double L = (lo + hi)/2; integrate(L);
    for (int k = 0; k < 48; ++k) { double mid = (a + b)/2; (u(mid, L) < 0.99 ? a : b) = mid; }
    return {p.theta/d2*(a + b)/2, p.theta/d2*d3, d3/d2};
}

// ---------------------------------------------------------------- one surface
struct Options { std::optional<double> trip; bool ags = false; double tu = NaN; std::string restart = "separation", interaction = "on"; };
struct Surface { std::vector<Station> st; std::string events; };
// Laminar layer up to the start of the turbulent one, and that start: position s and momentum thickness (s is NaN if the layer stays laminar).
struct Front { std::vector<Station> lam; std::string events; double s = NaN, theta = NaN; std::optional<Edge> exact; };

Front laminar_part(const std::vector<Edge>& e, double re, const Options& opt) {
    const std::optional<double> trip_x = opt.trip; const bool ags = opt.ags; const double tu = opt.tu; const std::string& restart = opt.restart;
    auto criterion = [&](const Station& p) {
        if (!std::isfinite(p.h12) || p.e.s <= 0) return -1.0;
        return ags ? abu_ghannam_shaw(p, re, tu) : cebeci_smith(p, re);
    };
    // Trip position in s, from x/c on the surface downstream of the leading edge (smallest x).
    auto nose = std::min_element(e.begin(), e.end(), [](const Edge& a, const Edge& b) { return a.x < b.x; });
    std::optional<double> trip_s;
    if (trip_x) {
        auto p = std::find_if(nose, e.end(), [&](const Edge& q) { return q.x >= *trip_x; });
        if (p == e.end()) throw std::runtime_error("trip outside the surface");
        if (p == nose || p->x == *trip_x) trip_s = p->s;
        else { const Edge& a = *(p - 1); trip_s = a.s + (*trip_x - a.x)*(p->s - a.s)/(p->x - a.x); }
    }
    auto lam = thwaites(e, re, criterion, trip_s);
    if (lam.empty()) throw std::runtime_error("no laminar station could be computed");
    char buf[256];
    Front out;
    // Natural transition: first crossing of the criterion, located by bisection between stations.
    std::optional<Station> onset; std::string kind;
    for (std::size_t i = 0; i < lam.size(); ++i) {
        if (!std::isfinite(lam[i].h12)) break;
        if (criterion(lam[i]) < 0) continue;
        if (i == 0) { onset = lam[i]; kind = ags ? "abu_ghannam_shaw" : "cebeci_smith"; break; }
        double lo = 0, hi = 1;
        for (int k = 0; k < 60; ++k) { double mid = (lo + hi)/2;
            (criterion(lerp(lam[i-1], lam[i], mid)) >= 0 ? hi : lo) = mid; }
        onset = lerp(lam[i-1], lam[i], ags ? hi : (lo + hi)/2);
        kind = ags ? "abu_ghannam_shaw" : "cebeci_smith";
        break;
    }
    // Forced trip, if it comes first.
    if (trip_x) {
        auto ln = std::min_element(lam.begin(), lam.end(), [](const Station& a, const Station& b) { return a.e.x < b.e.x; });
        auto t = std::find_if(ln, lam.end(), [&](const Station& p) { return p.e.x >= *trip_x && std::isfinite(p.h12); });
        if (t != lam.end()) {
            Station ev = *t;
            if (t->e.x > *trip_x && t != ln) ev = lerp(*(t - 1), *t, (*trip_x - (t-1)->e.x)/(t->e.x - (t-1)->e.x));
            if (!onset || ev.e.s < onset->e.s) { onset = ev; kind = "forced_trip"; }
        }
    }
    if (onset) {
        while (!lam.empty() && lam.back().e.s >= onset->e.s) lam.pop_back();
        lam.push_back(*onset);
        out.s = onset->e.s; out.theta = onset->theta; out.exact = onset->e;
        std::snprintf(buf, sizeof buf, "transition=%s x_over_c=%.6g", kind.c_str(), onset->e.x);
        out.events = buf;
        if (kind == "abu_ghannam_shaw") {                   // end of transition, their eq. 17 with its limit for low Tu; reported only
            double rs = re*onset->e.u*onset->e.s, rend = rs + 16.8*std::pow(rs, 0.8);
            if (tu <= 0.15) rend = std::max(rs, std::min(rend, 3.9e6));
            std::snprintf(buf, sizeof buf, " (estimated end of transition s_over_c=%.4g)", rend/(re*onset->e.u)); out.events += buf;
        }
    } else if (!lam.empty() && !std::isfinite(lam.back().h12)) {
        // Laminar separation first: the separated shear layer turns turbulent and reattaches. Course treatment: at once.
        const Station& sep = lam.back();
        double s0 = sep.e.s, theta0 = sep.theta;
        if (restart == "mayle") s0 = mayle(sep, re, 700);
        if (restart == "horton") std::tie(s0, theta0) = horton(e, sep, mayle(sep, re, 300));
        if (restart != "separation" && trip_s && *trip_s > sep.e.s && *trip_s < s0) throw std::runtime_error("trip inside the separation bubble");
        out.s = s0; out.theta = theta0;
        std::snprintf(buf, sizeof buf, "laminar_separation x_over_c=%.6g (turbulent from x_over_c=%.6g, theta_over_c=%.6g)", sep.e.x, downstream_from(e, s0).front().x, theta0);
        out.events = buf;
    } else out.events = "laminar to the end of the data";
    out.lam = lam;
    return out;
}

Surface march(const std::vector<Edge>& e, double re, const Options& opt) {
    Front f = laminar_part(e, re, opt); char buf[128];
    std::vector<Station> turb;
    if (std::isfinite(f.s)) turb = head(downstream_from(e, f.s, f.exact ? &*f.exact : nullptr), re, f.theta);
    Surface out{f.lam, f.events};
    if (!turb.empty() && turb.back().h12 >= 2.0) {
        std::snprintf(buf, sizeof buf, "; turbulent_separation(H12=2) x_over_c=%.6g", turb.back().e.x);
        out.events += buf;
    }
    out.st.insert(out.st.end(), turb.begin(), turb.end());
    for (const auto& p : out.st) if (!std::isfinite(p.theta) || p.theta <= 0 || (p.turbulent && !std::isfinite(p.h12)))
        throw std::runtime_error("the march failed (theta or H12 not finite)");
    return out;
}

// Squire-Young contribution of one surface: 2 theta (Ue/Uinf)^((H+5)/2) at its last station.
double squire_young(const Surface& s) {
    const Station& p = s.st.back();
    return 2*p.theta*std::pow(p.e.u, (p.h12 + 5)/2);
}

// ---------------------------------------------------------------- viscous-inviscid interaction (beyond the course)
// The idea is the one that makes XFOIL work (Drela 1989), with a simpler panel method and iteration: the displacement thickness acts on the
// outer flow as a source distribution d(Ue delta*)/ds on the surface and in the wake, and the edge velocity and the layer are solved together.
// Outer flow: panels with constant source strength and one common vortex strength (Hess & Smith); Kutta condition at the trailing edge.
// At each station the layer and its own effect on Ue are solved together, the rest of Ue comes from the last sweep (quasi-simultaneous, Veldman 1981).
// Boundary layer: the methods above, unchanged. XFOIL's own closures and its e^n transition method are not used.
const double PI = 3.14159265358979323846;
struct Point { double x, y; };
struct Panel { Point a, mid; double len, c, s; };            // start, midpoint, length, direction (cos, sin)
using Matrix = std::vector<std::vector<double>>;

Panel make_panel(Point a, Point b) {
    double l = std::hypot(b.x - a.x, b.y - a.y);
    return {a, {(a.x + b.x)/2, (a.y + b.y)/2}, l, (b.x - a.x)/l, (b.y - a.y)/l};
}
// Velocity at p due to a panel of unit source strength. A vortex panel gives the same vector turned by 90 degrees: (u, v) -> (v, -u), clockwise positive.
Point source_velocity(const Panel& q, Point p, bool own_midpoint) {
    double u = 0, v = 0.5;                                    // at its own midpoint, on the outer (left) side
    if (!own_midpoint) {
        double X = (p.x - q.a.x)*q.c + (p.y - q.a.y)*q.s, Y = (p.y - q.a.y)*q.c - (p.x - q.a.x)*q.s;
        u = std::log((X*X + Y*Y)/((X - q.len)*(X - q.len) + Y*Y))/(4*PI);
        v = (std::atan2(Y, X - q.len) - std::atan2(Y, X))/(2*PI);
    }
    return {u*q.c - v*q.s, u*q.s + v*q.c};
}
void solve(Matrix A, Matrix& B) {                             // A X = B by Gaussian elimination with partial pivoting; X replaces B
    const std::size_t n = A.size(), m = B[0].size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i) if (std::abs(A[i][k]) > std::abs(A[p][k])) p = i;
        std::swap(A[k], A[p]); std::swap(B[k], B[p]);
        for (std::size_t i = k + 1; i < n; ++i) {
            double f = A[i][k]/A[k][k];
            for (std::size_t j = k; j < n; ++j) A[i][j] -= f*A[k][j];
            for (std::size_t j = 0; j < m; ++j) B[i][j] -= f*B[k][j];
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t i = k + 1; i < n; ++i) for (std::size_t j = 0; j < m; ++j) B[k][j] -= A[k][i]*B[i][j];
        for (std::size_t j = 0; j < m; ++j) B[k][j] /= A[k][k];
    }
}

// Outer flow about the body at incidence alpha: tangential velocity at the midpoint of every body and wake panel, q = q0 + P * sigma,
// where sigma is the blowing velocity (body) or source strength (wake) that stands for the boundary layer.
struct OuterFlow { std::vector<Panel> panels; int body = 0; std::vector<double> q0; Matrix P; };

OuterFlow outer_flow(const std::vector<Point>& nodes, double alpha, int n_wake, double wake_length) {
    OuterFlow f; const int n = static_cast<int>(nodes.size()) - 1, M = n + n_wake; f.body = n;
    auto& W = f.panels; const double ca = std::cos(alpha), sa = std::sin(alpha);
    for (int i = 0; i < n; ++i) W.push_back(make_panel(nodes[i], nodes[i+1]));        // lower trailing edge - nose - upper trailing edge
    auto along = [](const Panel& q, Point v) { return v.x*q.c + v.y*q.s; };
    auto normal = [](const Panel& q, Point v) { return v.y*q.c - v.x*q.s; };
    Matrix A(n + 1, std::vector<double>(n + 1)), T = A;                                // unknowns: n source strengths and the vortex strength
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        Point v = source_velocity(W[j], W[i].mid, i == j);
        A[i][j] = normal(W[i], v); A[i][n] -= along(W[i], v);
        T[i][j] = along(W[i], v);  T[i][n] += normal(W[i], v);
    }
    for (int j = 0; j <= n; ++j) A[n][j] = T[0][j] + T[n-1][j];                        // Kutta: equal speeds on the two trailing-edge panels
    const Point free{ca, sa};
    std::vector<double> b(n + 1);
    for (int i = 0; i < n; ++i) b[i] = -normal(W[i], free);
    b[n] = -along(W[0], free) - along(W[n-1], free);
    Matrix X(n + 1, std::vector<double>(1)); for (int i = 0; i <= n; ++i) X[i][0] = b[i];
    solve(A, X);
    auto velocity = [&](Point p) {
        Point v = free;
        for (int j = 0; j < n; ++j) { Point w = source_velocity(W[j], p, false);
            v.x += X[j][0]*w.x + X[n][0]*w.y; v.y += X[j][0]*w.y - X[n][0]*w.x; }
        return v;
    };
    // Wake: along the streamline from the trailing edge, panels growing geometrically from the size of the last body panel.
    double h = W[n-1].len, lo = 1, hi = 3;
    for (int k = 0; k < 60; ++k) { double r = (lo + hi)/2; (h*(std::pow(r, n_wake) - 1)/(r - 1) < wake_length ? lo : hi) = r; }
    Point p{(nodes[0].x + nodes[n].x)/2, (nodes[0].y + nodes[n].y)/2}, dir{W[n-1].c - W[0].c, W[n-1].s - W[0].s};   // starts along the bisector
    for (int k = 0; k < n_wake; ++k) {
        auto ahead = [&](Point d) { double l = std::hypot(d.x, d.y); return Point{p.x + h*d.x/l, p.y + h*d.y/l}; };
        Point e = ahead(dir);
        if (k) e = ahead(velocity({(p.x + e.x)/2, (p.y + e.y)/2}));
        W.push_back(make_panel(p, e)); p = e; dir = velocity(p); h *= hi;
    }
    // Response to the free stream (column 0) and to unit blowing or wake source on each panel.
    Matrix R(n + 1, std::vector<double>(M + 1)), TW(M, std::vector<double>(M + 1));
    for (int i = 0; i <= n; ++i) { R[i][0] = b[i]; if (i < n) R[i][1+i] = 1; }
    for (int k = n; k < M; ++k) {
        for (int i = 0; i < M; ++i) { if (i == k) continue; Point v = source_velocity(W[k], W[i].mid, false);
            TW[i][1+k] = along(W[i], v); if (i < n) R[i][1+k] = -normal(W[i], v); }
        R[n][1+k] = -TW[0][1+k] - TW[n-1][1+k];
    }
    solve(A, R);
    f.q0.assign(M, 0); f.P.assign(M, std::vector<double>(M));
    for (int i = 0; i < M; ++i) {
        std::vector<double> t(n + 1);
        if (i < n) t = T[i];
        else for (int j = 0; j < n; ++j) { Point v = source_velocity(W[j], W[i].mid, false); t[j] = along(W[i], v); t[n] += normal(W[i], v); }
        std::vector<double> row = TW[i]; row[0] = along(W[i], free);
        for (int j = 0; j <= n; ++j) for (int k = 0; k <= M; ++k) row[k] += t[j]*R[j][k];
        f.q0[i] = row[0]; std::copy(row.begin() + 1, row.end(), f.P[i].begin());
    }
    return f;
}

struct Coupled { Surface upper, lower; std::vector<Station> wake; std::vector<double> x, y, cp; double alpha = 0, cl = 0, cl_inviscid = 0, cd = 0, change = 0; int sweeps = 0; };

Coupled interact(const std::vector<Point>& nodes, double alpha, double re, const Options& opt, int max_sweeps = 400) {
    const int n_wake = 40; const double tolerance = 1e-6, ds_max = 0.0005, h_max = 6;
    const OuterFlow f = outer_flow(nodes, alpha, n_wake, 1.0); const auto& W = f.panels; const int n = f.body, M = n + n_wake;
    auto gap = [&](int i, int j) { return (W[i].len + W[j].len)/2; };
    auto lift = [&](const std::vector<double>& q) { double fx = 0, fy = 0;
        for (int i = 0; i < n; ++i) { double cp = 1 - q[i]*q[i]; fx += cp*W[i].s*W[i].len; fy -= cp*W[i].c*W[i].len; }
        return fy*std::cos(alpha) - fx*std::sin(alpha); };
    std::vector<double> q = f.q0, m(M, 0.0); std::vector<Station> st(M); Coupled out; out.alpha = alpha; out.cl_inviscid = lift(q);
    for (int i = 0; i < n; ++i) { out.x.push_back(W[i].mid.x); out.y.push_back(W[i].mid.y); }
    auto surface_edges = [&](int k, int g) {                                           // upper (k = 0) or lower (k = 1) edge velocity from the stagnation point between panels g and g+1
        double f0 = -q[g]/(q[g+1] - q[g]), s = (k ? f0 : 1 - f0)*gap(g, g+1);
        std::vector<Edge> e{{W[g].mid.x + f0*(W[g+1].mid.x - W[g].mid.x), 0, 0}};
        for (int i = k ? g : g + 1; i >= 0 && i < n; i += k ? -1 : 1) { e.push_back({W[i].mid.x, s, std::max(1e-3, std::abs(q[i]))}); int j = i + (k ? -1 : 1); if (j >= 0 && j < n) s += gap(i, j); }
        return e;
    };
    auto stagnation = [&] { for (int i = 2; i + 3 < n; ++i) if (q[i] < 0 && q[i+1] >= 0) return i; throw std::runtime_error("no front stagnation point found"); };
    if (opt.interaction == "off") {                                                    // the layer in the potential flow, without any effect on it
        int g = stagnation(); out.upper = march(refine(surface_edges(0, g), ds_max), re, opt); out.lower = march(refine(surface_edges(1, g), ds_max), re, opt);
        out.cl = out.cl_inviscid; out.cd = squire_young(out.upper) + squire_young(out.lower);
        for (int i = 0; i < n; ++i) out.cp.push_back(1 - q[i]*q[i]);
        return out;
    }
    Matrix D; int stag = -1; std::vector<int> side[2];                                 // upper and lower panels, from the stagnation point
    Front front[2]; int at_limit = 0;                                                   // stations of the last sweep at which the coupled equations were not met
    for (out.sweeps = 1; out.sweeps <= max_sweeps; ++out.sweeps) {
        const int g = stagnation();
        auto sign = [&](int i) { return i <= g ? -1.0 : 1.0; };
        if (g != stag) {                                                               // Ue = sign*q0 + D m, with m = Ue delta* at the panel midpoints
            stag = g; side[0].clear(); side[1].clear();
            for (int i = g + 1; i < n; ++i) side[0].push_back(i);
            for (int i = g; i >= 0; --i) side[1].push_back(i);
            Matrix S(M, std::vector<double>(M));                                       // sigma = S m: difference of m between the two ends of a panel
            for (const auto& id : side) { const int last = static_cast<int>(id.size()) - 1;
                for (int e = 0; e <= last; ++e) {                                      // end e lies between panels e and e+1 of this side; m = 0 at the stagnation point
                    int i = id[e], j = e < last ? id[e+1] : id[e-1];
                    double wj = e < last ? W[i].len/(W[i].len + W[j].len) : -0.5*W[i].len/gap(i, j), wi = 1 - wj;   // interpolated; extrapolated at the trailing edge
                    S[i][i] += wi/W[i].len; S[i][j] += wj/W[i].len;
                    int k = e < last ? j : n;                                          // the two surfaces join in the first wake panel
                    S[k][i] -= wi/W[k].len; S[k][j] -= wj/W[k].len;
                } }
            for (int k = n; k < M; ++k) {
                if (k + 1 == M) { S[k][k] += 1/W[k].len; continue; }
                double wj = W[k].len/(W[k].len + W[k+1].len);
                S[k][k] += (1 - wj)/W[k].len; S[k][k+1] += wj/W[k].len; S[k+1][k] -= (1 - wj)/W[k+1].len; S[k+1][k+1] -= wj/W[k+1].len;
            }
            D.assign(M, std::vector<double>(M));
            for (int i = 0; i < M; ++i) for (int k = 0; k < M; ++k) for (int j = 0; j < M; ++j) if (S[k][j] != 0) D[i][j] += sign(i)*f.P[i][k]*S[k][j];
        }
        if (out.sweeps == 1) {                                                         // first guess: turbulent flat plate, constant in the wake
            for (const auto& id : side) { double s = 0; for (int i : id) { s += W[i].len; m[i] = 0.046*s*std::pow(re*s, -0.2); } for (int k = n; k < M; ++k) m[k] += m[id.back()]; }
            for (int i = 0; i < M; ++i) { double v = sign(i)*f.q0[i]; for (int j = 0; j < M; ++j) v += D[i][j]*m[j]; if (i < n) q[i] = sign(i)*v; }
        }
        // One turbulent step of Head's method from state a to s1 with edge velocity u1; false if the closure has no solution there.
        struct State { double s, u, theta, w; };                                       // w = Ue theta H1
        auto rhs = [&](double theta, double w, double u, double dudx, bool wake) {     // in the wake: no friction, entrainment from both sides
            double h1 = w/(u*theta), h = H_of_H1(h1), cf = wake ? 0 : ludwieg_tillmann(h, re*u*theta);
            return std::pair<double, double>{cf/2 - (h + 2)*theta*dudx/u, (wake ? 2 : 1)*u*entrainment(h1)};
        };
        auto step = [&](const State& a, double s1, double u1, bool wake) -> std::optional<State> {
            int k = static_cast<int>(std::ceil(std::max((s1 - a.s)/ds_max, 20*std::abs(std::log(u1/a.u))))); double ds = (s1 - a.s)/k, du = (u1 - a.u)/(s1 - a.s); State b = a;
            for (int j = 0; j < k; ++j) {
                double u = a.u + j*ds*du;
                auto k1 = rhs(b.theta, b.w, u, du, wake);
                auto k2 = rhs(b.theta + ds/2*k1.first, b.w + ds/2*k1.second, u + ds/2*du, du, wake);
                auto k3 = rhs(b.theta + ds/2*k2.first, b.w + ds/2*k2.second, u + ds/2*du, du, wake);
                auto k4 = rhs(b.theta + ds*k3.first, b.w + ds*k3.second, u + ds*du, du, wake);
                b.theta += ds*(k1.first + 2*k2.first + 2*k3.first + k4.first)/6; b.w += ds*(k1.second + 2*k2.second + 2*k3.second + k4.second)/6;
                if (!(b.theta > 0) || !(b.w/((u + ds*du)*b.theta) > H1_of_H(h_max))) return std::nullopt;
            }
            b.s = s1; b.u = u1; return b;
        };
        auto shape = [](const State& a) { return H_of_H1(a.w/(a.u*a.theta)); };
        // The layer and the outer flow at panel i, solved together: Ue = (rest of the outer flow) + D_ii Ue delta*(Ue).
        auto advance = [&](State& a, int i, double s1, bool wake) {
            double rest = sign(i)*f.q0[i]; for (int j = 0; j < M; ++j) if (j != i) rest += D[i][j]*m[j];
            const double top = 2*a.u + 0.5; double lo = 0.5*a.u, hi = top; std::optional<State> b; bool valid_below = false;   // bisection; a root needs a valid state on each side of it
            for (int k = 0; k < 45; ++k) { double u = (lo + hi)/2; b = step(a, s1, u, wake);
                bool low = !b || u - rest - D[i][i]*b->u*b->theta*shape(*b) < 0; (low ? lo : hi) = u; if (low) valid_below = b.has_value(); }
            at_limit += !valid_below || hi == top; b = step(a, s1, hi, wake); if (!b) throw std::runtime_error("no solution of the coupled equations at x/c = " + std::to_string(W[i].mid.x));
            a = *b; double h = shape(a); m[i] = a.u*a.theta*h;
            st[i] = {{W[i].mid.x, s1, a.u}, a.theta, NaN, h, wake ? 0 : ludwieg_tillmann(h, re*a.u*a.theta), true};
        };
        at_limit = 0; State te[2];
        for (int k = 0; k < 2; ++k) {
            const std::vector<Edge> e = surface_edges(k, g);
            const auto fine = refine(e, ds_max); front[k] = laminar_part(fine, re, opt); const Front& L = front[k];
            if (!std::isfinite(L.s)) throw std::runtime_error("the layer stays laminar to the trailing edge; give a trip");
            const Edge start = L.exact ? *L.exact : downstream_from(fine, L.s).front(); State a{start.s, start.u, L.theta, start.u*L.theta*H1_of_H(1.4)};
            std::size_t c = 0;
            for (std::size_t j = 0; j < side[k].size(); ++j) { int i = side[k][j]; const Edge& p = e[j+1];
                if (p.s > a.s) { advance(a, i, p.s, false); continue; }
                while (c + 1 < L.lam.size() && L.lam[c+1].e.s <= p.s) ++c;               // laminar station, or the separated layer with the state at separation
                double h = std::isfinite(L.lam[c].h12) ? L.lam[c].h12 : 2.088 + 0.0731/(-0.09 + 0.14);
                m[i] += 0.5*(p.u*L.lam[c].theta*h - m[i]); st[i] = {p, L.lam[c].theta, L.lam[c].lambda, h, L.lam[c].cf, false};
            }
            te[k] = a;
        }
        double theta = te[0].theta + te[1].theta, h = (te[0].theta*shape(te[0]) + te[1].theta*shape(te[1]))/theta, u = (te[0].u + te[1].u)/2;
        State a{0, u, theta, u*theta*H1_of_H(h)}; double s = 0;
        for (int i = n; i < M; ++i) { s += i == n ? gap(n-1, n) : gap(i-1, i); advance(a, i, s, true); }
        out.cd = 2*a.theta*std::pow(a.u, (shape(a) + 5)/2);                              // Squire-Young from the end of the wake
        out.change = 0;
        for (int i = 0; i < M; ++i) { double v = sign(i)*f.q0[i]; for (int j = 0; j < M; ++j) v += D[i][j]*m[j];
            out.change = std::max(out.change, std::abs(sign(i)*v - q[i])); q[i] = sign(i)*v; }
        if (out.change < tolerance && !at_limit) break;
    }
    if (!(out.change < tolerance) || at_limit) throw std::runtime_error("the interaction did not converge");
    out.cl = lift(q);
    for (int i = 0; i < n; ++i) out.cp.push_back(1 - q[i]*q[i]);
    for (int k = 0; k < 2; ++k) { Surface& o = k ? out.lower : out.upper; o.events = front[k].events;
        for (int i : side[k]) {
            if (!o.st.empty() && o.st.back().turbulent && o.st.back().h12 < 2 && st[i].h12 >= 2) { const Station& p = o.st.back(); char b[80];
                std::snprintf(b, sizeof b, "; turbulent_separation(H12=2) x_over_c=%.6g", p.e.x + (2 - p.h12)/(st[i].h12 - p.h12)*(st[i].e.x - p.e.x)); o.events += b; }
            o.st.push_back(st[i]);
        } }
    for (int i = n; i < M; ++i) out.wake.push_back(st[i]);
    return out;
}

// Section shape: x/c, y/c from the upper trailing edge over the nose to the lower one. Cubic spline in arc length, then panels that are short at the nose and the trailing edge.
std::vector<Point> read_shape(const std::string& path, int per_side) {
    std::ifstream in(path); if (!in) throw std::runtime_error("cannot open " + path);
    std::string line; std::getline(in, line); std::vector<Point> p;
    while (std::getline(in, line)) { if (line.empty() || line[0] == '#') continue; std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line); Point q{}; if (!(row >> q.x >> q.y)) throw std::runtime_error("bad row in " + path); p.insert(p.begin(), q); }
    const std::size_t n = p.size(); if (n < 10) throw std::runtime_error("too few points in " + path);
    std::vector<double> t(n); for (std::size_t i = 1; i < n; ++i) { double l = std::hypot(p[i].x - p[i-1].x, p[i].y - p[i-1].y); if (!(l > 0)) throw std::runtime_error("repeated point in " + path); t[i] = t[i-1] + l; }
    Matrix A(n, std::vector<double>(n)), B(n, std::vector<double>(2)); A[0][0] = A[n-1][n-1] = 1;                       // second derivatives, zero at the ends
    for (std::size_t i = 1; i + 1 < n; ++i) { double a = t[i] - t[i-1], b = t[i+1] - t[i]; A[i][i-1] = a/6; A[i][i] = (a + b)/3; A[i][i+1] = b/6;
        B[i] = {(p[i+1].x - p[i].x)/b - (p[i].x - p[i-1].x)/a, (p[i+1].y - p[i].y)/b - (p[i].y - p[i-1].y)/a}; }
    solve(A, B);
    auto at = [&](double s) { std::size_t i = std::clamp<std::ptrdiff_t>(std::upper_bound(t.begin(), t.end(), s) - t.begin(), 1, n - 1); double d = t[i] - t[i-1], b = (s - t[i-1])/d, a = 1 - b;
        double ca = (a*a*a - a)*d*d/6, cb = (b*b*b - b)*d*d/6; return Point{a*p[i-1].x + b*p[i].x + ca*B[i-1][0] + cb*B[i][0], a*p[i-1].y + b*p[i].y + ca*B[i-1][1] + cb*B[i][1]}; };
    double lo = t.front(), hi = t.back(); for (int k = 0; k < 100; ++k) { double a = lo + (hi - lo)/3, b = hi - (hi - lo)/3; (at(a).x < at(b).x ? hi : lo) = at(a).x < at(b).x ? b : a; }
    const double nose = (lo + hi)/2; std::vector<Point> out;
    for (int i = 0; i <= 2*per_side; ++i) { double z = (1 - std::cos(PI*(i % per_side)/per_side))/2; out.push_back(at(i < per_side ? nose*z : i == 2*per_side ? t.back() : nose + (t.back() - nose)*z)); }
    return out;
}

void write(const Surface& s, const std::string& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    f << "x_over_c,s_over_c,ue_over_uinf,theta_over_c,delta_star_over_c,h12,cf_local,lambda,turbulent,delta99_over_c,delta3_over_c,h32\n";
    f.precision(12);
    for (const auto& p : s.st) {
        Thickness t = thickness(p);
        f << p.e.x << ',' << p.e.s << ',' << p.e.u << ',' << p.theta << ',' << p.theta*p.h12 << ',' << p.h12 << ',' << p.cf << ','
          << p.lambda << ',' << p.turbulent << ',' << t.delta99 << ',' << t.delta3 << ',' << t.h32 << '\n';
    }
    f.close();
    if (!f) throw std::runtime_error("error while writing " + path);
}

// ---------------------------------------------------------------- checks against exact and published solutions (--check)
// Momentum thickness of the Falkner-Skan layer, Ue ~ s^m: returns theta sqrt(Re Ue/s), by shooting on f''' + f f'' + beta (1 - f'^2) = 0.
double falkner_skan(double m) {
    const double beta = 2*m/(m + 1), h = 0.002; double lo = 0, hi = 2, theta = 0;
    for (int k = 0; k < 60; ++k) {
        double w = (lo + hi)/2, y[3] = {0, 0, w}; theta = 0; bool over = false;
        auto d = [&](const double* a, double* r) { r[0] = a[1]; r[1] = a[2]; r[2] = -a[0]*a[2] - beta*(1 - a[1]*a[1]); };
        for (int i = 0; i < 4000 && !over; ++i) {
            double k1[3], k2[3], k3[3], k4[3], t[3], g0 = y[1]*(1 - y[1]);
            d(y, k1); for (int j = 0; j < 3; ++j) t[j] = y[j] + h/2*k1[j];
            d(t, k2); for (int j = 0; j < 3; ++j) t[j] = y[j] + h/2*k2[j];
            d(t, k3); for (int j = 0; j < 3; ++j) t[j] = y[j] + h*k3[j];
            d(t, k4); for (int j = 0; j < 3; ++j) y[j] += h*(k1[j] + 2*k2[j] + 2*k3[j] + k4[j])/6;
            over = y[1] > 1; if (y[2] < 0 && !over) break;
            if (!over) theta += h*(g0 + y[1]*(1 - y[1]))/2;
        }
        (over ? hi : lo) = w;
    }
    return theta*std::sqrt(2/(m + 1));
}
int check() {
    const double re = 2.2e6; auto never = [](const Station&) { return -1.0; };
    auto wedge = [&](double m, double s0) { std::vector<Edge> e{{0, 0, m > 0 ? 0 : m == 0 ? 1 : std::pow(s0, m)}};      // Ue = s^m
        for (int i = 1; i <= 4000; ++i) { double s = s0*std::pow(1/s0, (i - 1)/3999.0); e.push_back({s, s, std::pow(s, m)}); } return e; };
    std::printf("Laminar layer (Thwaites), error of theta at s/c = 1, Re = 2.2e6\n");
    for (auto [name, m] : {std::pair<const char*, double>{"adverse, beta = -0.1", -0.1/2.1}, {"flat plate, beta = 0", 0}, {"favourable, beta = 0.5", 1/3.0}, {"stagnation flow, beta = 1", 1}}) {
        Station p = thwaites(wedge(m, 1e-6), re, never, {}).back(); double t = p.theta*std::sqrt(re);
        std::printf("  %-26s against Thwaites' integral %+.4f %%, against the exact solution %+.1f %%\n", name, 100*(t/std::sqrt(0.45/(5*m + 1)) - 1), 100*(t/falkner_skan(m) - 1));
    }
    std::vector<Edge> plate; for (int i = 0; i <= 1900; ++i) { double s = 0.05 + 0.0005*i; plate.push_back({s, s, 1}); }
    Station t = head(plate, re, 0.036*0.05*std::pow(re*0.05, -0.2)).back();
    std::printf("Turbulent flat plate (Head), at Re_s = 2.2e6 against 0.036 s Re_s^-0.2 and 0.0592 Re_s^-0.2: theta %+.1f %%, cf %+.1f %%\n", 100*(t.theta/(0.036*std::pow(re, -0.2)) - 1), 100*(t.cf/(0.0592*std::pow(re, -0.2)) - 1));
    double ags = 0; for (double tu : {0.1, 0.5, 1.0, 3.0}) ags = std::max(ags, std::abs(std::log(ags_threshold(0, tu) - 163) - (6.91 - tu)));
    std::printf("Transition (Abu-Ghannam & Shaw), zero pressure gradient, ln(Re_theta - 163) = 6.91 - Tu: largest difference %.1e\n", ags);
    // Potential flow: Karman-Trefftz section with a trailing-edge angle of 10 degrees, exact by conformal mapping.
    using C = std::complex<double>; const double n = 2 - 10.0/180, alpha = 8*PI/180; const C centre(-0.08, 0.06), I(0, 1); const double R = std::abs(1.0 - centre), b = std::asin(centre.imag()/R);
    auto map = [&](C z) { C p = std::pow((z - 1.0)/(z + 1.0), n); return n*(1.0 + p)/(1.0 - p); };
    auto speed = [&](C z) { C w = std::exp(-I*alpha) - std::exp(I*alpha)*R*R/((z - centre)*(z - centre)) + I*2.0*R*std::sin(alpha + b)/(z - centre);
        C p = std::pow((z - 1.0)/(z + 1.0), n), dz = 4.0*n*n*p/((1.0 - p)*(1.0 - p)*(z*z - 1.0)); return std::abs(w/dz); };
    std::printf("Potential flow (panels) about a Karman-Trefftz section at 8 degrees:\n");
    for (int N : {80, 160, 320}) {
        std::vector<C> z(N + 1); double xmin = 1e9, xmax = -1e9;
        for (int i = 0; i <= N; ++i) { z[i] = map(centre + R*std::exp(I*(-b - 2*PI*(i == N ? 0 : i)/N))); if (i == 0 || i == N) z[i] = n; xmin = std::min(xmin, z[i].real()); xmax = std::max(xmax, z[i].real()); }
        double c = xmax - xmin, worst = 0, fx = 0, fy = 0; std::vector<Point> nodes; for (C p : z) nodes.push_back({(p.real() - xmin)/c, p.imag()/c});
        OuterFlow f = outer_flow(nodes, alpha, 2, 0.5);
        for (int i = 0; i < N; ++i) { const Panel& q = f.panels[i]; double cp = 1 - f.q0[i]*f.q0[i]; fx += cp*q.s*q.len; fy -= cp*q.c*q.len;
            if (q.mid.x < 0.98) worst = std::max(worst, std::abs(std::abs(f.q0[i]) - speed(centre + R*std::exp(I*(-b - 2*PI*(i + 0.5)/N))))); }
        double cl = fy*std::cos(alpha) - fx*std::sin(alpha), exact = 8*PI*R*std::sin(alpha + b)/c;
        std::printf("  %3d panels: CL %.4f, exact %.4f (%+.2f %%); largest difference in speed ahead of x/c = 0.98: %.4f\n", N, cl, exact, 100*(cl/exact - 1), worst);
    }
    return 0;
}

double number(const std::string& text) {                // the whole text must be one finite number
    std::size_t used = 0; double v = NaN;
    try { v = std::stod(text, &used); } catch (const std::exception&) {}
    if (used != text.size() || !std::isfinite(v)) throw std::runtime_error("not a number: " + text);
    return v;
}

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--check") return check();
        if (argc < 4) {
            std::fprintf(stderr, "usage: ibl_airfoil UPPER.csv LOWER.csv RE [--trip X] [--transition cs|ags] [--tu PERCENT]\n"
                                 "                   [--restart separation|mayle|horton] [--out PREFIX]\n"
                                 "       ibl_airfoil --shape SHAPE.csv RE --alpha DEGREES | --cl CL [--panels PER_SIDE]\n"
                                 "                   [--interaction on|off] [the options above]\n"
                                 "       ibl_airfoil --check\n");
            return 2;
        }
        const bool coupled = std::string(argv[1]) == "--shape"; double alpha = NaN, cl = NaN, panels = 80;
        double re = number(argv[3]); Options opt; std::string prefix = "airfoil";
        for (int i = 4; i < argc; i += 2) {
            if (i + 1 == argc) throw std::runtime_error(std::string("no value after ") + argv[i]);
            std::string k = argv[i], v = argv[i+1];
            if (k == "--trip") opt.trip = number(v);
            else if (k == "--transition" && (v == "cs" || v == "ags")) opt.ags = (v == "ags");
            else if (k == "--tu") opt.tu = number(v);
            else if (k == "--restart") opt.restart = v;
            else if (k == "--out") prefix = v;
            else if (coupled && k == "--alpha") alpha = number(v);
            else if (coupled && k == "--cl") cl = number(v);
            else if (coupled && k == "--interaction" && (v == "on" || v == "off")) opt.interaction = v;
            else if (coupled && k == "--panels") panels = number(v);
            else throw std::runtime_error("unknown option or value: " + k + " " + v);
        }
        if (!(re > 0)) throw std::runtime_error("the Reynolds number must be positive");
        if (opt.trip && !(*opt.trip > 0 && *opt.trip < 1)) throw std::runtime_error("the trip must lie between x/c = 0 and 1");
        if (opt.ags && !(opt.tu > 0)) throw std::runtime_error("--transition ags needs --tu PERCENT");
        if (opt.restart != "separation" && opt.restart != "mayle" && opt.restart != "horton") throw std::runtime_error("unknown --restart " + opt.restart);
        if (coupled) {
            if (std::isfinite(alpha) == std::isfinite(cl)) throw std::runtime_error("give either --alpha or --cl");
            if (!(panels >= 20 && panels <= 300 && panels == std::floor(panels))) throw std::runtime_error("--panels must be a whole number from 20 to 300");
            const auto nodes = read_shape(argv[2], static_cast<int>(panels)); Coupled r;
            if (std::isfinite(alpha)) r = interact(nodes, alpha*PI/180, re, opt);
            else {                                                                          // incidence for the given lift: secant method
                double a0 = cl/(2*PI*1.1), a1; r = interact(nodes, a0, re, opt); double c0 = r.cl; a1 = a0 + (cl - c0)/5.5;
                for (int k = 0; k < 12; ++k) { r = interact(nodes, a1, re, opt); if (std::abs(r.cl - cl) < 1e-5) break;
                    double a2 = a1 + (cl - r.cl)*(a1 - a0)/(r.cl - c0); a0 = a1; c0 = r.cl; a1 = a2; }
                if (std::abs(r.cl - cl) > 1e-4) throw std::runtime_error("this lift was not reached");
            }
            write(r.upper, prefix + "_upper.csv"); write(r.lower, prefix + "_lower.csv"); if (!r.wake.empty()) write({r.wake, ""}, prefix + "_wake.csv");
            std::ofstream c(prefix + "_cp.csv"); c.precision(10); c << "x_over_c,y_over_c,cp\n"; for (std::size_t i = 0; i < r.x.size(); ++i) c << r.x[i] << ',' << r.y[i] << ',' << r.cp[i] << '\n';
            std::printf("upper: %s\nlower: %s\nalpha %.4f deg  CL %.5f (potential flow %.5f)  CD %.6f  (%d sweeps, last change of Ue %.1e)\n",
                        r.upper.events.c_str(), r.lower.events.c_str(), r.alpha*180/PI, r.cl, r.cl_inviscid, r.cd, r.sweeps, r.change);
            return c ? 0 : 1;
        }
        const double ds_max = 0.0005;
        Surface up = march(refine(read_edge(argv[1]), ds_max), re, opt);
        Surface lo = march(refine(read_edge(argv[2]), ds_max), re, opt);
        write(up, prefix + "_upper.csv"); write(lo, prefix + "_lower.csv");
        double cd_u = squire_young(up), cd_l = squire_young(lo);
        std::printf("upper: %s\nlower: %s\n", up.events.c_str(), lo.events.c_str());
        std::printf("Squire-Young drag: upper %.6f + lower %.6f = CD %.6f\n", cd_u, cd_l, cd_u + cd_l);
        for (const Surface* f : {&up, &lo}) {
            const Station& p = f->st.back(); const char* side = f == &up ? "upper" : "lower";
            if (p.turbulent && p.h12 >= 2.0) std::printf("  %s surface: evaluated at H12=2, x/c=%.4f, before the trailing edge\n", side, p.e.x);
            else if (std::abs(p.e.x - 1) > 1e-6) std::printf("  warning: %s surface ends at x/c=%.4f, not at the trailing edge; the drag is incomplete\n", side, p.e.x);
        }
        return 0;
    } catch (const std::exception& ex) {
        std::fprintf(stderr, "error: %s\n", ex.what());
        return 1;
    }
}
