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
//   viscous-inviscid interaction enters through the edge velocity: give a UPPER.csv from XFOIL or SU2 instead of the measured one
//
// Build:  g++ -std=c++17 -O2 -o ibl_airfoil ibl_airfoil.cpp
// Usage:  ibl_airfoil UPPER.csv LOWER.csv RE_CHORD [--trip X_OVER_C] [--transition cs|ags] [--tu PERCENT]
//                     [--restart separation|mayle|horton] [--out PREFIX]
//   Each edge CSV has a header line, then columns x/c, s/c (from the stagnation point), Ue/Uinf.
//   For a symmetric section at zero incidence, give the same file twice.
//   Writes PREFIX_upper.csv and PREFIX_lower.csv (all stations) and prints events and the drag.
#include <algorithm>
#include <cmath>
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

std::vector<Station> head(const std::vector<Edge>& e, double re, double theta0, double h0 = 1.4, double h_sep = 2.0) {
    struct S { double theta, w; };                     // w = Ue theta H1
    auto observe = [re](const Edge& p, S s) {
        double h = H_of_H1(s.w/(p.u*s.theta));
        double cf = 0.246*std::pow(10.0, -0.678*h)*std::pow(re*p.u*s.theta, -0.268);
        return Station{p, s.theta, NaN, h, cf, true};
    };
    auto rhs = [&](const Edge& p, S s, double dudx) {
        Station o = observe(p, s);
        double h1 = s.w/(p.u*s.theta);
        return S{o.cf/2 - (o.h12 + 2)*s.theta*dudx/p.u, p.u*0.0306/std::pow(h1 - 3, 0.6169)};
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
// Horton-type reattachment: first s behind the transition onset where s - s_onset = 85.23 theta_sep (1-g)/(4g-0.497),
// g = Ue/Ue_sep; the momentum thickness grows across the turbulent part of the bubble. Returns {s, theta}.
std::pair<double, double> horton(const std::vector<Edge>& e, const Station& sep, double s_onset) {
    // Ue is linear between stations; each interval is searched in 20 steps, within the range 0.497/4 < g < 1 of the relation.
    for (std::size_t i = 1; i < e.size(); ++i) {
        const Edge &a = e[i-1], &b = e[i];
        if (b.s <= s_onset) continue;
        auto g_at = [&](double s) { return (a.u + (b.u - a.u)*(s - a.s)/(b.s - a.s))/sep.e.u; };
        auto valid = [&](double s) { double g = g_at(s); return g < 1 && 4*g > 0.497; };
        auto residual = [&](double s) { double g = g_at(s); return s - s_onset - 85.23*sep.theta*(1 - g)/(4*g - 0.497); };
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
struct Surface { std::vector<Station> st; std::string events; };

Surface march(const std::vector<Edge>& e, double re, std::optional<double> trip_x, bool ags, double tu, const std::string& restart) {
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
    Surface out;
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
    std::vector<Station> turb;
    if (onset) {
        while (!lam.empty() && lam.back().e.s >= onset->e.s) lam.pop_back();
        lam.push_back(*onset);
        turb = head(downstream_from(e, onset->e.s, &onset->e), re, onset->theta);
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
        turb = head(downstream_from(e, s0), re, theta0);
        std::snprintf(buf, sizeof buf, "laminar_separation x_over_c=%.6g (turbulent from x_over_c=%.6g, theta_over_c=%.6g)", sep.e.x, turb.front().e.x, theta0);
        out.events = buf;
    } else out.events = "laminar to the end of the data";
    if (!turb.empty() && turb.back().h12 >= 2.0) {
        std::snprintf(buf, sizeof buf, "; turbulent_separation(H12=2) x_over_c=%.6g", turb.back().e.x);
        out.events += buf;
    }
    out.st = lam; out.st.insert(out.st.end(), turb.begin(), turb.end());
    for (const auto& p : out.st) if (!std::isfinite(p.theta) || p.theta <= 0 || (p.turbulent && !std::isfinite(p.h12)))
        throw std::runtime_error("the march failed (theta or H12 not finite)");
    return out;
}

// Squire-Young contribution of one surface: 2 theta (Ue/Uinf)^((H+5)/2) at its last station.
double squire_young(const Surface& s) {
    const Station& p = s.st.back();
    return 2*p.theta*std::pow(p.e.u, (p.h12 + 5)/2);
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

double number(const std::string& text) {                // the whole text must be one finite number
    std::size_t used = 0; double v = NaN;
    try { v = std::stod(text, &used); } catch (const std::exception&) {}
    if (used != text.size() || !std::isfinite(v)) throw std::runtime_error("not a number: " + text);
    return v;
}

int main(int argc, char** argv) {
    try {
        if (argc < 4) {
            std::fprintf(stderr, "usage: ibl_airfoil UPPER.csv LOWER.csv RE [--trip X] [--transition cs|ags] [--tu PERCENT]\n"
                                 "                   [--restart separation|mayle|horton] [--out PREFIX]\n");
            return 2;
        }
        double re = number(argv[3]), tu = NaN;
        std::optional<double> trip; bool ags = false; std::string prefix = "airfoil", restart = "separation";
        for (int i = 4; i < argc; i += 2) {
            if (i + 1 == argc) throw std::runtime_error(std::string("no value after ") + argv[i]);
            std::string k = argv[i], v = argv[i+1];
            if (k == "--trip") trip = number(v);
            else if (k == "--transition" && (v == "cs" || v == "ags")) ags = (v == "ags");
            else if (k == "--tu") tu = number(v);
            else if (k == "--restart") restart = v;
            else if (k == "--out") prefix = v;
            else throw std::runtime_error("unknown option or value: " + k + " " + v);
        }
        if (!(re > 0)) throw std::runtime_error("the Reynolds number must be positive");
        if (trip && !(*trip > 0 && *trip < 1)) throw std::runtime_error("the trip must lie between x/c = 0 and 1");
        if (ags && !(tu > 0)) throw std::runtime_error("--transition ags needs --tu PERCENT");
        if (restart != "separation" && restart != "mayle" && restart != "horton") throw std::runtime_error("unknown --restart " + restart);
        const double ds_max = 0.0005;
        Surface up = march(refine(read_edge(argv[1]), ds_max), re, trip, ags, tu, restart);
        Surface lo = march(refine(read_edge(argv[2]), ds_max), re, trip, ags, tu, restart);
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
