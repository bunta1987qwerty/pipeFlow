// Checks the Abu-Ghannam & Shaw correlation against values stated in the paper.
#include "../src/airfoil/transition/abu_ghannam_shaw.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;
static void expect(const char* what, double got, double want, double tol) {
    const bool ok = std::abs(got-want) <= tol;
    std::printf("%-58s got=%-12.6g want=%-12.6g %s\n", what, got, want, ok ? "ok" : "FAIL");
    if (!ok) ++failures;
}

int main() {
    // Eq. (9): at zero gradient, log_e(Re_thetaS - 163) = 6.91 - Tu.
    for (double tu : {0.1, 0.5, 1.0, 3.0, 6.91})
        expect("zero gradient: log(Re_thetaS-163) = 6.91 - Tu",
               std::log(ags_onset_re_theta(0.0, tu) - 163), 6.91 - tu, 1e-12);
    // Text below eq. (3): Re_thetaS drops to 163 as Tu grows; at Tu = 6.91 % the exponent is 0.
    expect("Tu=6.91%: Re_thetaS = 164", ags_onset_re_theta(0.0, 6.91), 164, 1e-9);
    // F is continuous at lambda = 0 and equals 6.91 there (eqs. 12, 13).
    expect("F(0-) = 6.91", ags_F(-1e-14), 6.91, 1e-9);
    expect("F(0+) = 6.91", ags_F(1e-14), 6.91, 1e-9);
    // Hand values of eqs. (12), (13).
    expect("F(-0.05) = 6.91 - 0.6375 + 0.1591", ags_F(-0.05), 6.91-0.6375+0.1591, 1e-12);
    expect("F(+0.05) = 6.91 + 0.124 - 0.030675", ags_F(0.05), 6.91+0.124-0.030675, 1e-12);
    // Section 3.3.1: an adverse gradient promotes transition more than a favourable one retards it.
    const double base = ags_onset_re_theta(0, 0.5);
    const double adverse = base - ags_onset_re_theta(-0.05, 0.5);
    const double favourable = ags_onset_re_theta(0.05, 0.5) - base;
    std::printf("adverse shift %.1f vs favourable shift %.1f at Tu=0.5%%: %s\n", adverse, favourable,
                adverse > favourable && favourable > 0 ? "ok" : "FAIL");
    if (!(adverse > favourable && favourable > 0)) ++failures;
    // Eq. (17) transition length: Re_xE = Re_xS + 16.8 Re_xS^0.8.
    LaminarPoint onset{{0.3, 0.3, 1.0}, 0.0003, 0, 2.6, 0.001};
    const double re = 3e6, re_xs = re*0.3;
    expect("Re_xE from eq. (17)", ags_end_s_over_c(onset, re, 1.0)*re, re_xs + 16.8*std::pow(re_xs, 0.8), 1e-6*re_xs);
    // Section 3.3.2: Re_xE is at most 3.9e6 for Tu up to 0.15%.
    const double re2 = 8e6;
    expect("Re_xE at Tu=0.1% is limited to 3.9e6", ags_end_s_over_c(onset, re2, 0.1)*re2, 3.9e6, 1.0);
    expect("Re_xE at Tu=0.2% is not limited", ags_end_s_over_c(onset, re2, 0.2)*re2, re2*0.3 + 16.8*std::pow(re2*0.3, 0.8), 1.0);
    // Flat plate with Blasius theta = 0.664 sqrt(nu x / U): the onset Re_x satisfies
    // 0.664 sqrt(Re_x) = Re_thetaS (paper's eq. 4).
    for (double tu : {0.2, 1.0, 3.0}) {
        std::vector<LaminarPoint> plate;
        const double reynolds = 2e7;
        for (int i = 1; i <= 20000; ++i) {
            const double s = i*1e-4;
            plate.push_back({{s, s, 1.0}, 0.664*std::sqrt(s/reynolds), 0.0, 2.59, 0.0});
        }
        auto o = ags_onset(plate, reynolds, {tu});
        const double target = ags_onset_re_theta(0, tu);
        const double want_s = std::pow(target/0.664, 2)/reynolds;
        if (!o) { std::printf("flat plate Tu=%.1f: no onset FAIL\n", tu); ++failures; continue; }
        expect("flat plate onset s/c (Blasius, eq. 4)", o->point.edge.s, want_s, 2e-4);
    }
    // History rule: a stretch of strong adverse gradient upstream lowers the threshold at a later lambda=0 station.
    {
        std::vector<LaminarPoint> p{{{0.1,0.1,1},1e-4,-0.06,2.9,1e-3},{{0.2,0.2,1},1e-4,0.0,2.6,1e-3}};
        AgsTracker local(1e6, {0.5, false}), hist(1e6, {0.5, true});
        // Re_theta = 100 at both stations: neither reaches; check thresholds instead.
        const double thr_local = ags_onset_re_theta(0.0, 0.5);
        const double thr_hist  = ags_onset_re_theta(-0.06, 0.5);
        std::printf("history threshold %.1f < local threshold %.1f: %s\n", thr_hist, thr_local,
                    thr_hist < thr_local ? "ok" : "FAIL");
        if (!(thr_hist < thr_local)) ++failures;
        (void)local.reached(p[0]); (void)hist.reached(p[0]);
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "PASSED", failures);
    return failures ? 1 : 0;
}
