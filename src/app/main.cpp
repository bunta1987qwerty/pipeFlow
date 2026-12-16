#include "../airfoil/geometry/edge.hpp"
#include "../airfoil/geometry/thickness.hpp"
#include "../airfoil/laminar/thwaites.hpp"
#include "../airfoil/laminar/pohlhausen.hpp"
#include "../numerics/interpolate.hpp"
#include "../airfoil/transition/cebeci_smith.hpp"
#include "../airfoil/transition/abu_ghannam_shaw.hpp"
#include "../airfoil/transition/separated.hpp"
#include "../airfoil/transition/horton.hpp"
#include "../airfoil/turbulent/head.hpp"
#include "staged_output.hpp"
#include <algorithm>

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <iostream>
#include <optional>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        if (argc < 4 || argc > 6) {
            std::cerr << "Usage: airfoil EDGE.csv RE_CHORD OUTPUT.csv [TRIP_X_OVER_C] [--bubble-restart|--horton-restart]\n";
            return 2;
        }
        auto start = std::chrono::steady_clock::now();
        std::size_t used = 0;
        double re = std::stod(argv[2], &used);
        if (used != std::string(argv[2]).size()) throw std::runtime_error("Invalid Reynolds number");
        double max_step = 0.0005;
        if (const char* setting = std::getenv("PIPEFLOW_MAX_STEP")) {
            std::size_t consumed = 0;
            max_step = std::stod(setting, &consumed);
            if (consumed != std::string(setting).size() || !std::isfinite(max_step) ||
                max_step <= 0 || max_step > 0.02)
                throw std::runtime_error("PIPEFLOW_MAX_STEP must be in (0, 0.02]");
        }
        double separation_h = 2.0;
        if (const char* setting = std::getenv("PIPEFLOW_SEPARATION_H12")) {
            std::size_t consumed = 0;
            separation_h = std::stod(setting, &consumed);
            if (consumed != std::string(setting).size() || !std::isfinite(separation_h) ||
                separation_h <= 1.1 || separation_h > 3.5)
                throw std::runtime_error("Invalid PIPEFLOW_SEPARATION_H12");
        }
        auto edge = refine_edge(read_edge_csv(argv[1]), max_step);
        auto read_done = std::chrono::steady_clock::now();
        double initial_h = 1.4;
        if (const char* setting = std::getenv("PIPEFLOW_INITIAL_H12")) {
            std::size_t consumed = 0;
            initial_h = std::stod(setting, &consumed);
            if (consumed != std::string(setting).size() || !std::isfinite(initial_h) ||
                initial_h <= 1.1 || initial_h >= separation_h)
                throw std::runtime_error("PIPEFLOW_INITIAL_H12 must exceed 1.1 and be below separation threshold");
        }
        HeadClosure closure = HeadClosure::course;
        if (const char* setting = std::getenv("PIPEFLOW_HEAD_CLOSURE")) {
            if (std::string(setting) == "piecewise") closure = HeadClosure::piecewise;
            else if (std::string(setting) != "course") throw std::runtime_error("Invalid PIPEFLOW_HEAD_CLOSURE");
        }
        TurbulentFriction friction = TurbulentFriction::ludwieg_tillmann;
        if (const char* setting = std::getenv("PIPEFLOW_TURBULENT_FRICTION")) {
            if (std::string(setting) == "green") friction = TurbulentFriction::green;
            else if (std::string(setting) != "ludwieg_tillmann")
                throw std::runtime_error("PIPEFLOW_TURBULENT_FRICTION must be ludwieg_tillmann or green");
        }
        TurbulentStop turbulent_stop = TurbulentStop::shape_proxy;
        if (const char* setting = std::getenv("PIPEFLOW_TURBULENT_STOP")) {
            if (std::string(setting) == "green_zero_shear") turbulent_stop = TurbulentStop::green_zero_shear;
            else if (std::string(setting) != "shape_proxy")
                throw std::runtime_error("PIPEFLOW_TURBULENT_STOP must be shape_proxy or green_zero_shear");
        }
        if (turbulent_stop == TurbulentStop::green_zero_shear && friction != TurbulentFriction::green)
            throw std::runtime_error("green_zero_shear requires PIPEFLOW_TURBULENT_FRICTION=green");
        if (turbulent_stop == TurbulentStop::green_zero_shear && std::getenv("PIPEFLOW_SEPARATION_H12"))
            throw std::runtime_error("PIPEFLOW_SEPARATION_H12 is unused with green_zero_shear; remove it");
        std::string laminar_model = "thwaites";
        if (const char* setting = std::getenv("PIPEFLOW_LAMINAR_MODEL")) {
            laminar_model = setting;
            if (laminar_model != "thwaites" && laminar_model != "pohlhausen")
                throw std::runtime_error("PIPEFLOW_LAMINAR_MODEL must be thwaites or pohlhausen");
        }
        std::optional<double> initial_theta;
        if (const char* setting = std::getenv("PIPEFLOW_INITIAL_THETA_OVER_C")) {
            std::size_t consumed = 0;
            double value = std::stod(setting, &consumed);
            if (consumed != std::string(setting).size() || !std::isfinite(value) || value <= 0)
                throw std::runtime_error("PIPEFLOW_INITIAL_THETA_OVER_C must be positive and finite");
            initial_theta = value;
        }
        bool forced_trip = false;
        bool bubble_restart = false;
        bool horton_restart = false;
        std::optional<double> trip_x;
        for (int i = 4; i < argc; ++i) {
            std::string option = argv[i];
            if (option == "--bubble-restart" || option == "--horton-restart") {
                if (bubble_restart) throw std::runtime_error("Duplicate bubble option");
                bubble_restart = true;
                horton_restart = option == "--horton-restart";
            } else {
                if (trip_x) throw std::runtime_error("Duplicate trip position");
                std::size_t consumed = 0;
                double value = std::stod(option, &consumed);
                if (consumed != option.size() || !std::isfinite(value) || value < 0 || value > 1)
                    throw std::runtime_error("Invalid trip x/c");
                trip_x = value;
            }
        }
        // Marching in surface distance remains well defined for an overhang,
        // but x/c alone can then identify more than one downstream location.
        // The current trip lookup assumes a nondecreasing x/c after the nose;
        // do not silently choose the first crossing on an ambiguous contour.
        const auto edge_nose = std::min_element(edge.begin(), edge.end(),
            [](const EdgePoint& a, const EdgePoint& b) { return a.x < b.x; });
        bool downstream_x_reverses = false;
        bool trip_on_flat_x = false;
        for (auto p = edge_nose + 1; p != edge.end(); ++p) {
            const auto& previous = *(p-1);
            if (p->x < previous.x) downstream_x_reverses = true;
            if (trip_x && p->x == previous.x && p->x == *trip_x)
                trip_on_flat_x = true;
        }
        if (trip_x && (downstream_x_reverses || trip_on_flat_x))
            throw std::runtime_error("Trip x/c is ambiguous on nonmonotone or constant-x downstream geometry; specify a monotone surface or use an unforced run");
        if (downstream_x_reverses)
            std::cerr << "warning=nonmonotone_downstream_x_over_c"
                      << " interpretation=surface_distance_march_valid_but_x_based_trip_ambiguous\n";
        std::optional<double> trip_s;
        if (trip_x) {
            auto nose = std::min_element(edge.begin(), edge.end(),
                [](const EdgePoint& a, const EdgePoint& b) { return a.x < b.x; });
            auto point = std::find_if(nose, edge.end(),
                [&](const EdgePoint& p) { return p.x >= *trip_x; });
            if (point != edge.end()) {
                if (point == nose || point->x == *trip_x) trip_s = point->s;
                else {
                    const auto& a = *(point-1);
                    if (a.x < *trip_x && point->x > a.x)
                        trip_s = a.s + (*trip_x-a.x)*(point->s-a.s)/(point->x-a.x);
                }
            }
        }
        // A prescribed trip must lie on the supplied downstream contour,
        // even if an earlier transition or an optional bubble restart might
        // otherwise hide that the requested location was never available.
        if (trip_x && !trip_s)
            throw std::runtime_error("Trip is outside the downstream edge data");
        // Stop after the first station bracketing either transition event.
        // The subsequent event logic interpolates within that final interval.
        // This avoids extending an attached laminar closure through a region
        // that should already have transitioned to turbulence.
        std::string transition_model = "cebeci_smith";
        if (const char* setting = std::getenv("PIPEFLOW_TRANSITION_MODEL")) {
            transition_model = setting;
            if (transition_model != "cebeci_smith" && transition_model != "abu_ghannam_shaw")
                throw std::runtime_error("PIPEFLOW_TRANSITION_MODEL must be cebeci_smith or abu_ghannam_shaw");
        }
        AbuGhannamShawSettings ags_settings{0.0, false};
        if (transition_model == "abu_ghannam_shaw") {
            const char* tu = std::getenv("PIPEFLOW_TU_PERCENT");
            if (!tu) throw std::runtime_error("abu_ghannam_shaw requires PIPEFLOW_TU_PERCENT (free-stream turbulence, percent)");
            std::size_t consumed = 0;
            ags_settings.tu_percent = std::stod(tu, &consumed);
            if (consumed != std::string(tu).size())
                throw std::runtime_error("Invalid PIPEFLOW_TU_PERCENT");
            if (const char* mode = std::getenv("PIPEFLOW_AGS_LAMBDA")) {
                if (std::string(mode) == "history") ags_settings.use_history_extreme = true;
                else if (std::string(mode) != "local")
                    throw std::runtime_error("PIPEFLOW_AGS_LAMBDA must be history or local");
            }
        } else if (std::getenv("PIPEFLOW_TU_PERCENT")) {
            throw std::runtime_error("PIPEFLOW_TU_PERCENT is only used with PIPEFLOW_TRANSITION_MODEL=abu_ghannam_shaw");
        }
        std::optional<AgsTracker> ags_tracker;
        if (transition_model == "abu_ghannam_shaw") ags_tracker.emplace(re, ags_settings);
        LaminarStop stop_laminar = [&](const LaminarPoint& p) {
            const bool natural = ags_tracker ? ags_tracker->reached(p) : cebeci_smith_reached(p, re);
            return natural || (trip_s && p.edge.s >= *trip_s);
        };
        auto profile = laminar_model == "pohlhausen" ? pohlhausen(edge, re, initial_theta, stop_laminar) :
                                                       thwaites(edge, re, initial_theta, stop_laminar);
        std::optional<LaminarPoint> onset;
        std::optional<AgsOnset> ags_event;
        if (transition_model == "abu_ghannam_shaw") {
            ags_event = ags_onset(profile, re, ags_settings);
            if (ags_event) onset = ags_event->point;
        } else {
            onset = cebeci_smith_onset(profile, re);
        }
        bool assumed_reattachment = false;
        double bubble_theta_factor = 1.0;
        if (const char* setting = std::getenv("PIPEFLOW_BUBBLE_THETA_FACTOR")) {
            std::size_t consumed = 0;
            bubble_theta_factor = std::stod(setting, &consumed);
            if (consumed != std::string(setting).size() || !std::isfinite(bubble_theta_factor) ||
                bubble_theta_factor < 1 || bubble_theta_factor > 5)
                throw std::runtime_error("PIPEFLOW_BUBBLE_THETA_FACTOR must be in [1, 5]");
        }
        if (trip_x) {
            auto nose = std::min_element(profile.begin(), profile.end(),
                [](const LaminarPoint& a, const LaminarPoint& b) { return a.edge.x < b.edge.x; });
            if (nose != profile.end() && *trip_x < nose->edge.x)
                throw std::runtime_error("Trip lies upstream of this surface flow");
            auto trip = std::find_if(nose, profile.end(),
                [&](const LaminarPoint& p) { return p.edge.x >= *trip_x && std::isfinite(p.h12); });
            if (trip == profile.end() && !onset && !bubble_restart)
                throw std::runtime_error("Trip not reached before laminar endpoint");
            if (trip != profile.end()) {
                LaminarPoint event = *trip;
                if (trip->edge.x > *trip_x && trip != nose) {
                    const auto& a = *(trip-1);
                    if (!(std::isfinite(a.h12) && a.edge.x < *trip_x))
                        throw std::runtime_error("Cannot interpolate trip within attached laminar data");
                    double f = (*trip_x-a.edge.x)/(trip->edge.x-a.edge.x);
                    event.edge = {*trip_x, a.edge.s+f*(trip->edge.s-a.edge.s),
                                  a.edge.velocity+f*(trip->edge.velocity-a.edge.velocity)};
                    event.theta_over_c = a.theta_over_c+f*(trip->theta_over_c-a.theta_over_c);
                    event.lambda = a.lambda+f*(trip->lambda-a.lambda);
                    event.h12 = a.h12+f*(trip->h12-a.h12);
                    event.cf_local = a.cf_local+f*(trip->cf_local-a.cf_local);
                }
                // A forced event can lie between the stations that bracket
                // a natural event, so compare their interpolated coordinates.
                if (!onset || event.edge.s < onset->edge.s) {
                    onset = event;
                    forced_trip = true;
                }
            }
        }
        std::vector<TurbulentPoint> turbulent;
        if (!onset && bubble_restart && !profile.empty() && !std::isfinite(profile.back().h12)) {
            if (trip_s && *trip_s < profile.back().edge.s)
                throw std::runtime_error("Trip lies in the laminar-separation interpolation interval; refine PIPEFLOW_MAX_STEP to resolve event ordering");
            auto separated = mayle_short_bubble(profile.back(), re);
            // PIPEFLOW_BUBBLE_MODEL: "mayle" (default) restarts at Mayle's transition
            // completion; "at_separation" is the course treatment: the layer is taken
            // as turbulent from the laminar-separation point, with no bubble length.
            std::string bubble_model = "mayle";
            if (const char* setting = std::getenv("PIPEFLOW_BUBBLE_MODEL")) {
                bubble_model = setting;
                if (bubble_model != "mayle" && bubble_model != "at_separation")
                    throw std::runtime_error("PIPEFLOW_BUBBLE_MODEL must be mayle or at_separation");
                if (horton_restart && bubble_model != "mayle")
                    throw std::runtime_error("--horton-restart cannot be combined with PIPEFLOW_BUBBLE_MODEL=at_separation");
            }
            double restart_s = bubble_model == "at_separation" ? profile.back().edge.s : separated.completion_s_over_c;
            double restart_theta = profile.back().theta_over_c * bubble_theta_factor;
            if (horton_restart) {
                auto horton = horton_reattachment(edge, profile.back(), separated.onset_s_over_c);
                if (!horton) throw std::runtime_error("Horton model found no supported reattachment root");
                restart_s = horton->edge.s;
                restart_theta = horton->theta_over_c;
            }
            auto restart = std::lower_bound(edge.begin(), edge.end(), restart_s,
                [](const EdgePoint& p, double s) { return p.s < s; });
            if (restart == edge.end()) throw std::runtime_error("Bubble restart beyond edge data");
            if (trip_x) {
                auto trip = std::find_if(edge.begin(), edge.end(), [&](const EdgePoint& p) {
                    return p.s >= profile.back().edge.s && p.x >= *trip_x;
                });
                if (trip == edge.end()) throw std::runtime_error("Trip is outside the downstream edge data");
                double trip_s = trip->s;
                if (trip->x > *trip_x && trip != edge.begin()) {
                    const auto& a = *(trip-1);
                    if (a.x < *trip_x)
                        trip_s = a.s + (*trip_x-a.x)*(trip->s-a.s)/(trip->x-a.x);
                }
                if (trip_s < restart_s)
                    throw std::runtime_error("Trip inside separated bubble is not modeled");
                std::cerr << "trip_x_over_c=" << *trip_x
                          << " trip_status=downstream_of_assumed_turbulent_restart\n";
            }
            std::vector<EdgePoint> downstream;
            if (restart->s > restart_s) {
                if (restart == edge.begin()) throw std::runtime_error("Bubble restart before edge data");
                const auto& a = *(restart-1);
                double f = (restart_s-a.s)/(restart->s-a.s);
                downstream.push_back({a.x+f*(restart->x-a.x), restart_s,
                                      a.velocity+f*(restart->velocity-a.velocity)});
            }
            downstream.insert(downstream.end(), restart, edge.end());
            if (downstream.size() < 2) throw std::runtime_error("Insufficient data after bubble");
            turbulent = head_march(downstream, re, restart_theta, initial_h, separation_h, closure, friction, turbulent_stop);
            assumed_reattachment = true;
            std::cerr << "warning=" << (horton_restart ? "horton_reattachment_assumed_fully_turbulent" :
                                        (bubble_model == "at_separation" ? "turbulent_restart_at_laminar_separation" :
                                                    "assumed_reattachment_at_transition_completion"))
                      << " restart_s_over_c=" << restart_s
                      << " restart_theta_over_c=" << restart_theta << '\n';
        }
        if (onset) {
            // NASA VAPE documents this particular Cebeci-Smith formula over
            // 1e5 <= Re_s <= 4e7. Warn at a natural crossing outside that
            // stated range, rather than suppressing an extrapolated result.
            // Forced trips do not use the correlation as their event.
            if (!forced_trip && transition_model == "cebeci_smith") {
                const double re_s = re * onset->edge.velocity * onset->edge.s;
                if (re_s < 1e5 || re_s > 4e7)
                    std::cerr << "warning=natural_transition_outside_nasa_vape_re_s_range"
                              << " re_s=" << re_s
                              << " reference_range=100000_to_40000000"
                              << " interpretation=correlation_extrapolation_not_validation\n";
            }
            if (!forced_trip && !profile.empty() && onset->edge.s == profile.front().edge.s)
                std::cerr << "warning=natural_transition_before_or_at_first_available_laminar_station\n";
            auto last_laminar = std::find_if(profile.begin(), profile.end(),
                [&](const LaminarPoint& p) { return p.edge.s >= onset->edge.s; });
            if (last_laminar == profile.end()) throw std::runtime_error("Transition beyond laminar profile");
            if (last_laminar->edge.s > onset->edge.s) {
                profile.erase(last_laminar, profile.end());
                profile.push_back(*onset);
            } else profile.erase(last_laminar + 1, profile.end());
            auto first = std::lower_bound(edge.begin(), edge.end(), onset->edge.s,
                [](const EdgePoint& p, double s) { return p.s < s; });
            std::vector<EdgePoint> downstream;
            if (first == edge.end()) throw std::runtime_error("Transition beyond edge data");
            if (first->s > onset->edge.s) downstream.push_back(onset->edge);
            downstream.insert(downstream.end(), first, edge.end());
            if (downstream.size() >= 2)
                turbulent = head_march(downstream, re, onset->theta_over_c, initial_h, separation_h, closure, friction, turbulent_stop);
        }
        auto solve_done = std::chrono::steady_clock::now();
        if (profile.empty()) throw std::runtime_error("No valid laminar stations");
        std::size_t unavailable_laminar_thickness = 0;
        std::size_t unavailable_turbulent_thickness = 0;
        std::size_t negative_laminar_cf = 0;
        std::size_t shape_fit_extrapolated = 0;
        double maximum_extrapolated_lambda = 0;
        StagedOutput laminar_output(argv[3]);
        auto& out = laminar_output.stream();
        out << "x_over_c,s_over_c,ue_over_uinf,theta_over_c,lambda,h12,cf_local,delta_star_over_c,delta99_over_c,delta3_over_c,h32\n";
        out << std::setprecision(12);
        for (const auto& p : profile) {
            auto derived = laminar_profile_thickness(p.theta_over_c, p.h12);
            if (!std::isfinite(derived.h32)) ++unavailable_laminar_thickness;
            if (std::isfinite(p.cf_local) && p.cf_local < 0) ++negative_laminar_cf;
            if (laminar_model == "thwaites" && std::isfinite(p.h12) && p.lambda > .1) {
                ++shape_fit_extrapolated;
                maximum_extrapolated_lambda = std::max(maximum_extrapolated_lambda, p.lambda);
            }
            out << p.edge.x << ',' << p.edge.s << ',' << p.edge.velocity << ','
                << p.theta_over_c << ',' << p.lambda << ',' << p.h12 << ',' << p.cf_local << ','
                << p.theta_over_c*p.h12 << ',' << derived.delta99_over_c << ','
                << derived.delta3_over_c << ',' << derived.h32 << '\n';
        }
        laminar_output.finish();
        std::optional<StagedOutput> turbulent_output;
        if (onset || assumed_reattachment) {
            turbulent_output.emplace(std::string(argv[3]) + ".turbulent.csv");
            auto& turb_out = turbulent_output->stream();
            turb_out << "x_over_c,s_over_c,ue_over_uinf,theta_over_c,h12,cf_local,delta_star_over_c,delta99_over_c,delta3_over_c,h32\n";
            turb_out << std::setprecision(12);
            for (const auto& p : turbulent) {
                auto derived = turbulent_profile_thickness(p.theta_over_c, p.h12);
                if (!std::isfinite(derived.h32)) ++unavailable_turbulent_thickness;
                turb_out << p.edge.x << ',' << p.edge.s << ',' << p.edge.velocity << ','
                         << p.theta_over_c << ',' << p.h12 << ',' << p.cf_local << ','
                         << p.theta_over_c*p.h12 << ',' << derived.delta99_over_c << ','
                         << derived.delta3_over_c << ',' << derived.h32 << '\n';
            }
            turbulent_output->finish();
            if (onset) {
                std::cerr << "transition=" << (forced_trip ? "forced_trip" : transition_model)
                          << " x_over_c=" << onset->edge.x << " s_over_c=" << onset->edge.s
                          << " re_theta=" << re*onset->edge.velocity*onset->theta_over_c << '\n';
                if (!forced_trip && ags_event) {
                    const double end_s = ags_end_s_over_c(ags_event->point, re, ags_settings.tu_percent);
                    auto end = std::lower_bound(edge.begin(), edge.end(), end_s,
                        [](const EdgePoint& p, double s) { return p.s < s; });
                    std::cerr << "abu_ghannam_shaw tu_percent=" << ags_settings.tu_percent
                              << " lambda_rule=" << (ags_settings.use_history_extreme ? "history_extreme" : "local")
                              << " lambda_used=" << ags_event->lambda_used
                              << " re_theta_start_threshold=" << ags_event->re_theta_threshold
                              << " end_s_over_c=" << end_s
                              << " end_x_over_c=" << (end == edge.end() ? std::numeric_limits<double>::quiet_NaN() : end->x)
                              << " turbulent_restart=at_start_of_transition\n";
                    if (ags_event->lambda_clamped)
                        std::cerr << "warning=abu_ghannam_shaw_lambda_outside_fit_range_clamped_to_0.1\n";
                    if (ags_settings.tu_percent < 0.3 || ags_settings.tu_percent > 5)
                        std::cerr << "warning=abu_ghannam_shaw_tu_outside_paper_pressure_gradient_data_0.3_to_5_percent\n";
                }
            }
            std::cerr << "turbulent_initial_H12=" << initial_h << " turbulent_stations=" << turbulent.size()
                      << " closure=" << (closure == HeadClosure::course ? "course" : "piecewise")
                      << " separation_H12=";
            if (turbulent_stop == TurbulentStop::shape_proxy) std::cerr << separation_h;
            else std::cerr << "disabled";
            std::cerr << " turbulent_status="
                      << (turbulent.empty() ? "no_stations" :
                          (turbulent_stop == TurbulentStop::green_zero_shear && turbulent.back().cf_local == 0 ? "green_model_zero_shear" :
                           (turbulent_stop == TurbulentStop::shape_proxy && turbulent.back().h12 >= separation_h ? "separation_proxy" :
                            (turbulent.back().edge.s >= edge.back().s - 1e-10 ? "edge_data_end" : "zero_edge_velocity"))))
                      << " last_x_over_c=" << (turbulent.empty() ? 0 : turbulent.back().edge.x) << '\n';
            if (turbulent_stop == TurbulentStop::green_zero_shear)
                std::cerr << "warning=green_zero_shear_exploratory"
                          << " interpretation=closure_extrapolation_not_validated_separation\n";
            std::cerr << "turbulent_skin_friction="
                      << (friction == TurbulentFriction::green ? "green" : "ludwieg_tillmann") << '\n';
            if (friction == TurbulentFriction::green && !turbulent.empty()) {
                double min_re_theta = std::numeric_limits<double>::infinity();
                double max_re_theta = 0;
                std::size_t outside = 0;
                for (const auto& point : turbulent) {
                    const double rt = re*point.edge.velocity*point.theta_over_c;
                    min_re_theta = std::min(min_re_theta, rt);
                    max_re_theta = std::max(max_re_theta, rt);
                    if (rt < 5000 || rt > 500000) ++outside;
                }
                if (outside)
                    std::cerr << "warning=green_reference_fit_outside_5000_to_500000"
                              << " stations=" << outside << " min_re_theta=" << min_re_theta
                              << " max_re_theta=" << max_re_theta
                              << " interpretation=reference_fit_range_not_combined_model_validation\n";
            }
        } else {
            std::cerr << "transition=none_before_laminar_endpoint\n";
        }
        laminar_output.validate_destination();
        if (turbulent_output) turbulent_output->validate_destination();
        else StagedOutput::validate_path(std::string(argv[3]) + ".turbulent.csv");
        laminar_output.commit();
        if (turbulent_output) turbulent_output->commit();
        else {
            std::error_code error;
            std::filesystem::remove(std::string(argv[3]) + ".turbulent.csv", error);
            if (error) throw std::runtime_error("Cannot remove stale turbulent output: " + error.message());
        }
        if (!onset && !std::isfinite(profile.back().h12)) {
            double limit_h12 = laminar_model == "pohlhausen" ? pohlhausen_separation_shape() :
                                                               thwaites_attached_shape(-.09);
            std::cerr << "laminar_separation_attached_H12_limit=" << limit_h12
                      << " source=selected_closure_not_measurement\n";
            auto separated = mayle_short_bubble(profile.back(), re);
            auto horton = horton_reattachment(edge, profile.back(), separated.onset_s_over_c);
            if (horton) {
                std::cerr << "horton_diagnostic_reattachment_x_over_c=" << horton->edge.x
                          << " s_over_c=" << horton->edge.s
                          << " theta_over_c=" << horton->theta_over_c
                          << " external_flow_assumed_unperturbed=true\n";
            } else {
                std::cerr << "horton_diagnostic=no_supported_root\n";
            }
            std::cerr << "separated_transition_model=Mayle_short_bubble onset_s_over_c="
                      << separated.onset_s_over_c
                      << " completion_s_over_c=" << separated.completion_s_over_c
                      << " separation_re_theta=" << separated.re_theta_at_separation
                      << " reattachment=" << (assumed_reattachment ? (horton_restart ? "horton" : "assumed") : "unresolved") << '\n';
        }
        auto output_done = std::chrono::steady_clock::now();
        if (unavailable_laminar_thickness || unavailable_turbulent_thickness) {
            std::cerr << "derived_profile_unavailable laminar_stations=" << unavailable_laminar_thickness
                      << " turbulent_stations=" << unavailable_turbulent_thickness << '\n';
        }
        if (negative_laminar_cf) {
            std::cerr << "warning=negative_laminar_skin_friction_before_model_separation"
                      << " stations=" << negative_laminar_cf
                      << " interpretation=check_closure_and_event_criteria\n";
        }
        if (shape_fit_extrapolated) {
            std::cerr << "warning=thwaites_shape_fit_extrapolated_above_lambda_0.1"
                      << " stations=" << shape_fit_extrapolated
                      << " max_lambda=" << maximum_extrapolated_lambda << '\n';
        }
        auto milliseconds = [](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b-a).count();
        };
        std::cerr << "backend=cpu input=" << argv[1] << " re_chord=" << re
                  << " laminar_model=" << laminar_model
                  << " transition_model=" << transition_model
                  << " initial_theta_over_c=" << (initial_theta ? *initial_theta : 0.)
                  << " initial_theta_source=" << (initial_theta ? "user" : "model_startup")
                  << " max_step=" << max_step << " stations=" << profile.size()
                  << " final_x_over_c=" << profile.back().edge.x
                  << " final_lambda=" << profile.back().lambda
                  << " status=" << (onset ? "attached_transition" : (!std::isfinite(profile.back().h12) ? "laminar_separation" : "end_of_valid_input"))
                  << " input_ms=" << milliseconds(start, read_done)
                  << " solve_ms=" << milliseconds(read_done, solve_done)
                  << " output_and_derived_ms=" << milliseconds(solve_done, output_done)
                  << " total_ms=" << milliseconds(start, output_done) << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        if (argc >= 4)
            std::cerr << "warning=output_files_may_be_stale_or_partial"
                      << " use_only_after_successful_exit=true\n";
        return 1;
    }
}
