#pragma once
#include "../geometry/edge.hpp"
#include <vector>

enum class HeadClosure { course, piecewise };
enum class TurbulentFriction { ludwieg_tillmann, green };
enum class TurbulentStop { shape_proxy, green_zero_shear };

struct TurbulentPoint {
    EdgePoint edge;
    double theta_over_c;
    double h12;
    double cf_local;
};

std::vector<TurbulentPoint> head_march(const std::vector<EdgePoint>& edge,
                                        double reynolds, double theta_initial,
                                        double shape_initial,
                                        double separation_shape = 2.0,
                                        HeadClosure closure = HeadClosure::course,
                                        TurbulentFriction friction = TurbulentFriction::ludwieg_tillmann,
                                        TurbulentStop stop = TurbulentStop::shape_proxy);
