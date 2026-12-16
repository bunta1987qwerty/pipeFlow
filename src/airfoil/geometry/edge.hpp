#pragma once

#include <string>
#include <vector>

struct EdgePoint {
    double x;
    double s;
    double velocity;
};

std::vector<EdgePoint> read_edge_csv(const std::string& path);
