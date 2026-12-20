#pragma once

#include "particle.hpp"
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Geometry>

namespace mps::elastic {

class GradientCalculator {
public:
    GradientCalculator() = default;
    GradientCalculator(double& re);
    void calc(std::vector<Particle>& particles);

private:
    double re;
};

} // namespace mps::elastic
