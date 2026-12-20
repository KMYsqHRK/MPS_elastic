#pragma once

#include "particle.hpp"
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Geometry>

namespace mps::elastic {

class StrainCalculator {
public:
    StrainCalculator() = default;
    StrainCalculator(double& re);
    void calc(std::vector<Particle>& particles);

private:
    double re;
};

} // namespace mps::elastic
