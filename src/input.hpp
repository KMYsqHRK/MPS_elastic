#pragma once

#include "common.hpp"
#include "particle.hpp"
#include "settings.hpp"

#include <vector>

namespace mps::elastic {

/**
 * @brief Represents the input data for MPS simulation.
 */
struct Input {
    Settings settings;               ///< Settings for the simulation
    std::vector<Particle> particles; ///< Initial particles arrangement in the simulation
    double startTime{};              ///< Start time of the simulation
};

} // namespace mps::elastic
