#include "gradient_calculator.hpp"
#include "weight.hpp"

namespace mps::elastic {

GradientCalculator::GradientCalculator(double& re){
    this->re  = re;
}

void GradientCalculator::calc(std::vector<Particle>& particles){
#pragma omp parallel for
    for (auto& pi : particles) {
        if(pi.type != ParticleType::Elastic)
            pi.gradient = Eigen::Vector3d::Zero();
        else{
            Eigen::Vector3d grad = Eigen::Vector3d::Zero();
            for (auto& ne : pi.neighbors){
                if (particles[ne.id].type == ParticleType::Ghost)
                    continue;
                if (particles[ne.id].type != ParticleType::Ghost){
                    Particle& pj = particles[ne.id];
                    // Symmetric (momentum-conserving) form, as for the pressure gradient in MPS:
                    // sum (phi_i + phi_j) r_ij w / r^2 -> (n0/d) grad(phi) inside the body.
                    // Halving it, as before, gave only half of the lambda grad(div u) term.
                    double dij = pi.divergence + pj.divergence;
                    grad += dij * (pj.position - pi.position) * weight(ne.initialdistance, re) / (ne.distance * ne.initialdistance);
                }
            }
            pi.gradient = grad;
        }
    }
}

} // namespace mps::elastic
