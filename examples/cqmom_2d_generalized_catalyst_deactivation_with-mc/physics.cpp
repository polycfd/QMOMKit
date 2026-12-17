#include "physics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
{

double effectiveness_factor(const double diameter)
{
    const double modulus = thiele_modulus * diameter;
    return 3.0 / modulus * (1.0 / std::tanh(modulus) - 1.0 / modulus);
}

qmomkit::PhaseSpaceVelocity coking_velocity()
{
    return [](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t node = 0; node < coordinates.size() / dimensions; ++node)
        {
            const std::size_t first = node * dimensions;
            const double diameter = coordinates[first];
            const double coked_fraction = coordinates[first + 1];
            velocities[first] = 0.0;
            velocities[first + 1] = coking_rate * effectiveness_factor(diameter) * (1.0 - coked_fraction);
        }
    };
}

double removal_frequency(const double coked_fraction)
{
    return removal_coefficient * std::max(0.0, coked_fraction - critical_fraction);
}

qmomkit::CqmomMomentSource removal_source()
{
    return [](double, const qmomkit::CqmomSourceContext& moments)
    {
        std::vector<double> rate(moments.size(), 0.0);
        // A particle of coked fraction theta leaves at the frequency g(theta), so
        // a node of weight w adds -g(theta) w d^k theta^l to dM[k,l]/dt. g is zero
        // below the critical fraction, so the rate is not closed in the moments.
        // Summing over the terminal nodes of the current stage quadrature closes
        // it.
        moments.for_each_terminal_node(
            [&](const double weight, const std::vector<double>& coordinates)
            {
                const double diameter = coordinates[0];
                const double coked_fraction = coordinates[1];
                const double removal = removal_frequency(coked_fraction) * weight;
                for (std::size_t entry = 0; entry < moments.size(); ++entry)
                {
                    const qmomkit::MultiIndexView order = moments.index(entry);
                    rate[entry] -= removal * std::pow(diameter, static_cast<int>(order[0])) * std::pow(coked_fraction, static_cast<int>(order[1]));
                }
            });
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };
}

void apply_removal(qmomkit::monte_carlo::Ensemble& particles, const double step_size, std::mt19937_64& generator)
{
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    qmomkit::monte_carlo::Ensemble remaining;
    remaining.reserve(particles.size());
    for (const qmomkit::monte_carlo::Sample& particle : particles)
    {
        // Particles below the critical fraction have zero frequency and stay.
        const double frequency = removal_frequency(particle[1]);
        if (frequency > 0.0 && uniform(generator) < 1.0 - std::exp(-frequency * step_size))
        {
            continue;
        }
        remaining.push_back(particle);
    }
    particles = std::move(remaining);
}

} // namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
