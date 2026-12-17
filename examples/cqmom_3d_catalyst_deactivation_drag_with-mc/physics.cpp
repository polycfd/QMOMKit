#include "physics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace cqmom_3d_catalyst_deactivation_drag_with_mc
{

double effectiveness_factor(const double diameter)
{
    const double modulus = thiele_modulus * diameter;
    return 3.0 / modulus * (1.0 / std::tanh(modulus) - 1.0 / modulus);
}

double drag_time(const double diameter)
{
    return drag_time_scale * diameter * diameter;
}

double dispersion_coefficient(const double diameter)
{
    return turbulent_velocity_scale * turbulent_velocity_scale / drag_time(diameter);
}

qmomkit::PhaseSpaceVelocity coking_and_drag_velocity()
{
    return [](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t node = 0; node < coordinates.size() / dimensions; ++node)
        {
            const std::size_t first = node * dimensions;
            const double diameter = coordinates[first];
            const double velocity = coordinates[first + 1];
            const double coked_fraction = coordinates[first + 2];
            velocities[first] = 0.0;
            velocities[first + 1] = (gas_velocity - velocity) / drag_time(diameter);
            velocities[first + 2] = coking_rate * effectiveness_factor(diameter) * (1.0 - coked_fraction);
        }
    };
}

double removal_frequency(const double coked_fraction)
{
    return removal_coefficient * std::max(0.0, coked_fraction - critical_fraction);
}

qmomkit::CqmomMomentSource removal_and_dispersion_source()
{
    return [](double, const qmomkit::CqmomSourceContext& moments)
    {
        std::vector<double> rate(moments.size(), 0.0);
        // A particle of coked fraction theta leaves at the frequency g(theta), so
        // a node of weight w adds -g(theta) w d^k u^m theta^l to dM[k,m,l]/dt. The
        // dispersion, a velocity diffusion with coefficient D(d), adds
        // m (m - 1) D(d) w d^k u^(m-2) theta^l. g is zero below the critical
        // fraction and D is not a polynomial in d, so neither rate is closed in
        // the moments. Summing over the terminal nodes of the current stage
        // quadrature closes them.
        moments.for_each_terminal_node(
            [&](const double weight, const std::vector<double>& coordinates)
            {
                const double diameter = coordinates[0];
                const double velocity = coordinates[1];
                const double coked_fraction = coordinates[2];
                const double removal = removal_frequency(coked_fraction) * weight;
                const double diffusion = dispersion_coefficient(diameter) * weight;
                for (std::size_t entry = 0; entry < moments.size(); ++entry)
                {
                    const qmomkit::MultiIndexView order = moments.index(entry);
                    const int k = static_cast<int>(order[0]);
                    const int m = static_cast<int>(order[1]);
                    const int l = static_cast<int>(order[2]);
                    const double diameter_and_fraction = std::pow(diameter, k) * std::pow(coked_fraction, l);
                    rate[entry] -= removal * diameter_and_fraction * std::pow(velocity, m);
                    if (m >= 2)
                    {
                        rate[entry] += static_cast<double>(m * (m - 1)) * diffusion * diameter_and_fraction * std::pow(velocity, m - 2);
                    }
                }
            });
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };
}

void apply_dispersion(qmomkit::monte_carlo::Ensemble& particles, const double step_size, std::mt19937_64& generator)
{
    std::normal_distribution<double> standard_normal(0.0, 1.0);
    for (qmomkit::monte_carlo::Sample& particle : particles)
    {
        particle[1] += std::sqrt(2.0 * dispersion_coefficient(particle[0]) * step_size) * standard_normal(generator);
    }
}

void apply_removal(qmomkit::monte_carlo::Ensemble& particles, const double step_size, std::mt19937_64& generator)
{
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    qmomkit::monte_carlo::Ensemble remaining;
    remaining.reserve(particles.size());
    for (const qmomkit::monte_carlo::Sample& particle : particles)
    {
        // Particles below the critical fraction have zero frequency and stay.
        const double frequency = removal_frequency(particle[2]);
        if (frequency > 0.0 && uniform(generator) < 1.0 - std::exp(-frequency * step_size))
        {
            continue;
        }
        remaining.push_back(particle);
    }
    particles = std::move(remaining);
}

} // namespace cqmom_3d_catalyst_deactivation_drag_with_mc
