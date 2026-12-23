#include "physics.hpp"

#include <algorithm>
#include <cstddef>
#include <random>
#include <utility>
#include <vector>

namespace gqmom_1d_droplet_evaporation_with_mc
{

qmomkit::PhaseSpaceVelocity evaporation_velocity()
{
    return [](double, const std::vector<double>&, std::vector<double>& velocities, std::size_t)
    { std::fill(velocities.begin(), velocities.end(), -evaporation_constant); };
}

qmomkit::QmomMomentSource injection_source()
{
    return [](double, const qmomkit::QmomSourceContext& context)
    {
        // The rate of m_k is J times the k-th raw moment of the injected gamma
        // distribution, which is the rate of m_(k-1) times theta (a + k - 1),
        // starting from J for m_0.
        std::vector<double> source(context.size());
        double rate = injection_rate;
        for (std::size_t order = 0; order < source.size(); ++order)
        {
            source[order] = rate;
            rate *= injected_scale * (injected_shape + static_cast<double>(order));
        }
        return qmomkit::QmomMomentRate{std::move(source)};
    };
}

qmomkit::monte_carlo::BirthCoordinateSampler injected_droplet_sampler()
{
    return [](std::mt19937_64& generator)
    {
        std::gamma_distribution<double> surface(injected_shape, injected_scale);
        return qmomkit::monte_carlo::Sample{surface(generator)};
    };
}

} // namespace gqmom_1d_droplet_evaporation_with_mc
