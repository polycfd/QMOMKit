#include "physics.hpp"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace chyqmom_3d_polydisperse_sand_drag
{

double drag_factor(const double diameter)
{
    return 3.0 * air_density * drag_coefficient / (4.0 * grain_density * diameter);
}

qmomkit::PhaseSpaceVelocity drag_and_gravity()
{
    return [](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t node = 0; node < coordinates.size() / dimensions; ++node)
        {
            const std::size_t first = node * dimensions;
            const double diameter = coordinates[first];
            const double u = coordinates[first + 1];
            const double v = coordinates[first + 2];
            const double drag = drag_factor(diameter) * std::hypot(u, v);
            velocities[first] = 0.0;
            velocities[first + 1] = -drag * u;
            velocities[first + 2] = (-drag * v) - gravity;
        }
    };
}

qmomkit::CqmomMomentSource dispersion_source()
{
    return [](double, const qmomkit::CqmomSourceContext& moments)
    {
        std::vector<double> rate(moments.size(), 0.0);
        for (std::size_t entry = 0; entry < moments.size(); ++entry)
        {
            const qmomkit::MultiIndexView order = moments.index(entry);
            const std::size_t k = order[0];
            const std::size_t i = order[1];
            const std::size_t j = order[2];
            if (i >= 2)
            {
                rate[entry] += dispersion_coefficient * static_cast<double>(i * (i - 1)) * moments.moment(qmomkit::MultiIndex{k, i - 2, j});
            }
            if (j >= 2)
            {
                rate[entry] += dispersion_coefficient * static_cast<double>(j * (j - 1)) * moments.moment(qmomkit::MultiIndex{k, i, j - 2});
            }
        }
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };
}

} // namespace chyqmom_3d_polydisperse_sand_drag
