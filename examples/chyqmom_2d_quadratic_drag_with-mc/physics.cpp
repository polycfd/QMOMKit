#include "physics.hpp"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace chyqmom_2d_quadratic_drag
{

qmomkit::PhaseSpaceVelocity drag_and_gravity()
{
    return [](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t node = 0; node < coordinates.size() / dimensions; ++node)
        {
            const std::size_t first = node * dimensions;
            const double u = coordinates[first];
            const double v = coordinates[first + 1];
            const double speed = std::hypot(u, v);
            velocities[first] = -drag_factor * speed * u;
            velocities[first + 1] = (-drag_factor * speed * v) - gravity;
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
            const std::size_t i = order[0];
            const std::size_t j = order[1];
            if (i >= 2)
            {
                rate[entry] += dispersion_coefficient * static_cast<double>(i * (i - 1)) * moments.moment(qmomkit::MultiIndex{i - 2, j});
            }
            if (j >= 2)
            {
                rate[entry] += dispersion_coefficient * static_cast<double>(j * (j - 1)) * moments.moment(qmomkit::MultiIndex{i, j - 2});
            }
        }
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };
}

} // namespace chyqmom_2d_quadratic_drag
