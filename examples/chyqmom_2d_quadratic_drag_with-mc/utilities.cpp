#include "utilities.hpp"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <ostream>

namespace chyqmom_2d_quadratic_drag
{

namespace
{

// The mean velocities, their standard deviations and their correlation
// coefficient from the moments of printed_moments(), in its order.
struct VelocityStatistics
{
    double mean_u = 0.0;
    double mean_v = 0.0;
    double standard_deviation_u = 0.0;
    double standard_deviation_v = 0.0;
    double correlation = 0.0;
};

VelocityStatistics velocity_statistics(const std::vector<double>& moments)
{
    const double number_density = moments[0];
    VelocityStatistics statistics;
    statistics.mean_u = moments[1] / number_density;
    statistics.mean_v = moments[2] / number_density;
    const double variance_u = (moments[3] / number_density) - (statistics.mean_u * statistics.mean_u);
    const double variance_v = (moments[5] / number_density) - (statistics.mean_v * statistics.mean_v);
    const double covariance = (moments[4] / number_density) - (statistics.mean_u * statistics.mean_v);
    statistics.standard_deviation_u = std::sqrt(variance_u);
    statistics.standard_deviation_v = std::sqrt(variance_v);
    statistics.correlation = covariance / (statistics.standard_deviation_u * statistics.standard_deviation_v);
    return statistics;
}

} // namespace

qmomkit::RawMomentRequest printed_moments()
{
    return {{{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}, {3, 0}, {0, 3}, {4, 0}, {0, 4}}};
}

void print_summary(std::ostream& stream, const std::string_view run, const std::vector<double>& initial_moments,
                   const std::vector<double>& final_moments)
{
    const VelocityStatistics at_start = velocity_statistics(initial_moments);
    const VelocityStatistics at_end = velocity_statistics(final_moments);
    stream << run << ":\n";
    stream << "                        " << std::setw(14) << "initial" << std::setw(14) << "final" << '\n';
    stream << "  mean u in m/s         " << std::setw(14) << at_start.mean_u << std::setw(14) << at_end.mean_u << '\n';
    stream << "  mean v in m/s         " << std::setw(14) << at_start.mean_v << std::setw(14) << at_end.mean_v << '\n';
    stream << "  std. dev. of u in m/s " << std::setw(14) << at_start.standard_deviation_u << std::setw(14) << at_end.standard_deviation_u << '\n';
    stream << "  std. dev. of v in m/s " << std::setw(14) << at_start.standard_deviation_v << std::setw(14) << at_end.standard_deviation_v << '\n';
    stream << "  correlation of u, v   " << std::setw(14) << at_start.correlation << std::setw(14) << at_end.correlation << '\n';
    stream << "  raw moments M[i,j] of u^i v^j in SI units:\n";
    const qmomkit::RawMomentRequest request = printed_moments();
    for (std::size_t entry = 0; entry < request.indices.size(); ++entry)
    {
        const qmomkit::MultiIndex& order = request.indices[entry];
        stream << "  M[" << order[0] << ',' << order[1] << "]                " << std::setw(14) << initial_moments[entry] << std::setw(14)
               << final_moments[entry] << '\n';
    }
}

} // namespace chyqmom_2d_quadratic_drag
