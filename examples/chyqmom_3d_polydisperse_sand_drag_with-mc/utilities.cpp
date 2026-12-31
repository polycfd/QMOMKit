#include "utilities.hpp"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <ostream>

namespace chyqmom_3d_polydisperse_sand_drag
{

namespace
{

// The mean diameter, the mean velocities, their standard deviations and the
// correlation coefficients from the moments of printed_moments(), in its order.
struct GrainStatistics
{
    double mean_diameter = 0.0;
    double mean_u = 0.0;
    double mean_v = 0.0;
    double standard_deviation_u = 0.0;
    double standard_deviation_v = 0.0;
    double correlation_u_v = 0.0;
    double correlation_d_u = 0.0;
    double correlation_d_v = 0.0;
};

GrainStatistics grain_statistics(const std::vector<double>& moments)
{
    const double number_density = moments[0];
    GrainStatistics statistics;
    statistics.mean_diameter = moments[1] / number_density;
    statistics.mean_u = moments[2] / number_density;
    statistics.mean_v = moments[3] / number_density;
    const double standard_deviation_d = std::sqrt((moments[4] / number_density) - (statistics.mean_diameter * statistics.mean_diameter));
    statistics.standard_deviation_u = std::sqrt((moments[5] / number_density) - (statistics.mean_u * statistics.mean_u));
    statistics.standard_deviation_v = std::sqrt((moments[7] / number_density) - (statistics.mean_v * statistics.mean_v));
    const double covariance_u_v = (moments[6] / number_density) - (statistics.mean_u * statistics.mean_v);
    const double covariance_d_u = (moments[8] / number_density) - (statistics.mean_diameter * statistics.mean_u);
    const double covariance_d_v = (moments[9] / number_density) - (statistics.mean_diameter * statistics.mean_v);
    statistics.correlation_u_v = covariance_u_v / (statistics.standard_deviation_u * statistics.standard_deviation_v);
    statistics.correlation_d_u = covariance_d_u / (standard_deviation_d * statistics.standard_deviation_u);
    statistics.correlation_d_v = covariance_d_v / (standard_deviation_d * statistics.standard_deviation_v);
    return statistics;
}

} // namespace

qmomkit::RawMomentRequest printed_moments()
{
    return {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2, 0, 0}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}}};
}

void print_summary(std::ostream& stream, const std::string_view run, const std::vector<double>& initial_moments,
                   const std::vector<double>& final_moments)
{
    const GrainStatistics at_start = grain_statistics(initial_moments);
    const GrainStatistics at_end = grain_statistics(final_moments);
    stream << run << ":\n";
    stream << "                          " << std::setw(14) << "initial" << std::setw(14) << "final" << '\n';
    stream << "  mean diameter in mm     " << std::setw(14) << 1.0e3 * at_start.mean_diameter << std::setw(14) << 1.0e3 * at_end.mean_diameter
           << '\n';
    stream << "  mean u in m/s           " << std::setw(14) << at_start.mean_u << std::setw(14) << at_end.mean_u << '\n';
    stream << "  mean v in m/s           " << std::setw(14) << at_start.mean_v << std::setw(14) << at_end.mean_v << '\n';
    stream << "  std. dev. of u in m/s   " << std::setw(14) << at_start.standard_deviation_u << std::setw(14) << at_end.standard_deviation_u << '\n';
    stream << "  std. dev. of v in m/s   " << std::setw(14) << at_start.standard_deviation_v << std::setw(14) << at_end.standard_deviation_v << '\n';
    stream << "  correlation of u, v     " << std::setw(14) << at_start.correlation_u_v << std::setw(14) << at_end.correlation_u_v << '\n';
    stream << "  correlation of d, u     " << std::setw(14) << at_start.correlation_d_u << std::setw(14) << at_end.correlation_d_u << '\n';
    stream << "  correlation of d, v     " << std::setw(14) << at_start.correlation_d_v << std::setw(14) << at_end.correlation_d_v << '\n';
    stream << "  raw moments M[k,i,j] of d^k u^i v^j in SI units:\n";
    const qmomkit::RawMomentRequest request = printed_moments();
    for (std::size_t entry = 0; entry < request.indices.size(); ++entry)
    {
        const qmomkit::MultiIndex& order = request.indices[entry];
        stream << "  M[" << order[0] << ',' << order[1] << ',' << order[2] << "]              " << std::setw(14) << initial_moments[entry]
               << std::setw(14) << final_moments[entry] << '\n';
    }
}

} // namespace chyqmom_3d_polydisperse_sand_drag
