#pragma once

#include "qmomkit/distributions.hpp"

#include <iosfwd>
#include <string_view>
#include <vector>

namespace chyqmom_3d_polydisperse_sand_drag
{

/**
 * The moments every run prints: M[0,0,0], the first moments of d, u and v,
 * the second moments of d, u and v, and the mixed second moments M[0,1,1],
 * M[1,1,0] and M[1,0,1].
 */
[[nodiscard]] qmomkit::RawMomentRequest printed_moments();

/**
 * Prints the mean diameter, the mean velocities, their standard deviations,
 * the correlation coefficient of u and v and the correlation coefficients of
 * the diameter with u and with v, and the moments of `printed_moments()`, at
 * the start and at the end of a run. Every run uses it, so their summaries
 * line up for comparison.
 */
void print_summary(std::ostream& stream, std::string_view run, const std::vector<double>& initial_moments, const std::vector<double>& final_moments);

} // namespace chyqmom_3d_polydisperse_sand_drag
