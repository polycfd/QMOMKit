#pragma once

#include "qmomkit/distributions.hpp"

#include <iosfwd>
#include <string_view>
#include <vector>

namespace chyqmom_2d_quadratic_drag
{

/**
 * The moments every run prints, the ten moments that CHyQMOM reads: M[0,0],
 * the moments of u and of v up to order 4, and M[1,1].
 */
[[nodiscard]] qmomkit::RawMomentRequest printed_moments();

/**
 * Prints the mean velocities, their standard deviations and their correlation
 * coefficient, and the moments of `printed_moments()`, at the start and at the
 * end of a run. Every run uses it, so their summaries line up for comparison.
 */
void print_summary(std::ostream& stream, std::string_view run, const std::vector<double>& initial_moments, const std::vector<double>& final_moments);

} // namespace chyqmom_2d_quadratic_drag
