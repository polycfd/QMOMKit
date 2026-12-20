#pragma once

#include "qmomkit/distributions.hpp"

#include <iosfwd>
#include <string_view>
#include <vector>

namespace cqmom_3d_catalyst_deactivation_drag_with_mc
{

/**
 * The moments all three runs print: the number density, the diameter moments
 * up to order 2, the velocity moments up to order 2, the coked-fraction
 * moments of orders 1 and 3, M[1,1,0] and M[1,0,1]. Every QMOMKit run evolves
 * all of them.
 */
[[nodiscard]] qmomkit::RawMomentRequest printed_moments();

/**
 * Prints the initial and final values of `printed_moments()` side by side. All
 * three runs use it, so their summaries line up for comparison.
 */
void print_moments(std::ostream& stream, std::string_view run, const std::vector<double>& initial_values, const std::vector<double>& final_values);

} // namespace cqmom_3d_catalyst_deactivation_drag_with_mc
