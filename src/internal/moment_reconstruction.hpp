#pragma once

#include "qmomkit/cqmom.hpp"

#include <vector>

namespace qmomkit::internal
{

// Reconstruct moments for QMOMKit-owned CqmomState construction and evolution. The
// supplied layout is assumed to be the already validated fixed layout for the
// quadrature hierarchy; the implementation still checks quadrature storage and
// generated finite values.
[[nodiscard]] CqmomMomentData reconstruct_trusted_cqmom_moments(const CqmomQuadrature& quadrature, const CqmomMomentLayout& layout);
// Returns only the values, for a caller that already holds the layout.
[[nodiscard]] std::vector<double> reconstruct_trusted_cqmom_moment_values(const CqmomQuadrature& quadrature, const CqmomMomentLayout& layout);

} // namespace qmomkit::internal
