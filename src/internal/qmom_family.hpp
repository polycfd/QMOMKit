#pragma once

#include "checked_size.hpp"
#include "qmomkit/phase_space_hierarchy.hpp"
#include "qmomkit/qmom.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace qmomkit::internal
{

// The moments m_0, ..., m_{M-1} a reconstruction with node count N reads:
// M = 2N for the classical family and 2N + 1 for the hyperbolic, generalized
// and chyqmom ones. The count is empty when M does not fit in std::size_t.
// 2N is even, so 2N + 1 fits once 2N does.
[[nodiscard]] inline std::optional<std::size_t> qmom_required_moment_count(const std::size_t node_count, const QmomFamily family)
{
    const std::optional<std::size_t> even_moment_count = checked_size_multiply(2, node_count);
    if (!even_moment_count.has_value())
    {
        return std::nullopt;
    }
    switch (family)
    {
    case QmomFamily::classical:
        return even_moment_count;
    case QmomFamily::hyperbolic:
    case QmomFamily::generalized:
    case QmomFamily::chyqmom:
        return *even_moment_count + 1;
    }
    return even_moment_count;
}

// Whether a continuation of the generalized family takes abscissa bounds as its
// support: the gamma, lognormal and beta continuations do, the normal
// continuation does not.
[[nodiscard]] inline bool takes_abscissa_bounds(const GeneralizedContinuation continuation)
{
    return continuation == GeneralizedContinuation::gamma || continuation == GeneralizedContinuation::lognormal ||
           continuation == GeneralizedContinuation::beta;
}

// The support of a continuation that takes abscissa bounds, when none are
// given: [0, 1] for beta, and [0, the largest double] for gamma and lognormal.
[[nodiscard]] inline AbscissaBounds default_continuation_support(const GeneralizedContinuation continuation)
{
    return continuation == GeneralizedContinuation::beta ? AbscissaBounds{0.0, 1.0} : AbscissaBounds{0.0, std::numeric_limits<double>::max()};
}

// Why a case with the given absorbing switch, abscissa bounds and options
// cannot create a state, or nullptr when it can. The boundary is the lower
// abscissa bound, so the case needs abscissa bounds, and removing nodes lowers
// the node count, which only adaptive node counts allow. The parser checks a
// file with it before the case exists.
[[nodiscard]] inline const char* absorbing_lower_error(const bool absorbing_lower, const std::optional<AbscissaBounds>& abscissa_bounds,
                                                       const QmomOptions& options)
{
    if (!absorbing_lower)
    {
        return nullptr;
    }
    if (!abscissa_bounds.has_value())
    {
        return "An absorbing lower boundary requires abscissa bounds.";
    }
    if (!options.adaptive)
    {
        return "An absorbing lower boundary requires adaptive node counts.";
    }
    return nullptr;
}

// Why the chyqmom coordinates of a CQMOM hierarchy with the given families,
// node counts and conditioning order break the rules of CHyQMOM, or nullptr
// when they follow them or when there are none. The families hold one entry
// per node count, or none, and the conditioning order is a permutation of the
// phase-space dimensions. The chyqmom coordinates, which CHyQMOM reconstructs
// together (Fox, Laurent & Vie 2018, section 4; Patel, Desjardins & Fox 2019,
// section 4.1), are two or three, each with node count 2, that is moments to
// fourth order and three nodes per direction. They are the last coordinates in
// conditioning order, and every coordinate before them is classical, so that
// the conditional solve of the last classical coordinate gives each of its
// nodes the moments that CHyQMOM reads. The parser checks a file with it
// before the hierarchy exists.
[[nodiscard]] inline const char* chyqmom_block_error(const HierarchyFamilies& families, const std::vector<std::size_t>& node_counts,
                                                     const std::vector<std::size_t>& conditioning_order)
{
    std::size_t block_size = 0;
    for (std::size_t dimension = 0; dimension < families.coordinates.size(); ++dimension)
    {
        if (families.coordinates[dimension].family != QmomFamily::chyqmom)
        {
            continue;
        }
        if (node_counts[dimension] != 2)
        {
            return "The node count of a chyqmom coordinate must be 2.";
        }
        ++block_size;
    }
    if (block_size != 0 && block_size != 2 && block_size != 3)
    {
        return "A CQMOM hierarchy must have two or three chyqmom coordinates or none.";
    }
    if (block_size == 0)
    {
        return nullptr;
    }
    const std::size_t first_chyqmom_level = conditioning_order.size() - block_size;
    for (std::size_t level = first_chyqmom_level; level < conditioning_order.size(); ++level)
    {
        if (families.coordinates[conditioning_order[level]].family != QmomFamily::chyqmom)
        {
            return "The chyqmom coordinates must be the last coordinates in conditioning order.";
        }
    }
    for (std::size_t level = 0; level < first_chyqmom_level; ++level)
    {
        if (families.coordinates[conditioning_order[level]].family != QmomFamily::classical)
        {
            return "The coordinates before the chyqmom coordinates must be classical.";
        }
    }
    return nullptr;
}

// Why a CQMOM hierarchy with the given families cannot be reconstructed with
// the given adaptivity, or nullptr when it can. A branch of a chyqmom
// coordinate holds one to three nodes, as its moments or statistics allow, and
// only adaptive node counts let the branches of a hierarchy hold different
// numbers of nodes. The parser checks a file with it before the case exists.
[[nodiscard]] inline const char* chyqmom_error(const HierarchyFamilies& families, const bool adaptive)
{
    const bool has_chyqmom_coordinates = std::any_of(families.coordinates.begin(), families.coordinates.end(),
                                                     [](const CoordinateFamily& coordinate) { return coordinate.family == QmomFamily::chyqmom; });
    if (has_chyqmom_coordinates && !adaptive)
    {
        return "The chyqmom family requires adaptive node counts.";
    }
    return nullptr;
}

// The node count, options, abscissa bounds, family and settings of the
// generalized family of one reconstruction of the evolution: the family's full
// quadrature or a reduced quadrature with a given base node count.
struct QmomReconstructionRequest
{
    std::size_t node_count = 0;
    QmomOptions options;
    std::optional<AbscissaBounds> abscissa_bounds;
    QmomFamily family = QmomFamily::classical;
    GeneralizedOptions generalized{};
};

// Reconstructs the quadrature of a request, as compute_qmom(...) does for a
// case.
[[nodiscard]] QmomResult compute_qmom(const MomentSet& moments, const QmomReconstructionRequest& request);

// Reconstructs the quadrature of a growth trial of the evolution, which
// accepts only request.node_count as the base node count. The generalized
// family then makes a single attempt at that count: where the moments give
// fewer base nodes, or where the nodes at that count lie outside the abscissa
// bounds, it returns not_realizable instead of continuing a smaller base node
// count. The classical and hyperbolic families reconstruct as compute_qmom(...)
// does.
[[nodiscard]] QmomResult compute_qmom_growth_trial(const MomentSet& moments, const QmomReconstructionRequest& request);

} // namespace qmomkit::internal
