#pragma once

#include "checked_size.hpp"
#include "numeric_utils.hpp"
#include "qmomkit/cqmom.hpp"
#include "qmomkit/moment_source.hpp"
#include "qmomkit/multi_index.hpp"

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace qmomkit::internal
{

[[nodiscard]] inline bool cqmom_required_moment_extents_representable(const PhaseSpaceHierarchy& hierarchy) noexcept
{
    for (const std::size_t node_count : hierarchy.node_counts())
    {
        if (!checked_size_multiply(node_count, 2).has_value())
        {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline std::optional<std::size_t> raw_moment_tensor_value_count(const std::vector<std::size_t>& extents)
{
    std::size_t value_count = 1;
    for (const std::size_t extent : extents)
    {
        if (extent == 0 || value_count > std::numeric_limits<std::size_t>::max() / extent)
        {
            return std::nullopt;
        }
        value_count *= extent;
    }
    return value_count;
}

// The messages of the checks below are string literals, so a check that passes
// builds no string. A message becomes a std::string only when a check throws.
struct CqmomMomentDataValidationMessages
{
    const char* fixed_layout;
    const char* value_count;
    const char* finite_values;
};

struct CqmomQuadratureStorageValidationMessages
{
    const char* empty_weights;
    const char* abscissa_rows;
    const char* abscissa_node_count;
    const char* finite_weights;
    const char* finite_abscissas;
};

struct CqmomMomentRateValidationMessages
{
    const char* value_count;
    const char* finite_values;
};

// The family of one coordinate of a hierarchy, whose families are empty when
// every coordinate is classical.
[[nodiscard]] inline QmomFamily coordinate_family(const PhaseSpaceHierarchy& hierarchy, const std::size_t dimension)
{
    const std::vector<CoordinateFamily>& coordinates = hierarchy.families().coordinates;
    return coordinates.empty() ? QmomFamily::classical : coordinates[dimension].family;
}

// Two hierarchies are the same when their node counts, their conditioning
// orders and the families of their coordinates are equal, and for a
// generalized coordinate its node count N_G, its continuation and, with the
// normal continuation, its nu. The families of a
// hierarchy are empty exactly when every coordinate is classical, so families
// of different sizes differ in a family. Every check that compares hierarchies
// goes through this function.
[[nodiscard]] inline bool same_hierarchy(const PhaseSpaceHierarchy& lhs, const PhaseSpaceHierarchy& rhs)
{
    if (lhs.node_counts() != rhs.node_counts() || lhs.conditioning_order() != rhs.conditioning_order())
    {
        return false;
    }
    const std::vector<CoordinateFamily>& lhs_families = lhs.families().coordinates;
    const std::vector<CoordinateFamily>& rhs_families = rhs.families().coordinates;
    if (lhs_families.size() != rhs_families.size())
    {
        return false;
    }
    for (std::size_t dimension = 0; dimension < lhs_families.size(); ++dimension)
    {
        if (lhs_families[dimension].family != rhs_families[dimension].family)
        {
            return false;
        }
        // The settings of the generalized family fix the quadrature of a
        // generalized coordinate, and other families ignore them. Only the
        // normal continuation reads nu.
        const GeneralizedOptions& lhs_options = lhs_families[dimension].generalized_options;
        const GeneralizedOptions& rhs_options = rhs_families[dimension].generalized_options;
        if (lhs_families[dimension].family == QmomFamily::generalized &&
            (lhs_options.node_count != rhs_options.node_count || lhs_options.continuation != rhs_options.continuation ||
             (lhs_options.continuation == GeneralizedContinuation::normal && lhs_options.nu != rhs_options.nu)))
        {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool same_cqmom_layout(const CqmomMomentLayout& lhs, const CqmomMomentLayout& rhs)
{
    return same_hierarchy(lhs.hierarchy, rhs.hierarchy) && lhs.required_indices == rhs.required_indices;
}

[[nodiscard]] inline bool multi_index_within_extents(const MultiIndexView index, const std::vector<std::size_t>& extents)
{
    if (index.size() != extents.size())
    {
        return false;
    }
    for (std::size_t axis = 0; axis < extents.size(); ++axis)
    {
        if (index[axis] >= extents[axis])
        {
            return false;
        }
    }
    return true;
}

inline void validate_cqmom_moment_layout_matches_expected(const CqmomMomentLayout& layout, const CqmomMomentLayout& expected_layout,
                                                          const char* const message)
{
    if (!same_hierarchy(layout.hierarchy, expected_layout.hierarchy) || layout.required_indices != expected_layout.required_indices)
    {
        throw std::invalid_argument(message);
    }
}

inline void validate_fixed_cqmom_moment_layout(const CqmomMomentLayout& layout, const char* const message)
{
    const CqmomMomentLayout expected_layout = create_cqmom_moment_layout(layout.hierarchy);
    validate_cqmom_moment_layout_matches_expected(layout, expected_layout, message);
}

inline void validate_cqmom_moment_values_match_layout(const CqmomMomentData& moments, const CqmomMomentDataValidationMessages& messages)
{
    if (moments.values.size() != moments.layout.required_indices.size())
    {
        throw std::invalid_argument(messages.value_count);
    }
    if (!all_finite(moments.values))
    {
        throw std::invalid_argument(messages.finite_values);
    }
}

inline void validate_fixed_cqmom_moment_data(const CqmomMomentData& moments, const CqmomMomentDataValidationMessages& messages)
{
    validate_fixed_cqmom_moment_layout(moments.layout, messages.fixed_layout);
    validate_cqmom_moment_values_match_layout(moments, messages);
}

inline void validate_cqmom_moment_data_matches_hierarchy(const CqmomMomentData& moments, const PhaseSpaceHierarchy& hierarchy,
                                                         const CqmomMomentDataValidationMessages& messages)
{
    const CqmomMomentLayout expected_layout = create_cqmom_moment_layout(hierarchy);
    validate_cqmom_moment_layout_matches_expected(moments.layout, expected_layout, messages.fixed_layout);
    validate_cqmom_moment_values_match_layout(moments, messages);
}

inline void validate_cqmom_quadrature_storage(const CqmomQuadrature& quadrature, const CqmomQuadratureStorageValidationMessages& messages)
{
    if (quadrature.weights().empty())
    {
        throw std::invalid_argument(messages.empty_weights);
    }
    if (quadrature.abscissas().size() != quadrature.number_of_dimensions())
    {
        throw std::invalid_argument(messages.abscissa_rows);
    }
    for (const std::vector<double>& dimension_abscissas : quadrature.abscissas())
    {
        if (dimension_abscissas.size() != quadrature.weights().size())
        {
            throw std::invalid_argument(messages.abscissa_node_count);
        }
    }
    if (!all_finite(quadrature.weights()))
    {
        throw std::invalid_argument(messages.finite_weights);
    }
    for (const std::vector<double>& dimension_abscissas : quadrature.abscissas())
    {
        if (!all_finite(dimension_abscissas))
        {
            throw std::invalid_argument(messages.finite_abscissas);
        }
    }
}

inline void validate_cqmom_moment_rate(const CqmomMomentRate& rate, const std::size_t expected_size,
                                       const CqmomMomentRateValidationMessages& messages)
{
    if (rate.values.size() != expected_size)
    {
        throw std::invalid_argument(messages.value_count);
    }
    if (!all_finite(rate.values))
    {
        throw std::invalid_argument(messages.finite_values);
    }
}

} // namespace qmomkit::internal
