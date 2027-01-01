#include "internal/recursive_quadrature.hpp"

#include "internal/bounded_quadrature.hpp"
#include "internal/checked_size.hpp"
#include "internal/coordinate_scales.hpp"
#include "internal/cqmom_validation.hpp"
#include "internal/generalized_quadrature.hpp"
#include "internal/householder_qr.hpp"
#include "internal/hyperbolic_quadrature.hpp"
#include "internal/linear_algebra.hpp"
#include "internal/numeric_utils.hpp"
#include "internal/performance.hpp"
#include "internal/qmom_family.hpp"
#include "internal/vandermonde.hpp"
#include "qmomkit/distributions.hpp"
#include "qmomkit/moment_set.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace qmomkit
{
namespace internal
{

namespace
{

// The number of parent orders in the mixed moments that the children of a
// coordinate need. For a classical or hyperbolic coordinate, it is one per node
// of the coordinate's largest quadrature, so that the conditional system at
// those nodes is square. That is the node count n of a classical coordinate,
// and n + 1 for a hyperbolic one, whose children need the parent order n as
// well. GCQMOM conditions the children of a generalized coordinate through the
// classical quadrature on which its GQMOM quadrature rests, of at most n
// nodes, so it uses the joint moments of classical CQMOM, and a branch with
// base node count k < n uses the parent orders below k. CHyQMOM computes the
// statistics of the next chyqmom coordinate from the moments of the CHyQMOM
// block, so the children of a chyqmom coordinate need no parent orders.
[[nodiscard]] std::size_t mixed_parent_order_count(const PhaseSpaceHierarchy& hierarchy, const std::size_t dimension)
{
    switch (coordinate_family(hierarchy, dimension))
    {
    case QmomFamily::classical:
    case QmomFamily::generalized:
        return hierarchy.node_counts()[dimension];
    case QmomFamily::hyperbolic:
        return hierarchy.node_counts()[dimension] + 1;
    case QmomFamily::chyqmom:
        return 0;
    }
    return hierarchy.node_counts()[dimension];
}

[[nodiscard]] std::shared_ptr<const BranchMomentLayout> create_ordered_root_layout(const CqmomMomentLayout& layout, const bool adaptive_branch_counts)
{
    const PhaseSpaceHierarchy& hierarchy = layout.hierarchy;
    const std::vector<std::size_t> moment_extents = hierarchy.moment_extents();
    std::vector<std::size_t> ordered_extents;
    ordered_extents.reserve(hierarchy.number_of_dimensions());
    std::vector<MultiIndex> ordered_indices;
    ordered_indices.reserve(layout.required_indices.size());
    std::vector<std::size_t> ordered_parent_order_counts;
    ordered_parent_order_counts.reserve(hierarchy.number_of_dimensions());
    for (const std::size_t dimension : hierarchy.conditioning_order())
    {
        ordered_extents.push_back(moment_extents[dimension]);
        ordered_parent_order_counts.push_back(mixed_parent_order_count(hierarchy, dimension));
    }

    // Branch-local layouts are ordered by conditioning level. Raw/global
    // moment storage remains in phase-space dimension order.
    for (const MultiIndexView phase_space_index : layout.required_indices)
    {
        MultiIndex ordered_index(hierarchy.number_of_dimensions(), 0);
        for (std::size_t axis = 0; axis < hierarchy.number_of_dimensions(); ++axis)
        {
            ordered_index[axis] = phase_space_index[hierarchy.conditioning_order()[axis]];
        }
        ordered_indices.push_back(std::move(ordered_index));
    }
    return create_branch_moment_layout(std::move(ordered_extents), std::move(ordered_indices), adaptive_branch_counts, ordered_parent_order_counts);
}

// Mixed-radix code of a multi-index over `bounds`, or nullopt when the index
// does not fit. Deliberately does not reuse `flatten_multi_index`, which throws
// its own out_of_range for an out-of-range component; callers here need to tell
// "absent" apart from "malformed" and to keep their own error text.
[[nodiscard]] std::optional<std::size_t> multi_index_code(const MultiIndex& index, const std::vector<std::size_t>& bounds)
{
    if (index.size() != bounds.size())
    {
        return std::nullopt;
    }
    std::size_t code = 0;
    for (std::size_t axis = 0; axis < bounds.size(); ++axis)
    {
        if (index[axis] >= bounds[axis])
        {
            return std::nullopt;
        }
        // An index space too large to code is reported as uncodable rather than
        // wrapped: a wrapped code would collide silently and two distinct
        // indices would be treated as one.
        if (bounds[axis] != 0 && code > (std::numeric_limits<std::size_t>::max() - index[axis]) / bounds[axis])
        {
            return std::nullopt;
        }
        code = code * bounds[axis] + index[axis];
    }
    return code;
}

// Insert `code` into a sorted code set, reporting whether it was new. A
// std::unordered_set would allocate a node per element, which measured as a net
// loss here: the sets are small and short-lived and this code is allocation
// bound, so one growing vector beats per-element nodes.
[[nodiscard]] bool insert_unique_code(std::vector<std::size_t>& sorted_codes, const std::size_t code)
{
    const auto position = std::lower_bound(sorted_codes.begin(), sorted_codes.end(), code);
    if (position != sorted_codes.end() && *position == code)
    {
        return false;
    }
    sorted_codes.insert(position, code);
    return true;
}

// Append `index` unless an equal index is already present. `seen_codes` carries
// the codes appended so far, so the duplicate test is an integer lookup rather
// than a scan comparing whole vectors. First-occurrence order is preserved.
void append_unique_index(std::vector<MultiIndex>& indices, std::vector<std::size_t>& seen_codes, const std::vector<std::size_t>& bounds,
                         MultiIndex index)
{
    const std::optional<std::size_t> code = multi_index_code(index, bounds);
    if (!code.has_value())
    {
        // Outside the layout's own extents: fall back to the exhaustive test
        // rather than risk two distinct indices sharing a code.
        if (std::find(indices.begin(), indices.end(), index) == indices.end())
        {
            indices.push_back(std::move(index));
        }
        return;
    }
    if (insert_unique_code(seen_codes, *code))
    {
        indices.push_back(std::move(index));
    }
}

[[nodiscard]] std::size_t local_branch_offset(const BranchMomentLayout& layout, const MultiIndex& index)
{
    // The table is absent only when some index of this layout could not be
    // coded, in which case coding the query would be wasted work and its result
    // unusable. Testing for it first keeps that case on the scan it needs.
    if (!layout.offsets_by_code.empty())
    {
        const std::optional<std::size_t> code = multi_index_code(index, layout.extents);
        if (code.has_value())
        {
            const auto found =
                std::lower_bound(layout.offsets_by_code.begin(), layout.offsets_by_code.end(), *code,
                                 [](const std::pair<std::size_t, std::size_t>& entry, const std::size_t value) { return entry.first < value; });
            if (found != layout.offsets_by_code.end() && found->first == *code)
            {
                return found->second;
            }
            throw std::out_of_range("Branch-local moment layout does not contain the requested moment.");
        }
    }

    const auto found = std::find(layout.indices.begin(), layout.indices.end(), index);
    if (found == layout.indices.end())
    {
        throw std::out_of_range("Branch-local moment layout does not contain the requested moment.");
    }
    return static_cast<std::size_t>(std::distance(layout.indices.begin(), found));
}

[[nodiscard]] BranchMomentChildLayout create_child_layout_case(const BranchMomentLayout& layout, const std::size_t parent_node_count,
                                                               const bool adaptive_parent_node_counts,
                                                               const std::vector<std::size_t>& child_parent_order_counts)
{
    BranchMomentChildLayout child_case;
    child_case.parent_node_count = parent_node_count;

    // Keep only mixed moments whose leading conditioning-axis order can be
    // represented by the current parent nodes; the remaining indices become
    // the child branch coordinates.
    std::vector<MultiIndex> child_indices;
    const std::vector<std::size_t> child_bounds(layout.extents.begin() + 1, layout.extents.end());
    std::vector<std::size_t> child_codes;
    for (const MultiIndex& parent_index : layout.indices)
    {
        if (!parent_index.empty() && parent_index.front() < parent_node_count)
        {
            append_unique_index(child_indices, child_codes, child_bounds, MultiIndex(parent_index.begin() + 1, parent_index.end()));
        }
    }

    child_case.rhs_columns.reserve(child_indices.size());
    // Each child index becomes one RHS column. Rows sweep parent moment order
    // so the Vandermonde solve recovers one child slice per parent node.
    for (const MultiIndex& child_index : child_indices)
    {
        BranchMomentRhsColumn column;
        column.child_index = child_index;
        column.parent_offsets_by_order.reserve(parent_node_count);
        MultiIndex parent_index(layout.extents.size(), 0);
        for (std::size_t axis = 0; axis < child_index.size(); ++axis)
        {
            parent_index[axis + 1] = child_index[axis];
        }
        for (std::size_t parent_order = 0; parent_order < parent_node_count; ++parent_order)
        {
            parent_index[0] = parent_order;
            column.parent_offsets_by_order.push_back(local_branch_offset(layout, parent_index));
        }
        child_case.rhs_columns.push_back(std::move(column));
    }

    const std::vector<std::size_t> child_extents(layout.extents.begin() + 1, layout.extents.end());
    child_case.child_layout =
        create_branch_moment_layout(child_extents, std::move(child_indices), adaptive_parent_node_counts, child_parent_order_counts);
    return child_case;
}

} // namespace

std::shared_ptr<const BranchMomentLayout> create_branch_moment_layout(std::vector<std::size_t> extents, std::vector<MultiIndex> indices,
                                                                      const bool adaptive_parent_node_counts,
                                                                      const std::vector<std::size_t>& parent_order_counts)
{
    internal::performance::record_moment_layout_build();
    if (extents.empty())
    {
        throw std::invalid_argument("Branch-local moment layout must have at least one extent.");
    }

    auto layout = std::make_shared<BranchMomentLayout>();
    layout->extents = std::move(extents);
    layout->indices = std::move(indices);

    // Built before the first lookup below, and reused by every later one.
    layout->offsets_by_code.reserve(layout->indices.size());
    for (std::size_t position = 0; position < layout->indices.size(); ++position)
    {
        const std::optional<std::size_t> code = multi_index_code(layout->indices[position], layout->extents);
        if (!code.has_value())
        {
            // An index outside the declared extents cannot be coded uniquely, so
            // abandon the table and let lookups fall back to scanning.
            layout->offsets_by_code.clear();
            break;
        }
        layout->offsets_by_code.emplace_back(*code, position);
    }
    std::sort(layout->offsets_by_code.begin(), layout->offsets_by_code.end());

    // A branch-local layout is ordered by conditioning level. Its leading axis
    // supplies the one-dimensional moment sequence for the next Wheeler solve.
    layout->wheeler_offsets.reserve(layout->extents.front());
    MultiIndex wheeler_index(layout->extents.size(), 0);
    for (std::size_t order = 0; order < layout->extents.front(); ++order)
    {
        wheeler_index.front() = order;
        layout->wheeler_offsets.push_back(local_branch_offset(*layout, wheeler_index));
    }

    if (layout->extents.size() == 1)
    {
        return layout;
    }

    // The children are conditioned through at most the parent order count of
    // the leading coordinate. A chyqmom leading coordinate has no parent
    // orders, because CHyQMOM computes the statistics of the next chyqmom
    // coordinate from the moments of the CHyQMOM block. Its layout therefore
    // has no child cases, in adaptive and in fixed mode.
    const std::size_t parent_order_count = parent_order_counts.front();
    if (parent_order_count == 0)
    {
        return layout;
    }
    const std::vector<std::size_t> child_parent_order_counts(parent_order_counts.begin() + 1, parent_order_counts.end());
    layout->child_layouts_by_parent_node_count.resize(parent_order_count + 1);
    if (adaptive_parent_node_counts)
    {
        for (std::size_t parent_node_count = 1; parent_node_count <= parent_order_count; ++parent_node_count)
        {
            layout->child_layouts_by_parent_node_count[parent_node_count] =
                create_child_layout_case(*layout, parent_node_count, adaptive_parent_node_counts, child_parent_order_counts);
        }
    }
    else
    {
        layout->child_layouts_by_parent_node_count[parent_order_count] =
            create_child_layout_case(*layout, parent_order_count, adaptive_parent_node_counts, child_parent_order_counts);
    }

    return layout;
}

PreparedCqmomMetadata::PreparedCqmomMetadata(CqmomMomentLayout prepared_moment_layout,
                                             std::shared_ptr<const BranchMomentLayout> prepared_root_branch_layout,
                                             const bool prepared_adaptive_branch_counts)
    : moment_layout(std::move(prepared_moment_layout)), root_branch_layout(std::move(prepared_root_branch_layout)),
      adaptive_branch_counts(prepared_adaptive_branch_counts)
{
    if (root_branch_layout == nullptr)
    {
        throw std::invalid_argument("Prepared CQMOM metadata requires a root branch layout.");
    }
}

std::shared_ptr<const PreparedCqmomMetadata> create_prepared_cqmom_metadata(CqmomMomentLayout moment_layout, const bool adaptive_branch_counts)
{
    validate_fixed_cqmom_moment_layout(moment_layout, "Prepared CQMOM metadata requires the canonical CQMOM moment layout.");
    // An adaptive tree is built the same way, only wider: create_branch_moment_layout
    // materializes a child case for every number of parent orders through which
    // a branch can condition its children, so the result covers every runtime
    // outcome and depends on nothing but the hierarchy. That is what makes it
    // cacheable rather than rebuilt per reconstruction.
    std::shared_ptr<const BranchMomentLayout> root_branch_layout = create_ordered_root_layout(moment_layout, adaptive_branch_counts);
    std::shared_ptr<const PreparedCqmomMetadata> metadata(
        new PreparedCqmomMetadata(std::move(moment_layout), std::move(root_branch_layout), adaptive_branch_counts));
    internal::performance::record_cqmom_prepared_metadata_build();
    return metadata;
}

bool prepared_cqmom_metadata_is_compatible(const PreparedCqmomMetadata& metadata, const PhaseSpaceHierarchy& hierarchy,
                                           const bool adaptive_branch_counts, const CqmomMomentLayout* const expected_layout)
{
    if (metadata.root_branch_layout == nullptr || metadata.adaptive_branch_counts != adaptive_branch_counts)
    {
        return false;
    }
    const PhaseSpaceHierarchy& metadata_hierarchy = metadata.moment_layout.hierarchy;
    if (!same_hierarchy(metadata_hierarchy, hierarchy))
    {
        return false;
    }
    return expected_layout == nullptr || metadata.moment_layout.required_indices == expected_layout->required_indices;
}

std::vector<double> extract_wheeler_moments(const BranchMomentSlice& slice)
{
    if (!slice.layout)
    {
        throw std::invalid_argument("Branch-local moment slice must have a layout.");
    }
    if (slice.values.size() != slice.layout->indices.size())
    {
        throw std::invalid_argument("Branch-local moment slice value count does not match its layout.");
    }

    std::vector<double> moments(slice.layout->wheeler_offsets.size(), 0.0);
    for (std::size_t order = 0; order < moments.size(); ++order)
    {
        moments[order] = slice.values.at(slice.layout->wheeler_offsets[order]);
    }
    return moments;
}

const BranchMomentChildLayout& child_layout_for_parent_node_count(const BranchMomentLayout& layout, const std::size_t parent_node_count)
{
    if (parent_node_count == 0 || parent_node_count >= layout.child_layouts_by_parent_node_count.size())
    {
        throw std::out_of_range("Branch-local moment layout does not support the requested parent node count.");
    }
    const BranchMomentChildLayout& child_case = layout.child_layouts_by_parent_node_count[parent_node_count];
    if (child_case.parent_node_count != parent_node_count)
    {
        throw std::out_of_range("Branch-local moment layout does not support the requested parent node count.");
    }
    return child_case;
}

DenseMatrix make_branch_rhs_matrix(const BranchMomentSlice& slice, const std::size_t parent_node_count)
{
    if (!slice.layout)
    {
        throw std::invalid_argument("Branch-local moment slice must have a layout.");
    }
    if (slice.values.size() != slice.layout->indices.size())
    {
        throw std::invalid_argument("Branch-local moment slice value count does not match its layout.");
    }

    const BranchMomentChildLayout& child_case = child_layout_for_parent_node_count(*slice.layout, parent_node_count);
    DenseMatrix rhs(parent_node_count, child_case.rhs_columns.size());
    for (std::size_t col = 0; col < child_case.rhs_columns.size(); ++col)
    {
        const BranchMomentRhsColumn& rhs_column = child_case.rhs_columns[col];
        for (std::size_t parent_order = 0; parent_order < parent_node_count; ++parent_order)
        {
            rhs(parent_order, col) = slice.values.at(rhs_column.parent_offsets_by_order[parent_order]);
        }
    }
    return rhs;
}

namespace
{

// The two hat functions of GCQMOM that can be nonzero at an abscissa: f_lower
// takes 1 - t and f_upper takes t. Between the classical abscissas c_lower and
// c_upper = c_(lower + 1), t is the position of the abscissa between them.
// Below the first and from the last classical abscissa on, lower and upper are
// the same outer node and t is zero, so that its hat function takes one.
struct HatValues
{
    std::size_t lower = 0;
    std::size_t upper = 0;
    double t = 0.0;
};

[[nodiscard]] HatValues hat_values(const std::vector<double>& classical_abscissas, const double abscissa)
{
    const auto above = std::upper_bound(classical_abscissas.begin(), classical_abscissas.end(), abscissa);
    if (above == classical_abscissas.begin())
    {
        return HatValues{0, 0, 0.0};
    }
    if (above == classical_abscissas.end())
    {
        const std::size_t last = classical_abscissas.size() - 1;
        return HatValues{last, last, 0.0};
    }
    const auto lower = static_cast<std::size_t>(std::distance(classical_abscissas.begin(), above)) - 1;
    const double t = (abscissa - classical_abscissas[lower]) / (classical_abscissas[lower + 1] - classical_abscissas[lower]);
    return HatValues{lower, lower + 1, t};
}

} // namespace

GcqmomSolveResult solve_gcqmom_system(const std::vector<double>& classical_abscissas, const std::vector<double>& abscissas,
                                      const std::vector<double>& weights, DenseMatrix rhs, const ConditionalMomentOptions& options,
                                      const bool detailed_diagnostics)
{
    performance::record_vandermonde_solve(performance::VandermondeSolveKind::pivoted_qr);
    const char* const singular_message = "Branch-local GCQMOM system is singular.";
    const std::size_t classical_node_count = classical_abscissas.size();
    const std::size_t node_count = abscissas.size();
    GcqmomSolveResult result;

    std::vector<HatValues> hats;
    hats.reserve(node_count);
    for (const double abscissa : abscissas)
    {
        hats.push_back(hat_values(classical_abscissas, abscissa));
    }
    // 2^e is the power of two above the largest classical abscissa, on which
    // the hat functions live. A continuation such as the lognormal one can
    // place GQMOM nodes far beyond the classical abscissas, with tiny weights.
    // Scaling by those nodes would shrink every row p >= 1 for the nodes that
    // carry the weight, until the QR found the matrix rank-deficient.
    const double largest_abscissa = std::max(std::abs(classical_abscissas.front()), std::abs(classical_abscissas.back()));
    int exponent = 0;
    if (largest_abscissa > 0.0)
    {
        static_cast<void>(std::frexp(largest_abscissa, &exponent));
    }

    // Row p of column b accumulates w_a f_b(xi_a) (xi_a / 2^e)^p, which is
    // A(p, b) / 2^(e p). Dividing by 2^e is exact, so only the sums round.
    DenseMatrix system(classical_node_count, classical_node_count);
    for (std::size_t node = 0; node < node_count; ++node)
    {
        const HatValues& hat = hats[node];
        const double lower_weight = weights[node] * (1.0 - hat.t);
        const double upper_weight = weights[node] * hat.t;
        const double scaled_abscissa = std::ldexp(abscissas[node], -exponent);
        double power = 1.0;
        for (std::size_t row = 0; row < classical_node_count; ++row)
        {
            system(row, hat.lower) += lower_weight * power;
            system(row, hat.upper) += upper_weight * power;
            power *= scaled_abscissa;
        }
    }
    // The first entry of column b, A(0, b), is the GQMOM weight that hat
    // function b carries. It is zero when no GQMOM node reaches the hat
    // function, and the system is then singular.
    std::vector<double> column_weights(classical_node_count);
    for (std::size_t col = 0; col < classical_node_count; ++col)
    {
        column_weights[col] = system(0, col);
        if (!(column_weights[col] > 0.0))
        {
            result.message = singular_message;
            return result;
        }
        for (std::size_t row = 0; row < classical_node_count; ++row)
        {
            system(row, col) /= column_weights[col];
        }
    }
    for (std::size_t row = 0; row < classical_node_count; ++row)
    {
        for (std::size_t col = 0; col < rhs.cols(); ++col)
        {
            rhs(row, col) = std::ldexp(rhs(row, col), -exponent * static_cast<int>(row));
        }
    }

    // The solver takes the system and the right-hand side by value. Only the
    // detailed diagnostics read them after the solve, so only they keep copies.
    std::optional<DenseMatrix> diagnostic_system;
    std::optional<DenseMatrix> diagnostic_rhs;
    if (detailed_diagnostics)
    {
        diagnostic_system = system;
        diagnostic_rhs = rhs;
    }
    QrSolveResult solve = solve_qr(std::move(system), std::move(rhs));
    if (solve.status != QrStatus::success)
    {
        result.message = singular_message;
        return result;
    }
    DenseMatrix& rows = solve.solution;
    if (detailed_diagnostics)
    {
        const double residual = residual_norm(*diagnostic_system, rows, *diagnostic_rhs);
        const double scale = std::max(matrix_infinity_norm(*diagnostic_system) * matrix_infinity_norm(rows), matrix_infinity_norm(*diagnostic_rhs));
        const double estimate = condition_estimate(*diagnostic_system, options.singular_tolerance);
        result.diagnostics.residual_norm = scale > 0.0 ? residual / scale : residual;
        result.diagnostics.condition_estimate = estimate;
        result.diagnostics.conditioning_warning = estimate > options.conditioning_warning_threshold;
    }

    // The scaled solve returns A(0, b) Phi_b in row b.
    for (std::size_t row = 0; row < classical_node_count; ++row)
    {
        for (std::size_t col = 0; col < rows.cols(); ++col)
        {
            rows(row, col) /= column_weights[row];
        }
    }
    result.child_moments = DenseMatrix(node_count, rows.cols());
    for (std::size_t node = 0; node < node_count; ++node)
    {
        const HatValues& hat = hats[node];
        for (std::size_t col = 0; col < rows.cols(); ++col)
        {
            result.child_moments(node, col) = ((1.0 - hat.t) * rows(hat.lower, col)) + (hat.t * rows(hat.upper, col));
        }
    }
    result.success = true;
    return result;
}

ChyqmomChildStatistics compute_chyqmom_child_statistics(const ThreeNodeHyqmom& first_level, const double zeroth, const ThreeNodeStatistics& second,
                                                        const bool second_on_boundary, const double covariance, const double determinant,
                                                        const bool perfectly_correlated)
{
    ChyqmomChildStatistics result;
    result.marginal = second;
    const std::vector<double>& abscissas = first_level.quadrature.abscissas;
    const std::size_t node_count = abscissas.size();
    const ThreeNodeStatistics& first = first_level.statistics;

    // A second coordinate of zero variance gives one node of the second
    // coordinate at its mean for every node of the first, which reproduces the
    // moments, since the two coordinates then have no covariance.
    if (second.variance == 0.0)
    {
        result.children.assign(node_count, ThreeNodeStatistics{second.mean, 0.0, 0.0, 1.0});
        return result;
    }

    // A first level of one node is case (2) of Fox, Laurent & Vie (2018,
    // section 4.3.1, eq. 43): the single child is the marginal of the second
    // coordinate, on the boundary when second_on_boundary is set.
    if (node_count == 1)
    {
        result.children.push_back(second);
        result.on_boundary = second_on_boundary;
        return result;
    }

    // A perfectly correlated pair gives every node of the first level one node
    // on the line of the conditional mean.
    const double slope = covariance / first.variance;
    if (perfectly_correlated)
    {
        result.children.reserve(node_count);
        for (const double abscissa : abscissas)
        {
            result.children.push_back(ThreeNodeStatistics{second.mean + (slope * (abscissa - first.mean)), 0.0, 0.0, 1.0});
        }
        return result;
    }

    // The conditional variance C_{0,2} (b_0 + kappa b_1 s) at the standardized
    // abscissa s of a node of the first level (Fox, Laurent & Vie 2018, eqs. 44
    // and 45; Patel, Desjardins & Fox 2019, eq. 29 in two dimensions), with
    // b_0 = 1 - rho^2, for the correlation rho, evaluated as
    // det / (C_{2,0} C_{0,2}), which cancels no digits near |rho| = 1. When
    // b_0 + b_1 s is negative at a node, the limiter kappa is the largest value
    // that keeps every conditional variance non-negative, and the variance at
    // the node that sets it is exactly zero.
    const double variance_product = first.variance * second.variance;
    const double deviation = std::sqrt(first.variance);
    const double correlation = covariance / std::sqrt(variance_product);
    const double b0 = determinant / variance_product;
    const double b1 = correlation * (second.skewness - (correlation * first.skewness));
    std::array<double, 3> standardized{};
    std::array<double, 3> scaled_variance{};
    bool negative = false;
    for (std::size_t node = 0; node < node_count; ++node)
    {
        standardized[node] = (abscissas[node] - first.mean) / deviation;
        scaled_variance[node] = b0 + (b1 * standardized[node]);
        negative = negative || scaled_variance[node] < 0.0;
    }
    double kappa = 1.0;
    if (negative)
    {
        std::size_t binding = 0;
        double largest = std::numeric_limits<double>::infinity();
        for (std::size_t node = 0; node < node_count; ++node)
        {
            const double variance_term = b1 * standardized[node];
            if (variance_term < 0.0 && b0 / -variance_term < largest)
            {
                largest = b0 / -variance_term;
                binding = node;
            }
        }
        kappa = std::min(1.0, largest);
        for (std::size_t node = 0; node < node_count; ++node)
        {
            scaled_variance[node] = b0 + (kappa * b1 * standardized[node]);
        }
        scaled_variance[binding] = 0.0;
    }
    result.limited = kappa < 1.0;

    // The skewness q* and flatness eta* shared by every child (Patel,
    // Desjardins & Fox 2019, eqs. 31 and 32 in two dimensions), with
    // 1 - rho^2 = b_0 and rho (q_2 - rho q_1) = b_1. The flatness is the one
    // that follows from Fox, Laurent & Vie (2018, eq. 41), which the same paper
    // misprints in eq. 47.
    double sum_three_halves = 0.0;
    double sum_squares = 0.0;
    double sum_weighted = 0.0;
    for (std::size_t node = 0; node < node_count; ++node)
    {
        const double weight = first_level.quadrature.weights[node] / zeroth;
        const double three_halves = scaled_variance[node] * std::sqrt(scaled_variance[node]);
        sum_three_halves += weight * three_halves;
        sum_squares += weight * scaled_variance[node] * scaled_variance[node];
        sum_weighted += weight * standardized[node] * three_halves;
    }
    const double correlation_squared = correlation * correlation;
    double skewness = (second.skewness - (correlation_squared * correlation * first.skewness) - (3.0 * correlation * b1 * kappa)) / sum_three_halves;
    double flatness = (second.flatness - (correlation_squared * correlation_squared * first.flatness) -
                       (6.0 * correlation_squared * (b0 + (b1 * kappa * first.skewness))) - (4.0 * correlation * skewness * sum_weighted)) /
                      sum_squares;

    // Below eta = 1 + q^2, the projection moves (q*, eta*) along the line
    // toward the Gaussian values (0, 3) onto the curve (Fox, Laurent & Vie
    // 2018, section 4.3.2). The point ((1 - t) q*, eta* + t (3 - eta*)) lies on
    // it for the root t in (0, 1) of q*^2 t^2 - B t + C = 0, with
    // B = 2 q*^2 + 3 - eta* and C = q*^2 + 1 - eta*. The root is the only one
    // there, since the quadratic is C > 0 at t = 0 and -2 at t = 1. The
    // discriminant B^2 - 4 q*^2 C equals (3 - eta*)^2 + 8 q*^2 and is evaluated
    // in that form, since the terms of order q*^4 of B^2 and 4 q*^2 C cancel and
    // can leave a negative value for a large skewness, which strongly
    // correlated coordinates produce. The flatness is then set to 1 + q^2
    // exactly, so that the statistics of the children lie on the curve that
    // on_boundary declares.
    if (flatness < 1.0 + (skewness * skewness))
    {
        const double skewness_squared = skewness * skewness;
        const double linear = (2.0 * skewness_squared) + 3.0 - flatness;
        const double constant = skewness_squared + 1.0 - flatness;
        const double discriminant = ((3.0 - flatness) * (3.0 - flatness)) + (8.0 * skewness_squared);
        const double t = 2.0 * constant / (linear + std::sqrt(discriminant));
        skewness *= 1.0 - t;
        flatness = 1.0 + (skewness * skewness);
        result.projected = true;
        result.on_boundary = true;
    }

    // The conditional mean is linear in the first coordinate (Fox, Laurent &
    // Vie 2018, eq. 39).
    result.children.reserve(node_count);
    for (std::size_t node = 0; node < node_count; ++node)
    {
        result.children.push_back(
            ThreeNodeStatistics{second.mean + (slope * (abscissas[node] - first.mean)), second.variance * scaled_variance[node], skewness, flatness});
    }
    return result;
}

ChyqmomChildStatistics compute_chyqmom_child_statistics(const ThreeNodeHyqmom& first_level, const MomentSet& second_moments,
                                                        const double cross_moment, const WheelerOptions& options, const double second_scale)
{
    const ThreeNodeHyqmom second = compute_three_node_hyqmom(second_moments, options, second_scale);
    if (!second.quadrature.ok())
    {
        ChyqmomChildStatistics result;
        result.status = second.quadrature.status;
        result.message = second.quadrature.message;
        return result;
    }

    // A perfect correlation is recognized when the determinant of the
    // covariance matrix lies within the rounding bound of its evaluation, with
    // the multiplier of Wheeler's rounding bound in compute_recurrence
    // (src/wheeler.cpp). C_{2,0} = M_{2,0} / M_{0,0} - mean_u^2 rounds by at
    // most a multiple of epsilon times its absolute-value evaluation,
    // |M_{2,0} / M_{0,0}| + mean_u^2 = C_{2,0} + 2 mean_u^2, and likewise
    // C_{0,2} and C_{1,1}. In each product of the determinant, the rounding of
    // one factor is multiplied by the magnitude of the other, so the bound is
    // C_{0,2} (C_{2,0} + 2 mean_u^2) + C_{2,0} (C_{0,2} + 2 mean_v^2)
    // + 2 |C_{1,1}| (|M_{1,1} / M_{0,0}| + |mean_u mean_v|). A product of the
    // absolute-value evaluations of both factors would grow with the fourth
    // power of the distance of the means from zero, and far from zero it
    // would treat strongly but not perfectly correlated coordinates as
    // perfectly correlated.
    constexpr double roundoff_multiplier = 100.0;
    const ThreeNodeStatistics& first = first_level.statistics;
    const ThreeNodeStatistics& marginal = second.statistics;
    const double zeroth = second_moments[0];
    const double covariance = (cross_moment / zeroth) - (first.mean * marginal.mean);
    const double variance_product = first.variance * marginal.variance;
    const double determinant = variance_product - (covariance * covariance);
    const double first_bound = first.variance + (2.0 * first.mean * first.mean);
    const double second_bound = marginal.variance + (2.0 * marginal.mean * marginal.mean);
    const double cross_bound = std::abs(cross_moment / zeroth) + std::abs(first.mean * marginal.mean);
    const bool perfectly_correlated =
        determinant <= roundoff_multiplier * std::numeric_limits<double>::epsilon() *
                           ((marginal.variance * first_bound) + (first.variance * second_bound) + (2.0 * std::abs(covariance) * cross_bound));

    // The rule of the second coordinate has a variance of exactly zero when it
    // has one node, sigma(1, 1) <= tau_1 on its moments, and a positive one
    // when it has two or three, so that the overload for statistics gives the
    // children of a second coordinate of zero variance exactly for a rule of
    // one node. The statistics of a rule of two nodes lie on eta = 1 + q^2.
    return compute_chyqmom_child_statistics(first_level, zeroth, marginal, second.quadrature.weights.size() == 2, covariance, determinant,
                                            perfectly_correlated);
}

ChyqmomPairStatistics compute_chyqmom_pair_statistics(const ThreeNodeHyqmom& first_level, const MomentSet& second_moments,
                                                      const MomentSet& third_moments, const double second_cross_moment,
                                                      const double third_cross_moment, const double pair_cross_moment, const WheelerOptions& options,
                                                      const double second_scale, const double third_scale)
{
    // The conditional means, variances, skewness and flatness of v and of w at
    // the nodes of u (Patel, Desjardins & Fox 2019, eqs. 28, 29, 31 and 32) are
    // the 2D child statistics of the pairs (u, v) and (u, w), with the
    // projection of the skewness and flatness of each.
    ChyqmomPairStatistics result;
    result.second = compute_chyqmom_child_statistics(first_level, second_moments, second_cross_moment, options, second_scale);
    if (result.second.status != QuadratureStatus::success)
    {
        return result;
    }
    result.third = compute_chyqmom_child_statistics(first_level, third_moments, third_cross_moment, options, third_scale);
    if (result.third.status != QuadratureStatus::success)
    {
        return result;
    }

    // The conditional correlation of v and w (eq. 30) makes the weighted points
    // reproduce C_{0,1,1}. Its numerator,
    // (C_{0,2,0} C_{0,0,2})^(1/2) (rho_vw - rho_uv rho_uw), is evaluated as the
    // partial covariance C_{0,1,1} - C_{1,1,0} C_{1,0,1} / C_{2,0,0}, which
    // needs no square roots, with the covariances computed as in the 2D child
    // statistics. With a first level of one node, u has no covariance with v
    // or w. numerator_bound over-estimates the rounding of the numerator from
    // absolute values, as the 2D child statistics bound the rounding of their
    // determinant. A covariance such as C_{0,1,1} = M_{0,1,1} / M_{0,0,0} -
    // mean_v mean_w rounds by at most a multiple of epsilon times
    // |M_{0,1,1} / M_{0,0,0}| + |mean_v mean_w|, and C_{2,0,0} by a multiple
    // of epsilon times C_{2,0,0} + 2 mean_u^2. The rounding of the last term,
    // C_{1,1,0} C_{1,0,1} / C_{2,0,0}, is that of each of its three factors
    // times the magnitude of the other two. A product of the absolute-value
    // bounds of two factors would grow with the fourth power of the distance
    // of the means from zero and swamp the bound far from zero.
    const ThreeNodeStatistics& first = first_level.statistics;
    const std::vector<double>& weights = first_level.quadrature.weights;
    const double zeroth = second_moments[0];
    const double second_mean = result.second.marginal.mean;
    const double third_mean = result.third.marginal.mean;
    double numerator = (pair_cross_moment / zeroth) - (second_mean * third_mean);
    double numerator_bound = std::abs(pair_cross_moment / zeroth) + std::abs(second_mean * third_mean);
    if (weights.size() > 1)
    {
        const double second_covariance = (second_cross_moment / zeroth) - (first.mean * second_mean);
        const double third_covariance = (third_cross_moment / zeroth) - (first.mean * third_mean);
        numerator -= (second_covariance * third_covariance) / first.variance;
        const double second_cross_bound = std::abs(second_cross_moment / zeroth) + std::abs(first.mean * second_mean);
        const double third_cross_bound = std::abs(third_cross_moment / zeroth) + std::abs(first.mean * third_mean);
        const double first_bound = first.variance + (2.0 * first.mean * first.mean);
        numerator_bound +=
            (((second_cross_bound * std::abs(third_covariance)) + (std::abs(second_covariance) * third_cross_bound)) / first.variance) +
            (std::abs(second_covariance * third_covariance) * first_bound / (first.variance * first.variance));
    }

    // The denominator is zero when the product of the two conditional
    // variances is zero at every node. The degenerate cases and the limiter of
    // the 2D child statistics set a zero variance exactly, so that a test for
    // exactly zero finds them, and the correlation then stays 0, as Appendix
    // A.2 sets it for conditional variances close to zero. A positive
    // denominator therefore comes with positive marginal variances of v and
    // w, by which the bound below divides.
    double denominator = 0.0;
    for (std::size_t node = 0; node < weights.size(); ++node)
    {
        const double weight = weights[node] / zeroth;
        denominator += weight * std::sqrt(result.second.children[node].variance * result.third.children[node].variance);
    }

    // On a plane w = c_0 + c_2 v, the conditional variances of w are c_2^2
    // times those of v, and the quotient of Patel, Desjardins & Fox (2019,
    // eq. 30) is +1 or -1 in exact arithmetic. Its computed value can lie a few
    // epsilon on either side, and below one the middle level would take its
    // general case with 1 - rho^2 of the order of epsilon. A quotient within
    // the rounding bound of +1 or -1 is therefore set to +1 or -1 exactly, and
    // correlation_limited stays false. On such a plane, the line that the
    // middle level then takes changes no moment beyond rounding. For points
    // within the bound of such a plane without lying on it, the line changes
    // the third and fourth moments of w by a relative amount of the order of
    // the square root of the bound divided by the denominator. That is about
    // as much as the projection of the general case would change them, but
    // without a flag. The bound adds the
    // rounding of the numerator and that of the denominator through the
    // variances of v and w, which scale the denominator. Each is bounded from
    // absolute values with the multiplier of the 2D child statistics. The bound
    // leaves out the rounding that the determinants of the pairs (u, v) and
    // (u, w) pass to the denominator. That rounding grows without limit where
    // u and v lie close to a line, and a bound that included it would set +1
    // or -1 there also for a w unrelated to v, which would change M_{0,0,3}
    // and M_{0,0,4}. A quotient beyond +1 or -1 by more than the bound gives
    // kappa_vw = 1 / |quotient| < 1 in eq. 30, which makes the correlation +1
    // or -1 exactly.
    if (denominator > 0.0)
    {
        constexpr double roundoff_multiplier = 100.0;
        const double second_variance = result.second.marginal.variance;
        const double third_variance = result.third.marginal.variance;
        const double second_relative_bound = (second_variance + (2.0 * second_mean * second_mean)) / second_variance;
        const double third_relative_bound = (third_variance + (2.0 * third_mean * third_mean)) / third_variance;
        const double bound = roundoff_multiplier * std::numeric_limits<double>::epsilon() *
                             (numerator_bound + (denominator * (second_relative_bound + third_relative_bound)));
        const double excess = std::abs(numerator) - denominator;
        result.correlation_limited = excess > bound;
        result.correlation = excess >= -bound ? std::copysign(1.0, numerator) : numerator / denominator;
    }
    return result;
}

} // namespace internal

namespace
{

void validate_positive_extents(const std::vector<std::size_t>& extents, const char* name)
{
    if (extents.empty())
    {
        throw std::invalid_argument(std::string(name) + " must not be empty.");
    }
    if (std::any_of(extents.begin(), extents.end(), [](const std::size_t extent) { return extent == 0; }))
    {
        throw std::invalid_argument(std::string(name) + " must contain only positive extents.");
    }
}

[[nodiscard]] std::size_t checked_multiply(const std::size_t lhs, const std::size_t rhs)
{
    const std::optional<std::size_t> product = internal::checked_size_multiply(lhs, rhs);
    if (!product.has_value())
    {
        throw std::invalid_argument("Index extents overflow size_t.");
    }
    return *product;
}

[[nodiscard]] std::vector<std::size_t> default_conditioning_order(const std::size_t dimensions)
{
    std::vector<std::size_t> order(dimensions, 0);
    std::iota(order.begin(), order.end(), 0);
    return order;
}

void validate_conditioning_order(const std::vector<std::size_t>& order, const std::size_t dimensions)
{
    if (order.size() != dimensions)
    {
        throw std::invalid_argument("Conditioning order must contain one entry per phase-space dimension.");
    }

    std::vector<bool> seen(dimensions, false);
    for (const std::size_t dimension : order)
    {
        if (dimension >= dimensions)
        {
            throw std::invalid_argument("Conditioning order contains an out-of-range dimension.");
        }
        if (seen[dimension])
        {
            throw std::invalid_argument("Conditioning order must not contain duplicate dimensions.");
        }
        seen[dimension] = true;
    }
}

// Returns the families, empty when every coordinate is classical and otherwise
// with one entry per dimension. Empty families make every coordinate
// classical. Families that are kept keep the settings of the generalized family
// as given, which a classical, hyperbolic or chyqmom coordinate ignores. The
// node count N_G of a generalized coordinate, which fixes its node structure,
// must exceed its node count. The reconstruction checks nu, as for QMOM. The
// chyqmom coordinates must follow the rules that chyqmom_block_error states.
[[nodiscard]] HierarchyFamilies validated_families(HierarchyFamilies families, const std::vector<std::size_t>& node_counts,
                                                   const std::vector<std::size_t>& conditioning_order)
{
    if (families.coordinates.empty())
    {
        return families;
    }
    if (families.coordinates.size() != node_counts.size())
    {
        throw std::invalid_argument("Hierarchy families must be empty or contain one entry per phase-space dimension.");
    }
    for (std::size_t dimension = 0; dimension < node_counts.size(); ++dimension)
    {
        const CoordinateFamily& coordinate = families.coordinates[dimension];
        if (coordinate.family == QmomFamily::generalized && coordinate.generalized_options.node_count <= node_counts[dimension])
        {
            throw std::invalid_argument("The generalized node count of a coordinate must exceed its node count.");
        }
    }
    if (const char* error = internal::chyqmom_block_error(families, node_counts, conditioning_order); error != nullptr)
    {
        throw std::invalid_argument(error);
    }
    const bool all_classical = std::all_of(families.coordinates.begin(), families.coordinates.end(),
                                           [](const CoordinateFamily& coordinate) { return coordinate.family == QmomFamily::classical; });
    return all_classical ? HierarchyFamilies{} : families;
}

[[nodiscard]] std::vector<std::size_t> ordered_extents(const std::vector<std::size_t>& extents, const std::vector<std::size_t>& order)
{
    std::vector<std::size_t> result;
    result.reserve(order.size());
    for (const std::size_t dimension : order)
    {
        result.push_back(extents[dimension]);
    }
    return result;
}

[[nodiscard]] MultiIndex from_ordered_index(const MultiIndex& ordered_index, const std::vector<std::size_t>& order)
{
    MultiIndex result(order.size(), 0);
    for (std::size_t i = 0; i < order.size(); ++i)
    {
        result[order[i]] = ordered_index[i];
    }
    return result;
}

// The moments from which CHyQMOM reconstructs the chyqmom coordinates, the ten
// of Fox, Laurent & Vie (2018, eq. 35) for two chyqmom coordinates and the
// sixteen of Patel, Desjardins & Fox (2019, eq. 26) for three. The set holds
// M0, then the moments of orders 1 to 2N = 4 of each chyqmom coordinate, taken
// in conditioning order, then the second-order cross moment of every pair of
// chyqmom coordinates, with the pairs in conditioning order. Every index is in
// phase-space order.
[[nodiscard]] std::vector<MultiIndex> chyqmom_moment_indices(const PhaseSpaceHierarchy& hierarchy)
{
    const std::size_t dimensions = hierarchy.number_of_dimensions();
    const std::vector<std::size_t> moment_extents = hierarchy.moment_extents();
    std::vector<std::size_t> block;
    for (const std::size_t dimension : hierarchy.conditioning_order())
    {
        if (internal::coordinate_family(hierarchy, dimension) == QmomFamily::chyqmom)
        {
            block.push_back(dimension);
        }
    }

    std::vector<MultiIndex> indices(1, MultiIndex(dimensions, 0));
    for (const std::size_t dimension : block)
    {
        for (std::size_t order = 1; order < moment_extents[dimension]; ++order)
        {
            MultiIndex index(dimensions, 0);
            index[dimension] = order;
            indices.push_back(std::move(index));
        }
    }
    for (std::size_t first = 0; first < block.size(); ++first)
    {
        for (std::size_t second = first + 1; second < block.size(); ++second)
        {
            MultiIndex index(dimensions, 0);
            index[block[first]] = 1;
            index[block[second]] = 1;
            indices.push_back(std::move(index));
        }
    }
    return indices;
}

void validate_abscissas(const PhaseSpaceHierarchy& hierarchy, const std::vector<std::vector<double>>& abscissas)
{
    if (abscissas.size() != hierarchy.number_of_dimensions())
    {
        throw std::invalid_argument("Recursive quadrature must store abscissas for every phase-space dimension.");
    }

    for (const std::vector<double>& dimension_abscissas : abscissas)
    {
        if (dimension_abscissas.size() != hierarchy.total_nodes())
        {
            throw std::invalid_argument("Every abscissa dimension must contain one value per quadrature node.");
        }
    }
}

using internal::BranchMomentChildLayout;
using internal::BranchMomentSlice;
using internal::DenseMatrix;
using internal::LinearSolveResult;

// A branch of a later chyqmom level receives from its parent, instead of a
// moment slice, the statistics of its own coordinate, from which
// three_node_hyqmom_from_statistics builds its rule, and whether they lie on
// eta = 1 + q^2. A branch of the second of three chyqmom levels also receives
// the statistics of the next coordinate at its parent's node, whether they lie
// on eta = 1 + q^2, and the conditional correlation of its own and the next
// coordinate, from which it computes the statistics of its children.
struct BlockChild
{
    internal::ThreeNodeStatistics statistics;
    bool on_boundary = false;
    internal::ThreeNodeStatistics next_statistics;
    bool next_on_boundary = false;
    double correlation = 0.0;
};

struct BranchState
{
    ConditioningPath path;
    double accumulated_weight = 0.0;
    std::vector<double> abscissas_by_dimension;
    BranchMomentSlice moment_slice;
    BlockChild block_child;
};

struct ConditionalSliceResult
{
    std::vector<BranchMomentSlice> child_slices;
    ConditionalMomentStatus status = ConditionalMomentStatus::success;
    std::string message;
    ConditionalMomentDiagnostics diagnostics;
    VandermondeSolver vandermonde_requested_solver = VandermondeSolver::automatic;
    VandermondeSolver vandermonde_selected_solver = VandermondeSolver::dense;
};

[[nodiscard]] bool valid_conditional_options(const ConditionalMomentOptions& options)
{
    return std::isfinite(options.singular_tolerance) && options.singular_tolerance > 0.0 && std::isfinite(options.conditioning_warning_threshold) &&
           options.conditioning_warning_threshold > 0.0 && std::isfinite(options.moore_penrose_rcond) && options.moore_penrose_rcond >= 0.0 &&
           options.moore_penrose_rcond < 1.0;
}

[[nodiscard]] bool valid_diagnostic_level(const CqmomDiagnosticLevel level)
{
    switch (level)
    {
    case CqmomDiagnosticLevel::none:
    case CqmomDiagnosticLevel::basic:
    case CqmomDiagnosticLevel::detailed:
        return true;
    }
    return false;
}

[[nodiscard]] bool records_success_branch_diagnostics(const CqmomDiagnosticLevel level)
{
    return level != CqmomDiagnosticLevel::none;
}

// The root branch layout is built from the canonical CQMOM moment layout, the
// layout both entry points require the moment data to carry, so the root slice
// takes the moment values in their stored order.
[[nodiscard]] BranchMomentSlice create_ordered_root_slice(const CqmomMomentData& moments, const internal::BranchMomentLayout& root_branch_layout)
{
    BranchMomentSlice slice;
    slice.layout = &root_branch_layout;
    slice.values = moments.values;
    return slice;
}

[[nodiscard]] std::vector<double> one_dimensional_moments(const BranchMomentSlice& slice)
{
    return internal::extract_wheeler_moments(slice);
}

// The child slices of a branch with the given quadrature. The children of a
// branch that holds a continued GQMOM quadrature come from the GCQMOM solve,
// through the classical abscissas on which that quadrature rests, which are
// empty for every other branch.
[[nodiscard]] ConditionalSliceResult reconstruct_child_slices(const BranchMomentSlice& parent_slice, const std::vector<double>& parent_abscissas,
                                                              const std::vector<double>& parent_weights,
                                                              const std::vector<double>& classical_abscissas, const ConditionalMomentOptions& options,
                                                              const CqmomDiagnosticLevel diagnostic_level, const VandermondeSolver vandermonde_solver)
{
    ConditionalSliceResult result;
    if (!parent_slice.layout || parent_slice.layout->extents.size() < 2)
    {
        result.status = ConditionalMomentStatus::invalid_input;
        result.message = "Branch-local slice must contain a target axis.";
        return result;
    }
    if (parent_abscissas.empty() || parent_abscissas.size() != parent_weights.size())
    {
        result.status = ConditionalMomentStatus::invalid_input;
        result.message = "Parent abscissas and weights must be non-empty and same-sized.";
        return result;
    }
    // A branch uses one parent order per node, except that the GCQMOM solve of
    // a continued GQMOM quadrature uses one per classical abscissa.
    const std::size_t parent_node_count = parent_abscissas.size();
    const std::size_t parent_order_count = classical_abscissas.empty() ? parent_node_count : classical_abscissas.size();
    if (parent_slice.layout->extents.front() < parent_order_count)
    {
        result.status = ConditionalMomentStatus::invalid_input;
        result.message = "Branch-local slice does not contain enough parent moment orders.";
        return result;
    }
    if (!internal::all_finite(parent_abscissas) || !internal::all_finite(parent_weights) || !internal::all_finite(parent_slice.values))
    {
        result.status = ConditionalMomentStatus::invalid_input;
        result.message = "Branch-local conditional moment inputs must be finite.";
        return result;
    }

    const BranchMomentChildLayout* child_case = nullptr;
    try
    {
        child_case = &internal::child_layout_for_parent_node_count(*parent_slice.layout, parent_order_count);
    }
    catch (const std::exception& ex)
    {
        result.status = ConditionalMomentStatus::invalid_input;
        result.message = ex.what();
        return result;
    }
    const std::size_t rhs_cols = child_case->rhs_columns.size();
    DenseMatrix rhs = internal::make_branch_rhs_matrix(parent_slice, parent_order_count);
    const bool detailed_diagnostics = diagnostic_level == CqmomDiagnosticLevel::detailed;

    // Row 'node' of the solution is the complete moment slice of the child
    // branch conditioned on that parent node.
    const auto set_child_slices = [&result, child_case, parent_node_count, rhs_cols](const DenseMatrix& solution)
    {
        result.child_slices.reserve(parent_node_count);
        for (std::size_t node = 0; node < parent_node_count; ++node)
        {
            std::vector<double> values;
            values.reserve(rhs_cols);
            for (std::size_t col = 0; col < rhs_cols; ++col)
            {
                values.push_back(solution(node, col));
            }
            result.child_slices.push_back(BranchMomentSlice{child_case->child_layout.get(), std::move(values)});
        }
        result.status = ConditionalMomentStatus::success;
        result.message = "Branch-local conditional moments reconstructed.";
    };

    // The GCQMOM solve always uses the pivoted QR, which the diagnostics report
    // as the selected solver beside the requested one.
    if (!classical_abscissas.empty())
    {
        result.vandermonde_requested_solver = vandermonde_solver;
        result.vandermonde_selected_solver = VandermondeSolver::pivoted_qr;
        const internal::GcqmomSolveResult solve =
            internal::solve_gcqmom_system(classical_abscissas, parent_abscissas, parent_weights, std::move(rhs), options, detailed_diagnostics);
        if (!solve.success)
        {
            result.status = ConditionalMomentStatus::singular_system;
            result.message = solve.message;
            return result;
        }
        result.diagnostics = solve.diagnostics;
        set_child_slices(solve.child_moments);
        return result;
    }

    // The solver takes the right-hand side by value. Only the detailed
    // diagnostics read it after the solve, so only they keep a copy.
    std::optional<DenseMatrix> diagnostic_rhs;
    if (detailed_diagnostics)
    {
        diagnostic_rhs = rhs;
    }

    // Solve (V^T diag(w)) C = RHS for C: branch-local conditional moments of
    // the remaining axes at each parent node.
    const internal::VandermondeSolveOptions solve_options{vandermonde_solver, options.singular_tolerance, options.moore_penrose_rcond};
    internal::VandermondeSolveResult solve = internal::solve_conditional_vandermonde_system(
        parent_abscissas, parent_weights, std::move(rhs), solve_options, "Branch-local weighted Vandermonde system is singular.");
    result.vandermonde_requested_solver = solve.requested_solver;
    result.vandermonde_selected_solver = solve.selected_solver;
    if (!solve.success)
    {
        result.status = ConditionalMomentStatus::singular_system;
        result.message = solve.message;
        return result;
    }

    if (detailed_diagnostics)
    {
        const internal::ConditionalVandermondeDiagnostics diagnostics = internal::conditional_vandermonde_diagnostics(
            parent_abscissas, parent_weights, std::move(*diagnostic_rhs), solve.solution, options.singular_tolerance);
        result.diagnostics.residual_norm = diagnostics.relative_residual;
        result.diagnostics.condition_estimate = diagnostics.condition_estimate;
        result.diagnostics.conditioning_warning = diagnostics.condition_estimate > options.conditioning_warning_threshold;
    }

    set_child_slices(solve.solution);
    return result;
}

[[nodiscard]] internal::RecursiveQuadratureResult create_recursive_result(const PhaseSpaceHierarchy& hierarchy, const bool adaptive)
{
    return internal::RecursiveQuadratureResult{
        internal::RecursiveQuadrature(hierarchy, adaptive), internal::RecursiveQuadratureStatus::success, "", {}, {}, 0, {}};
}

void record_failure(internal::RecursiveQuadratureResult& result, const internal::RecursiveQuadratureStatus status, const ConditioningPath& path,
                    const std::size_t level, const std::string& message)
{
    result.status = status;
    result.message = message;
    result.failed_path = path;
    result.failed_conditioning_level = level;
}

[[nodiscard]] bool validate_recursive_request_preflight(const ConditionalMomentOptions& conditional_options,
                                                        const CqmomDiagnosticLevel diagnostic_level, internal::RecursiveQuadratureResult& result)
{
    if (!valid_conditional_options(conditional_options))
    {
        record_failure(result, internal::RecursiveQuadratureStatus::invalid_input, {}, 0, "Conditional moment options are invalid.");
        return false;
    }
    if (!valid_diagnostic_level(diagnostic_level))
    {
        record_failure(result, internal::RecursiveQuadratureStatus::invalid_input, {}, 0, "CQMOM diagnostic level is invalid.");
        return false;
    }
    return true;
}

// The node count limit of a branch, from its record if it has one. The base
// node count of a record is read only for a generalized coordinate, whose N_G
// nodes can rest on any base node count up to its node count.
struct BranchNodeCountLimit
{
    std::size_t ceiling = 0;
    std::optional<std::size_t> active_node_count;
    std::optional<std::size_t> base_node_count;
};

[[nodiscard]] bool path_has_prefix(const ConditioningPath& path, const ConditioningPath& prefix)
{
    if (prefix.size() > path.size())
    {
        return false;
    }
    for (std::size_t level = 0; level < prefix.size(); ++level)
    {
        if (path.node_index_at_level(level) != prefix.node_index_at_level(level))
        {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool branch_limit_invalidated(const ConditioningPath& parent_path, const std::vector<ConditioningPath>& invalidated_prefixes)
{
    for (const ConditioningPath& prefix : invalidated_prefixes)
    {
        if (path_has_prefix(parent_path, prefix))
        {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool parent_path_less(const CqmomActiveBranchCount& lhs, const CqmomActiveBranchCount& rhs) noexcept
{
    return lhs.parent_path < rhs.parent_path;
}

// Checks that `active_branch_counts`, sorted by parent path, hold exactly one
// record for every branch of the topology they describe, each within the
// configured capacity. The record of a generalized coordinate also needs a base
// node count from 1 to its node count, and either N_G nodes or the classical
// rule of its base node count. In that order every branch follows its parent,
// and the latest record one level up is its parent if the parent has a record
// at all, so a single pass decides which records are reachable.
void validate_active_branch_counts(const PhaseSpaceHierarchy& hierarchy, const std::vector<CqmomActiveBranchCount>& active_branch_counts)
{
    internal::performance::record_active_count_validation();
    const std::size_t dimensions = hierarchy.number_of_dimensions();
    for (const CqmomActiveBranchCount& count : active_branch_counts)
    {
        if (count.conditioning_level >= dimensions)
        {
            throw std::invalid_argument("CQMOM active branch count metadata contains a conditioning level outside the hierarchy.");
        }
        if (count.parent_path.size() != count.conditioning_level)
        {
            throw std::invalid_argument("CQMOM active branch count metadata parent path length must match its conditioning level.");
        }
        const std::size_t expected_dimension = hierarchy.conditioning_order()[count.conditioning_level];
        if (count.phase_space_dimension != expected_dimension)
        {
            throw std::invalid_argument("CQMOM active branch count metadata phase-space dimension does not match the conditioning order.");
        }
        const std::size_t maximum_node_count = hierarchy.maximum_node_counts()[expected_dimension];
        if (count.configured_node_count != maximum_node_count)
        {
            throw std::invalid_argument("CQMOM active branch count metadata does not match the configured hierarchy node count.");
        }
        if (count.active_node_count == 0 || count.active_node_count > maximum_node_count)
        {
            throw std::invalid_argument("CQMOM active branch count metadata is outside the configured node-count capacity.");
        }
        if (internal::coordinate_family(hierarchy, expected_dimension) == QmomFamily::generalized &&
            (count.base_node_count == 0 || count.base_node_count > hierarchy.node_counts()[expected_dimension] ||
             (count.active_node_count != maximum_node_count && count.active_node_count != count.base_node_count)))
        {
            throw std::invalid_argument("CQMOM active branch count metadata of a generalized coordinate has an invalid base node count.");
        }
    }
    for (std::size_t index = 1; index < active_branch_counts.size(); ++index)
    {
        if (active_branch_counts[index].parent_path == active_branch_counts[index - 1].parent_path)
        {
            throw std::invalid_argument("CQMOM active branch count metadata contains duplicate entries for a branch.");
        }
    }

    // The latest record seen at each level, and whether it is reachable.
    std::vector<const CqmomActiveBranchCount*> latest(dimensions, nullptr);
    std::vector<bool> latest_reachable(dimensions, false);
    std::size_t reachable_records = 0;
    std::size_t reachable_branches = 1;
    for (const CqmomActiveBranchCount& count : active_branch_counts)
    {
        const std::size_t level = count.conditioning_level;
        bool reachable = level == 0;
        if (level > 0 && latest[level - 1] != nullptr && latest_reachable[level - 1])
        {
            const ConditioningPath& parent_path = latest[level - 1]->parent_path;
            reachable = count.parent_path.node_index_at_level(level - 1) < latest[level - 1]->active_node_count;
            for (std::size_t ancestor = 0; reachable && ancestor + 1 < level; ++ancestor)
            {
                reachable = count.parent_path.node_index_at_level(ancestor) == parent_path.node_index_at_level(ancestor);
            }
        }
        latest[level] = &count;
        latest_reachable[level] = reachable;
        if (reachable)
        {
            ++reachable_records;
            if (level + 1 < dimensions)
            {
                reachable_branches += count.active_node_count;
            }
        }
    }
    if (reachable_records < reachable_branches)
    {
        throw std::invalid_argument("CQMOM active branch count metadata is missing a reachable branch.");
    }
    if (reachable_records != active_branch_counts.size())
    {
        throw std::invalid_argument("CQMOM active branch count metadata contains unreachable or stale branches.");
    }
}

// `active_counts` is null for an unconstrained reconstruction and otherwise
// sorted by parent path. A parent path names one branch, since its length is
// the conditioning level.
[[nodiscard]] BranchNodeCountLimit recursive_branch_node_count_limit(const std::vector<CqmomActiveBranchCount>* const active_counts,
                                                                     const ConditioningPath& parent_path, const std::size_t maximum_node_count,
                                                                     const std::vector<ConditioningPath>& invalidated_prefixes)
{
    if (active_counts == nullptr || branch_limit_invalidated(parent_path, invalidated_prefixes))
    {
        return {maximum_node_count, std::nullopt, std::nullopt};
    }
    const auto active = std::lower_bound(active_counts->begin(), active_counts->end(), parent_path,
                                         [](const CqmomActiveBranchCount& count, const ConditioningPath& path) { return count.parent_path < path; });
    if (active == active_counts->end() || active->parent_path != parent_path)
    {
        throw std::invalid_argument("CQMOM active branch count metadata is missing a reachable branch.");
    }
    return {active->active_node_count, active->active_node_count, active->base_node_count};
}

// The quadrature of a branch with at most node_ceiling nodes, for a coordinate
// of the given family and node count. A hyperbolic coordinate reconstructs its
// full n + 1 nodes with HyQMOM of node count n, and fewer nodes classically,
// since HyQMOM of node count k returns up to k + 1 nodes, as for a QMOM state.
[[nodiscard]] Quadrature1D compute_branch_quadrature(std::vector<double> moments, const std::size_t node_ceiling, const QmomFamily family,
                                                     const std::size_t node_count, const WheelerOptions& wheeler_options,
                                                     const double coordinate_scale)
{
    if (family == QmomFamily::hyperbolic && node_ceiling == node_count + 1)
    {
        return internal::compute_hyperbolic_conditional_quadrature(MomentSet(std::move(moments)), node_count, wheeler_options, coordinate_scale);
    }
    return internal::compute_conditional_quadrature(MomentSet(std::move(moments)), node_ceiling, wheeler_options, coordinate_scale);
}

// The base node count of the quadrature of a branch with returned_node_count
// nodes, as QmomState::base_node_count() defines it: n for the n + 1 nodes of a
// hyperbolic or chyqmom coordinate with node count n, and the number of nodes
// otherwise. The three nodes of a chyqmom coordinate rest on the recurrence of
// its two-node classical quadrature, as the n + 1 nodes of HyQMOM do.
[[nodiscard]] std::size_t branch_base_node_count(const QmomFamily family, const std::size_t node_count, const std::size_t returned_node_count)
{
    const bool node_beyond_the_node_count = family == QmomFamily::hyperbolic || family == QmomFamily::chyqmom;
    return node_beyond_the_node_count && returned_node_count == node_count + 1 ? node_count : returned_node_count;
}

// Checks the abscissa bounds of the coordinates. A hyperbolic coordinate, and a
// generalized one with the normal continuation, take no abscissa bounds, as for
// QMOM. A chyqmom coordinate takes none either.
[[nodiscard]] bool validate_coordinate_support(const PhaseSpaceHierarchy& hierarchy, const CqmomAbscissaBounds& support, std::string& message)
{
    if (support.empty())
    {
        return true;
    }
    if (support.size() != hierarchy.number_of_dimensions())
    {
        message = "CQMOM coordinate_support must be empty or contain one entry per phase-space dimension.";
        return false;
    }
    for (std::size_t dimension = 0; dimension < support.size(); ++dimension)
    {
        if (!support[dimension].has_value())
        {
            continue;
        }
        const QmomFamily family = internal::coordinate_family(hierarchy, dimension);
        if (family == QmomFamily::hyperbolic)
        {
            message = "The hyperbolic QMOM family takes no abscissa bounds.";
            return false;
        }
        if (family == QmomFamily::chyqmom)
        {
            message = "The chyqmom family takes no abscissa bounds.";
            return false;
        }
        if (family == QmomFamily::generalized &&
            !internal::takes_abscissa_bounds(hierarchy.families().coordinates[dimension].generalized_options.continuation))
        {
            message = "The normal continuation of the generalized QMOM family takes no abscissa bounds.";
            return false;
        }
        const AbscissaBounds interval = *support[dimension];
        if (!std::isfinite(interval.lower) || !std::isfinite(interval.upper) || !(interval.lower < interval.upper))
        {
            message = "CQMOM coordinate_support bounded intervals must have finite lower < upper values.";
            return false;
        }
    }
    return true;
}

[[nodiscard]] std::optional<AbscissaBounds> support_interval_for_dimension(const CqmomAbscissaBounds& support,
                                                                           const std::size_t phase_space_dimension)
{
    if (support.empty())
    {
        return std::nullopt;
    }
    return support.at(phase_space_dimension);
}

void record_bounded_candidate_diagnostics(internal::RecursiveQuadratureBranchDiagnostics& diagnostics,
                                          const internal::BoundedQuadratureCandidate& candidate, const AbscissaBounds interval,
                                          const std::optional<std::size_t> previous_active_node_count, const std::size_t accepted_fallback_node_count)
{
    diagnostics.bounded_support_checked = true;
    diagnostics.bounded_support_interval_present = true;
    diagnostics.bounded_support_interval = interval;
    diagnostics.bounded_previous_active_node_count = previous_active_node_count;
    diagnostics.bounded_candidate_node_count = candidate.node_count;
    diagnostics.bounded_candidate_attempt_type = candidate.attempt_type;
    diagnostics.bounded_accepted_fallback_node_count = accepted_fallback_node_count;
    if (candidate.inversion_attempted)
    {
        diagnostics.bounded_returned_nodes = candidate.quadrature.abscissas;
        diagnostics.bounded_returned_weights = candidate.quadrature.weights;
    }
}

[[nodiscard]] bool branch_growth_trial_allowed(bool allow_active_branch_count_growth, const WheelerOptions& wheeler_options,
                                               const BranchNodeCountLimit& limit, std::size_t maximum_node_count, const Quadrature1D& current);

[[nodiscard]] bool branch_growth_trial_allowed(const bool allow_active_branch_count_growth, const WheelerOptions& wheeler_options,
                                               const BranchNodeCountLimit& limit, const std::size_t maximum_node_count, const Quadrature1D& current)
{
    return allow_active_branch_count_growth && wheeler_options.adaptive && limit.active_node_count.has_value() && current.ok() &&
           current.weights.size() == *limit.active_node_count && *limit.active_node_count < maximum_node_count;
}

} // namespace

std::size_t product_extents(const std::vector<std::size_t>& extents)
{
    validate_positive_extents(extents, "Extents");

    std::size_t product = 1;
    for (const std::size_t extent : extents)
    {
        product = checked_multiply(product, extent);
    }
    return product;
}

std::size_t flatten_multi_index(const MultiIndexView multi_index, const std::vector<std::size_t>& extents)
{
    (void)product_extents(extents);
    if (multi_index.size() != extents.size())
    {
        throw std::invalid_argument("Multi-index rank must match extents rank.");
    }

    std::size_t flat_index = 0;
    for (std::size_t axis = 0; axis < extents.size(); ++axis)
    {
        if (multi_index[axis] >= extents[axis])
        {
            throw std::out_of_range("Multi-index component is outside its extent.");
        }
        flat_index = checked_multiply(flat_index, extents[axis]) + multi_index[axis];
    }
    return flat_index;
}

MultiIndex unflatten_multi_index(const std::size_t flat_index, const std::vector<std::size_t>& extents)
{
    const std::size_t total = product_extents(extents);
    if (flat_index >= total)
    {
        throw std::out_of_range("Flat index is outside the indexed extent product.");
    }

    MultiIndex multi_index(extents.size(), 0);
    std::size_t remainder = flat_index;
    for (std::size_t reverse_axis = extents.size(); reverse_axis > 0; --reverse_axis)
    {
        const std::size_t axis = reverse_axis - 1;
        multi_index[axis] = remainder % extents[axis];
        remainder /= extents[axis];
    }
    return multi_index;
}

bool operator==(const MultiIndexView& lhs, const MultiIndexView& rhs) noexcept
{
    return lhs.size() == rhs.size() && std::equal(lhs.begin(), lhs.end(), rhs.begin());
}

bool operator!=(const MultiIndexView& lhs, const MultiIndexView& rhs) noexcept
{
    return !(lhs == rhs);
}

bool operator==(const MultiIndexView& lhs, const MultiIndex& rhs) noexcept
{
    return lhs.size() == rhs.size() && std::equal(lhs.begin(), lhs.end(), rhs.begin());
}

bool operator==(const MultiIndex& lhs, const MultiIndexView& rhs) noexcept
{
    return rhs == lhs;
}

bool operator!=(const MultiIndexView& lhs, const MultiIndex& rhs) noexcept
{
    return !(lhs == rhs);
}

bool operator!=(const MultiIndex& lhs, const MultiIndexView& rhs) noexcept
{
    return !(rhs == lhs);
}

MultiIndexTable::MultiIndexTable(const std::size_t rank, std::vector<std::size_t> values) : values_(std::move(values)), rank_(rank)
{
    if (rank_ == 0)
    {
        if (!values_.empty())
        {
            throw std::invalid_argument("A rank-zero multi-index table must be empty.");
        }
        return;
    }
    if (values_.size() % rank_ != 0)
    {
        throw std::invalid_argument("Multi-index table storage must contain a whole number of equal-rank indices.");
    }
}

MultiIndexTable::MultiIndexTable(const std::vector<MultiIndex>& indices)
{
    if (indices.empty())
    {
        return;
    }
    rank_ = indices.front().size();
    values_.reserve(indices.size() * rank_);
    for (const MultiIndex& index : indices)
    {
        if (index.size() != rank_)
        {
            throw std::invalid_argument("Multi-index table entries must all have the same rank.");
        }
        values_.insert(values_.end(), index.begin(), index.end());
    }
}

MultiIndexView MultiIndexTable::at(const std::size_t row) const
{
    if (row >= size())
    {
        throw std::out_of_range("Multi-index table row is outside the table.");
    }
    return (*this)[row];
}

void MultiIndexTable::push_back(const MultiIndex& index)
{
    push_back(MultiIndexView(index.data(), index.size()));
}

void MultiIndexTable::push_back(const MultiIndexView index)
{
    if (values_.empty() && rank_ == 0)
    {
        rank_ = index.size();
    }
    if (index.size() != rank_)
    {
        throw std::invalid_argument("Multi-index table entries must all have the same rank.");
    }
    values_.insert(values_.end(), index.begin(), index.end());
}

void MultiIndexTable::pop_back()
{
    if (values_.empty())
    {
        throw std::out_of_range("Cannot remove an index from an empty multi-index table.");
    }
    values_.resize(values_.size() - rank_);
}

void MultiIndexTable::reserve(const std::size_t rows)
{
    values_.reserve(rows * rank_);
}

void MultiIndexTable::clear() noexcept
{
    values_.clear();
}

std::vector<MultiIndex> MultiIndexTable::to_multi_indices() const
{
    std::vector<MultiIndex> indices;
    indices.reserve(size());
    for (std::size_t row = 0; row < size(); ++row)
    {
        indices.push_back((*this)[row].to_multi_index());
    }
    return indices;
}

bool operator==(const MultiIndexTable& lhs, const MultiIndexTable& rhs) noexcept
{
    return lhs.rank() == rhs.rank() && lhs.values() == rhs.values();
}

bool operator!=(const MultiIndexTable& lhs, const MultiIndexTable& rhs) noexcept
{
    return !(lhs == rhs);
}

std::vector<MultiIndex> enumerate_multi_indices(const std::vector<std::size_t>& extents)
{
    const std::size_t total = product_extents(extents);
    std::vector<MultiIndex> indices;
    indices.reserve(total);
    for (std::size_t flat_index = 0; flat_index < total; ++flat_index)
    {
        indices.push_back(unflatten_multi_index(flat_index, extents));
    }
    return indices;
}

PhaseSpaceHierarchy::PhaseSpaceHierarchy(std::vector<std::size_t> node_counts)
    : node_counts_(std::move(node_counts)), conditioning_order_(default_conditioning_order(node_counts_.size())),
      total_nodes_(product_extents(node_counts_))
{
    validate_conditioning_order(conditioning_order_, node_counts_.size());
}

PhaseSpaceHierarchy::PhaseSpaceHierarchy(std::vector<std::size_t> node_counts, std::vector<std::size_t> conditioning_order)
    : node_counts_(std::move(node_counts)), conditioning_order_(std::move(conditioning_order)), total_nodes_(product_extents(node_counts_))
{
    validate_conditioning_order(conditioning_order_, node_counts_.size());
}

// The delegated constructor leaves the families and the maximum node counts
// empty, which makes every coordinate classical. A hyperbolic coordinate with
// node count n holds up to n + 1 nodes, a generalized coordinate up to its N_G nodes,
// and the total follows the maximum node counts.
PhaseSpaceHierarchy::PhaseSpaceHierarchy(std::vector<std::size_t> node_counts, std::vector<std::size_t> conditioning_order,
                                         HierarchyFamilies families)
    : PhaseSpaceHierarchy(std::move(node_counts), std::move(conditioning_order))
{
    families_ = validated_families(std::move(families), node_counts_, conditioning_order_);
    if (families_.coordinates.empty())
    {
        return;
    }
    maximum_node_counts_ = node_counts_;
    for (std::size_t dimension = 0; dimension < number_of_dimensions(); ++dimension)
    {
        switch (families_.coordinates[dimension].family)
        {
        case QmomFamily::classical:
            break;
        case QmomFamily::hyperbolic:
        case QmomFamily::chyqmom:
            maximum_node_counts_[dimension] = node_counts_[dimension] + 1;
            break;
        case QmomFamily::generalized:
            maximum_node_counts_[dimension] = families_.coordinates[dimension].generalized_options.node_count;
            break;
        }
    }
    total_nodes_ = product_extents(maximum_node_counts_);
}

const HierarchyFamilies& PhaseSpaceHierarchy::families() const noexcept
{
    return families_;
}

std::size_t PhaseSpaceHierarchy::node_count(const std::size_t dimension) const
{
    if (dimension >= node_counts_.size())
    {
        throw std::out_of_range("Phase-space dimension is out of range.");
    }
    return node_counts_[dimension];
}

std::vector<std::size_t> PhaseSpaceHierarchy::moment_extents() const
{
    // The number of moments the family of each coordinate reads.
    std::vector<std::size_t> extents;
    extents.reserve(node_counts_.size());
    for (std::size_t dimension = 0; dimension < node_counts_.size(); ++dimension)
    {
        const std::optional<std::size_t> extent =
            internal::qmom_required_moment_count(node_counts_[dimension], internal::coordinate_family(*this, dimension));
        if (!extent.has_value())
        {
            throw std::invalid_argument("Index extents overflow size_t.");
        }
        extents.push_back(*extent);
    }
    return extents;
}

std::size_t PhaseSpaceHierarchy::flatten_node_index(const MultiIndexView node_index) const
{
    if (node_index.size() != number_of_dimensions())
    {
        throw std::invalid_argument("Node multi-index rank must match the hierarchy dimension.");
    }
    return flatten_multi_index(node_index, maximum_node_counts());
}

MultiIndex PhaseSpaceHierarchy::unflatten_node_index(const std::size_t flat_index) const
{
    return unflatten_multi_index(flat_index, maximum_node_counts());
}

CqmomMomentLayout create_cqmom_moment_layout(const PhaseSpaceHierarchy& hierarchy)
{
    internal::performance::record_moment_layout_build();
    const std::size_t dimensions = hierarchy.number_of_dimensions();
    const std::vector<std::size_t>& order = hierarchy.conditioning_order();

    std::vector<MultiIndex> indices;
    // Every level enumerates a sub-box of the same index space, so the levels
    // overlap and the union has to be deduplicated. The widest any phase-space
    // axis gets is the Wheeler span it spans while it is the active axis, its
    // moment extent, which bounds the code used to test for duplicates.
    const std::vector<std::size_t> index_bounds = hierarchy.moment_extents();
    std::vector<std::size_t> seen_codes;
    for (std::size_t level = 0; level < dimensions; ++level)
    {
        // Required moments are enumerated in conditioning order for one
        // recursive level at a time: previous axes span the parent orders of
        // their coordinate, the active axis spans the moments its family reads,
        // and later axes stay at order zero until they become active. The first
        // chyqmom level differs, as described below.
        const bool chyqmom_level = internal::coordinate_family(hierarchy, order[level]) == QmomFamily::chyqmom;
        std::vector<std::size_t> ordered_ranges(dimensions, 1);
        for (std::size_t axis = 0; axis < dimensions; ++axis)
        {
            const std::size_t phase_space_dimension = order[axis];
            if (axis < level)
            {
                ordered_ranges[axis] = internal::mixed_parent_order_count(hierarchy, phase_space_dimension);
            }
            else if (axis == level && !chyqmom_level)
            {
                ordered_ranges[axis] = index_bounds[phase_space_dimension];
            }
        }

        const std::size_t level_index_count = product_extents(ordered_ranges);
        if (chyqmom_level)
        {
            // CHyQMOM reconstructs the chyqmom coordinates, which are the last
            // in conditioning order, from a set of moments of its own,
            // conditioned on a node of the parents where there are parents,
            // and its later levels receive child statistics instead of
            // conditional moments. The first chyqmom level therefore holds that
            // set for every combination of the parent orders, so that the
            // conditional solve of the last parent gives each of its nodes the
            // set, and the later chyqmom levels need no moments of their own.
            const std::vector<MultiIndex> chyqmom_indices = chyqmom_moment_indices(hierarchy);
            for (std::size_t flat_index = 0; flat_index < level_index_count; ++flat_index)
            {
                const MultiIndex prefix = from_ordered_index(unflatten_multi_index(flat_index, ordered_ranges), order);
                for (const MultiIndex& chyqmom_index : chyqmom_indices)
                {
                    MultiIndex phase_space_index = chyqmom_index;
                    for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                    {
                        phase_space_index[dimension] += prefix[dimension];
                    }
                    internal::append_unique_index(indices, seen_codes, index_bounds, std::move(phase_space_index));
                }
            }
            break;
        }
        for (std::size_t flat_index = 0; flat_index < level_index_count; ++flat_index)
        {
            const MultiIndex ordered_index = unflatten_multi_index(flat_index, ordered_ranges);
            // Public layouts store phase-space-order indices even though the
            // recursive enumeration is performed in conditioning order.
            internal::append_unique_index(indices, seen_codes, index_bounds, from_ordered_index(ordered_index, order));
        }
    }

    return CqmomMomentLayout{hierarchy, MultiIndexTable(std::move(indices))};
}

CqmomMomentData::CqmomMomentData(CqmomMomentLayout moment_layout, std::vector<double> moment_values)
    : layout(std::move(moment_layout)), values(std::move(moment_values))
{
}

bool CqmomMomentData::contains_required_index(const MultiIndexView index) const
{
    return std::find(layout.required_indices.begin(), layout.required_indices.end(), index) != layout.required_indices.end();
}

double CqmomMomentData::moment(const MultiIndexView index) const
{
    if (values.size() != layout.required_indices.size())
    {
        throw std::invalid_argument("CQMOM moment data values must match the layout size.");
    }

    const auto found = std::find(layout.required_indices.begin(), layout.required_indices.end(), index);
    if (found == layout.required_indices.end())
    {
        throw std::out_of_range("Requested moment is not part of the CQMOM moment layout.");
    }

    return values[static_cast<std::size_t>(std::distance(layout.required_indices.begin(), found))];
}

CqmomMomentData extract_cqmom_moments(const RawMomentTensor& moment_tensor, const CqmomMomentLayout& layout)
{
    if (moment_tensor.extents.size() != layout.hierarchy.number_of_dimensions())
    {
        throw std::invalid_argument("The rank of the full tensor of raw moments must match the CQMOM moment layout dimension count.");
    }

    const std::size_t expected_values = product_extents(moment_tensor.extents);
    if (moment_tensor.values.size() != expected_values)
    {
        throw std::invalid_argument("The value count of the full tensor of raw moments does not match its extents.");
    }

    std::vector<double> values;
    values.reserve(layout.required_indices.size());
    for (const MultiIndexView index : layout.required_indices)
    {
        if (!internal::multi_index_within_extents(index, moment_tensor.extents))
        {
            throw std::out_of_range("The full tensor of raw moments does not contain a required CQMOM moment.");
        }
        values.push_back(moment_tensor.values[flatten_multi_index(index, moment_tensor.extents)]);
    }

    return CqmomMomentData{layout, std::move(values)};
}

CqmomMomentData create_cqmom_moment_data(const CqmomMomentLayout& layout, const SelectedRawMomentResult& result)
{
    if (!result.ok())
    {
        throw std::invalid_argument("Selected raw moment result must be successful before conversion to CQMOM moment data.");
    }
    if (MultiIndexTable(result.indices) != layout.required_indices)
    {
        throw std::invalid_argument("Selected raw moment indices must exactly match the CQMOM moment layout.");
    }
    if (result.values.size() != layout.required_indices.size())
    {
        throw std::invalid_argument("Selected raw moment value count must match the CQMOM moment layout size.");
    }
    if (!internal::all_finite(result.values))
    {
        throw std::invalid_argument("Selected raw moment values must be finite before conversion to CQMOM moment data.");
    }

    return CqmomMomentData{layout, result.values};
}

std::vector<MultiIndex> enumerate_quadrature_node_multi_indices(const PhaseSpaceHierarchy& hierarchy)
{
    std::vector<MultiIndex> indices;
    indices.reserve(hierarchy.total_nodes());
    const std::vector<std::size_t> traversal_extents = ordered_extents(hierarchy.maximum_node_counts(), hierarchy.conditioning_order());
    for (std::size_t flat_index = 0; flat_index < hierarchy.total_nodes(); ++flat_index)
    {
        indices.push_back(from_ordered_index(unflatten_multi_index(flat_index, traversal_extents), hierarchy.conditioning_order()));
    }
    return indices;
}

namespace
{

[[nodiscard]] ConditioningPathTable rectangular_terminal_paths(const PhaseSpaceHierarchy& hierarchy)
{
    const std::size_t levels = hierarchy.number_of_dimensions();
    std::vector<std::size_t> node_indices;
    node_indices.reserve(hierarchy.total_nodes() * levels);

    // Row-major walk over node indices using one reusable buffer.
    // enumerate_multi_indices would heap-allocate one MultiIndex per terminal
    // node purely to iterate over them.
    const std::vector<std::size_t>& extents = hierarchy.maximum_node_counts();
    const std::vector<std::size_t>& conditioning_order = hierarchy.conditioning_order();
    MultiIndex node_index(extents.size(), 0);
    for (std::size_t flat_index = 0; flat_index < hierarchy.total_nodes(); ++flat_index)
    {
        for (std::size_t level = 0; level < levels; ++level)
        {
            node_indices.push_back(node_index[conditioning_order[level]]);
        }
        for (std::size_t reverse_axis = extents.size(); reverse_axis > 0; --reverse_axis)
        {
            if (++node_index[reverse_axis - 1] < extents[reverse_axis - 1])
            {
                break;
            }
            node_index[reverse_axis - 1] = 0;
        }
    }
    return ConditioningPathTable(levels, std::move(node_indices));
}

} // namespace

namespace internal
{

RecursiveQuadrature::RecursiveQuadrature(PhaseSpaceHierarchy hierarchy, const bool adaptive_branch_counts_enabled)
    : hierarchy_(std::move(hierarchy)), adaptive_branch_counts_enabled_(adaptive_branch_counts_enabled),
      rectangular_storage_(!adaptive_branch_counts_enabled)
{
    const std::size_t dimensions = hierarchy_.number_of_dimensions();
    if (adaptive_branch_counts_enabled_)
    {
        abscissas_.resize(dimensions);
        terminal_paths_ = ConditioningPathTable(dimensions, {});
        return;
    }
    weights_.assign(hierarchy_.total_nodes(), 0.0);
    abscissas_.assign(dimensions, std::vector<double>(hierarchy_.total_nodes(), 0.0));
    terminal_paths_ = rectangular_terminal_paths(hierarchy_);
}

RecursiveQuadrature::RecursiveQuadrature(PhaseSpaceHierarchy hierarchy, std::vector<double> weights, std::vector<std::vector<double>> abscissas)
    : hierarchy_(std::move(hierarchy)), weights_(std::move(weights)), abscissas_(std::move(abscissas)),
      terminal_paths_(rectangular_terminal_paths(hierarchy_))
{
    if (weights_.size() != hierarchy_.total_nodes())
    {
        throw std::invalid_argument("Recursive quadrature must contain one weight per quadrature node.");
    }
    validate_abscissas(hierarchy_, abscissas_);
}

const PhaseSpaceHierarchy& RecursiveQuadrature::hierarchy() const noexcept
{
    return hierarchy_;
}

std::size_t RecursiveQuadrature::number_of_dimensions() const noexcept
{
    return hierarchy_.number_of_dimensions();
}

std::size_t RecursiveQuadrature::total_nodes() const noexcept
{
    return weights_.size();
}

const std::vector<double>& RecursiveQuadrature::weights() const noexcept
{
    return weights_;
}

const std::vector<std::vector<double>>& RecursiveQuadrature::abscissas() const noexcept
{
    return abscissas_;
}

bool RecursiveQuadrature::adaptive_branch_counts_enabled() const noexcept
{
    return adaptive_branch_counts_enabled_;
}

bool RecursiveQuadrature::has_rectangular_storage() const noexcept
{
    return rectangular_storage_;
}

const ConditioningPathTable& RecursiveQuadrature::terminal_paths() const noexcept
{
    return terminal_paths_;
}

double RecursiveQuadrature::weight(const MultiIndex& node_index) const
{
    if (!rectangular_storage_)
    {
        throw std::logic_error("Ragged recursive quadrature cannot be addressed by rectangular node multi-index.");
    }
    return weights_.at(hierarchy_.flatten_node_index(node_index));
}

double RecursiveQuadrature::abscissa(const std::size_t dimension, const MultiIndex& node_index) const
{
    if (!rectangular_storage_)
    {
        throw std::logic_error("Ragged recursive quadrature cannot be addressed by rectangular node multi-index.");
    }
    if (dimension >= number_of_dimensions())
    {
        throw std::out_of_range("Phase-space dimension is out of range.");
    }
    return abscissas_[dimension].at(hierarchy_.flatten_node_index(node_index));
}

std::vector<double> RecursiveQuadrature::node(const MultiIndex& node_index) const
{
    std::vector<double> values(number_of_dimensions(), 0.0);
    for (std::size_t dimension = 0; dimension < number_of_dimensions(); ++dimension)
    {
        values[dimension] = abscissa(dimension, node_index);
    }
    return values;
}

void RecursiveQuadrature::set_weight(const MultiIndex& node_index, const double weight)
{
    if (!rectangular_storage_)
    {
        throw std::logic_error("Ragged recursive quadrature cannot be addressed by rectangular node multi-index.");
    }
    weights_.at(hierarchy_.flatten_node_index(node_index)) = weight;
}

void RecursiveQuadrature::set_abscissa(const std::size_t dimension, const MultiIndex& node_index, const double value)
{
    if (!rectangular_storage_)
    {
        throw std::logic_error("Ragged recursive quadrature cannot be addressed by rectangular node multi-index.");
    }
    if (dimension >= number_of_dimensions())
    {
        throw std::out_of_range("Phase-space dimension is out of range.");
    }
    abscissas_[dimension].at(hierarchy_.flatten_node_index(node_index)) = value;
}

RecursiveQuadrature::Storage RecursiveQuadrature::release_storage()
{
    return Storage{std::move(hierarchy_), std::move(weights_), std::move(abscissas_), std::move(terminal_paths_)};
}

void RecursiveQuadrature::set_terminal_quadrature(std::vector<double> weights, std::vector<std::vector<double>> abscissas,
                                                  ConditioningPathTable paths)
{
    if (abscissas.size() != number_of_dimensions())
    {
        throw std::invalid_argument("Terminal quadrature must store abscissas for every phase-space dimension.");
    }
    for (const std::vector<double>& dimension_abscissas : abscissas)
    {
        if (dimension_abscissas.size() != weights.size())
        {
            throw std::invalid_argument("Every terminal abscissa dimension must contain one value per terminal node.");
        }
    }
    if (paths.size() != weights.size())
    {
        throw std::invalid_argument("Terminal paths must contain one value per terminal node.");
    }

    weights_ = std::move(weights);
    abscissas_ = std::move(abscissas);
    terminal_paths_ = std::move(paths);
    rectangular_storage_ = !adaptive_branch_counts_enabled_;
}

namespace
{

// The recursive traversal behind both entry points. They have checked the
// request's options and moment values. The moment data carries the canonical
// CQMOM moment layout of `request.hierarchy`, as does any prepared metadata the
// request holds.
RecursiveQuadratureResult compute_recursive_quadrature_from_validated_moment_data(const RecursiveQuadratureMomentDataRequest& request)
{
    const WheelerOptions& wheeler_options = request.wheeler_options;
    internal::performance::record_cqmom_reconstruction();
    // Recursive CQMOM traversal:
    // 1. adapt root moments into conditioning-order branch storage;
    // 2. run Wheeler on the leading axis of each branch;
    // 3. reconstruct child conditional moments for the remaining axes;
    // 4. multiply local weights along each path to assemble terminal nodes.
    // In a CHyQMOM block, steps 2 and 3 are the three-node HyQMOM of each
    // chyqmom coordinate and the statistics of the children of a block level.
    RecursiveQuadratureResult result = create_recursive_result(request.hierarchy, wheeler_options.adaptive);
    const std::size_t dimensions = request.hierarchy.number_of_dimensions();

    std::string coordinate_support_message;
    if (!validate_coordinate_support(request.hierarchy, request.coordinate_support, coordinate_support_message))
    {
        record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, coordinate_support_message);
        return result;
    }
    if (const char* error = internal::chyqmom_error(request.hierarchy.families(), wheeler_options.adaptive); error != nullptr)
    {
        record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, error);
        return result;
    }
    // Branches are looked up by parent path, so counts in another order are
    // sorted into a copy. Counts a reconstruction recorded are already sorted.
    const std::vector<CqmomActiveBranchCount>* active_counts = nullptr;
    std::vector<CqmomActiveBranchCount> sorted_active_counts;
    if (wheeler_options.adaptive && !request.active_branch_counts.empty())
    {
        active_counts = &request.active_branch_counts;
        if (!std::is_sorted(active_counts->begin(), active_counts->end(), parent_path_less))
        {
            sorted_active_counts = request.active_branch_counts;
            std::sort(sorted_active_counts.begin(), sorted_active_counts.end(), parent_path_less);
            active_counts = &sorted_active_counts;
        }
        try
        {
            validate_active_branch_counts(request.hierarchy, *active_counts);
        }
        catch (const std::exception& ex)
        {
            record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, ex.what());
            return result;
        }
    }
    BranchMomentSlice root_slice;
    std::shared_ptr<const BranchMomentLayout> dynamic_root_branch_layout;
    try
    {
        // Given metadata is used, and must have been prepared for the same
        // adaptivity: an adaptive tree covers every parent node count a branch
        // can return, a fixed one only the maximum node count. Without metadata
        // the branch layouts are built for this reconstruction.
        if (request.prepared_metadata != nullptr)
        {
            const PreparedCqmomMetadata& metadata = *request.prepared_metadata;
            if (metadata.adaptive_branch_counts != wheeler_options.adaptive)
            {
                throw std::invalid_argument("Prepared CQMOM metadata does not match the adaptivity of the reconstruction.");
            }
            internal::performance::record_cqmom_prepared_metadata_use();
            root_slice = create_ordered_root_slice(request.moments, *metadata.root_branch_layout);
        }
        else
        {
            internal::performance::record_cqmom_dynamic_metadata_build();
            dynamic_root_branch_layout = internal::create_ordered_root_layout(request.moments.layout, wheeler_options.adaptive);
            root_slice = create_ordered_root_slice(request.moments, *dynamic_root_branch_layout);
        }
    }
    catch (const std::exception& ex)
    {
        record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, ex.what());
        return result;
    }

    // The root inverts the marginal moments of the first coordinate, which are
    // data. Every later level inverts conditional moments, whose rounding is
    // relative to the scale of their coordinate. Only adaptive reduction uses
    // the scales.
    const std::vector<double> coordinate_scales =
        wheeler_options.adaptive ? cqmom_coordinate_scales(request.moments) : std::vector<double>(dimensions, 0.0);

    std::vector<BranchState> current_branches;
    current_branches.push_back(BranchState{{}, 1.0, std::vector<double>(dimensions, 0.0), std::move(root_slice), {}});

    std::vector<double> terminal_weights;
    std::vector<std::vector<double>> terminal_abscissas(dimensions);
    ConditioningPathTable terminal_paths(dimensions, {});
    std::vector<ConditioningPath> invalidated_active_count_prefixes;

    for (std::size_t level = 0; level < dimensions; ++level)
    {
        const std::size_t phase_space_dimension = request.hierarchy.conditioning_order()[level];
        const std::size_t maximum_node_count = request.hierarchy.maximum_node_counts()[phase_space_dimension];
        const QmomFamily family = coordinate_family(request.hierarchy, phase_space_dimension);
        const std::size_t node_count = request.hierarchy.node_counts()[phase_space_dimension];
        const double coordinate_scale = level == 0 ? 0.0 : coordinate_scales[phase_space_dimension];
        // CHyQMOM reconstructs the levels of the chyqmom coordinates. The first
        // of them reconstructs its coordinate from moments, and every later one
        // from the statistics that its parent passed. A chyqmom level whose
        // next coordinate is also a chyqmom coordinate computes the statistics
        // of its children instead of their conditional moments. With three
        // chyqmom coordinates, the first level computes those of the second
        // and the third coordinate and their conditional correlation (Patel,
        // Desjardins & Fox 2019, section 4.1), and the second level those of
        // the third coordinate at its nodes (Appendix A.3).
        const bool block_level = family == QmomFamily::chyqmom;
        const bool first_block_level =
            block_level &&
            (level == 0 || coordinate_family(request.hierarchy, request.hierarchy.conditioning_order()[level - 1]) != QmomFamily::chyqmom);
        const bool block_parent = block_level && level + 1 < dimensions &&
                                  coordinate_family(request.hierarchy, request.hierarchy.conditioning_order()[level + 1]) == QmomFamily::chyqmom;
        const bool pair_parent = first_block_level && level + 2 < dimensions &&
                                 coordinate_family(request.hierarchy, request.hierarchy.conditioning_order()[level + 2]) == QmomFamily::chyqmom;
        std::vector<BranchState> next_branches;
        if (level + 1 < dimensions)
        {
            next_branches.reserve(current_branches.size() * maximum_node_count);
        }
        else
        {
            // Every branch of the last level gives at most its maximum node
            // count of terminal nodes.
            const std::size_t most_terminal_nodes = current_branches.size() * maximum_node_count;
            terminal_weights.reserve(most_terminal_nodes);
            for (std::vector<double>& abscissas : terminal_abscissas)
            {
                abscissas.reserve(most_terminal_nodes);
            }
            terminal_paths.reserve(most_terminal_nodes);
        }

        for (const BranchState& branch : current_branches)
        {
            BranchNodeCountLimit node_count_limit{maximum_node_count, std::nullopt, std::nullopt};
            try
            {
                // A block level takes as many nodes as its moments or
                // statistics give, up to its maximum node count, whatever the
                // active counts of a previous reconstruction.
                node_count_limit = recursive_branch_node_count_limit(block_level ? nullptr : active_counts, branch.path, maximum_node_count,
                                                                     invalidated_active_count_prefixes);
            }
            catch (const std::exception& ex)
            {
                record_failure(result, RecursiveQuadratureStatus::invalid_input, branch.path, level, ex.what());
                return result;
            }
            RecursiveQuadratureBranchDiagnostics branch_diagnostics{};
            branch_diagnostics.conditioning_level = level;
            branch_diagnostics.phase_space_dimension = phase_space_dimension;
            branch_diagnostics.requested_node_count = node_count_limit.ceiling;
            branch_diagnostics.adaptive_branch_counts_enabled = wheeler_options.adaptive;
            // Copying the branch path allocates, and at diagnostic level `none`
            // a successful branch publishes no record at all, so the copy would
            // be built and discarded once per branch per reconstruction. The
            // path is instead materialized here, at the single point every
            // record passes through on its way into `result.diagnostics`, which
            // keeps published records identical at every level.
            const auto publish_branch_diagnostics = [&result, &branch](RecursiveQuadratureBranchDiagnostics& record)
            {
                record.path = branch.path;
                result.diagnostics.push_back(record);
            };

            std::vector<double> moment_sequence;
            try
            {
                // A later block level reads statistics instead of moments.
                if (!block_level || first_block_level)
                {
                    moment_sequence = one_dimensional_moments(branch.moment_slice);
                }
            }
            catch (const std::exception& ex)
            {
                branch_diagnostics.message = ex.what();
                branch_diagnostics.conditional_moment_status = ConditionalMomentStatus::invalid_input;
                publish_branch_diagnostics(branch_diagnostics);
                record_failure(result, RecursiveQuadratureStatus::invalid_input, branch.path, level, ex.what());
                return result;
            }

            Quadrature1D quadrature;
            std::size_t selected_node_count_ceiling = node_count_limit.ceiling;
            bool support_driven_reduction = false;
            // Set for a generalized coordinate only: the base node count its
            // GQMOM reconstruction requested, the one its result rests on, and
            // the abscissas of the classical quadrature on which a continued
            // result rests, through which GCQMOM conditions its children.
            std::size_t requested_base_node_count = 0;
            std::size_t generalized_base_node_count = 0;
            std::vector<double> classical_abscissas;
            // Where a chyqmom level computes the statistics of its children,
            // block_rule holds the three-node HyQMOM rule of its coordinate with
            // the statistics it rests on, from which those statistics start.
            internal::ThreeNodeHyqmom block_rule;
            const std::optional<AbscissaBounds> support_interval = support_interval_for_dimension(request.coordinate_support, phase_space_dimension);
            if (block_level)
            {
                if (first_block_level)
                {
                    // Below the root, the first chyqmom level inverts conditional
                    // moments, so its rule takes the coordinate scale, as the
                    // rule of every other family does there.
                    block_rule = internal::compute_three_node_hyqmom(MomentSet(std::move(moment_sequence)), wheeler_options, coordinate_scale);
                    quadrature = block_rule.quadrature;
                }
                else
                {
                    quadrature = internal::three_node_hyqmom_from_statistics(branch.block_child.statistics, branch.block_child.on_boundary);
                    if (block_parent)
                    {
                        block_rule = internal::ThreeNodeHyqmom{quadrature, branch.block_child.statistics};
                    }
                }
            }
            else if (family == QmomFamily::generalized)
            {
                // As for QMOM, the gamma, lognormal and beta continuations take
                // the abscissa bounds of the coordinate, or the default support
                // of the continuation, and the normal continuation takes none.
                const GeneralizedOptions& generalized_options = request.hierarchy.families().coordinates[phase_space_dimension].generalized_options;
                requested_base_node_count = node_count_limit.base_node_count.value_or(node_count);
                const MomentSet moments(std::move(moment_sequence));
                const auto reconstruct = [&](const std::size_t base_node_count, const bool exact_base_node_count)
                {
                    return internal::takes_abscissa_bounds(generalized_options.continuation)
                               ? internal::compute_bounded_generalized_quadrature(
                                     moments, base_node_count, wheeler_options, generalized_options,
                                     support_interval.value_or(internal::default_continuation_support(generalized_options.continuation)),
                                     exact_base_node_count, coordinate_scale)
                               : internal::compute_generalized_quadrature(moments, base_node_count, wheeler_options, generalized_options,
                                                                          exact_base_node_count, coordinate_scale);
                };
                internal::GeneralizedQuadrature generalized = reconstruct(requested_base_node_count, false);
                // Where growth is allowed, the branch grows as
                // select_post_source_qmom grows a QMOM state. It keeps a result
                // with a smaller base node count, or with the recorded base
                // node count and fewer nodes than recorded, and a result at
                // base node count n. Otherwise one trial requests exactly one
                // more base node and is kept if it gets it.
                if (request.allow_active_branch_count_growth && wheeler_options.adaptive && node_count_limit.active_node_count.has_value() &&
                    generalized.quadrature.ok() && generalized.base_node_count == requested_base_node_count &&
                    generalized.quadrature.weights.size() >= *node_count_limit.active_node_count && requested_base_node_count < node_count)
                {
                    internal::GeneralizedQuadrature growth = reconstruct(requested_base_node_count + 1, true);
                    if (growth.quadrature.ok() && growth.base_node_count == requested_base_node_count + 1)
                    {
                        generalized = std::move(growth);
                    }
                }
                quadrature = std::move(generalized.quadrature);
                generalized_base_node_count = generalized.base_node_count;
                classical_abscissas = std::move(generalized.classical.abscissas);
                selected_node_count_ceiling = maximum_node_count;
                // Fixed mode holds the N_G nodes of a generalized coordinate in
                // every branch, as it holds the n + 1 nodes of a hyperbolic one.
                // On the boundary of moment space, GQMOM returns its classical
                // rule instead, so the branch fails, as a fixed hyperbolic
                // branch fails there.
                if (!wheeler_options.adaptive && quadrature.ok() && quadrature.weights.size() != maximum_node_count)
                {
                    quadrature.status = QuadratureStatus::not_realizable;
                    quadrature.message = "The moments of a fixed generalized branch lie on the boundary of moment space, where its quadrature "
                                         "cannot be continued to the generalized node count.";
                }
                // The bounds of the coordinate are reported as for a classical
                // branch. The candidate fields describe the classical bounded
                // selection and keep their defaults.
                if (support_interval.has_value())
                {
                    branch_diagnostics.bounded_support_checked = true;
                    branch_diagnostics.bounded_support_interval_present = true;
                    branch_diagnostics.bounded_support_interval = *support_interval;
                }
            }
            else if (support_interval.has_value())
            {
                const internal::BoundedQuadratureSelectionRequest bounded_request{
                    node_count_limit.active_node_count.value_or(node_count_limit.ceiling), maximum_node_count, node_count_limit.active_node_count,
                    wheeler_options.adaptive, request.allow_active_branch_count_growth};
                internal::BoundedQuadratureSelection bounded_selection =
                    internal::select_bounded_quadrature(moment_sequence, bounded_request, *support_interval, wheeler_options, coordinate_scale);
                quadrature = std::move(bounded_selection.quadrature);
                selected_node_count_ceiling = bounded_selection.selected_node_count_ceiling;
                support_driven_reduction = bounded_selection.reduced;
                record_bounded_candidate_diagnostics(branch_diagnostics, bounded_selection.diagnostic_candidate, *support_interval,
                                                     node_count_limit.active_node_count, bounded_selection.accepted_fallback_node_count);
            }
            else
            {
                const bool branch_growth_possible = request.allow_active_branch_count_growth && wheeler_options.adaptive &&
                                                    node_count_limit.active_node_count.has_value() &&
                                                    *node_count_limit.active_node_count < maximum_node_count;
                quadrature = branch_growth_possible ? compute_branch_quadrature(moment_sequence, node_count_limit.ceiling, family, node_count,
                                                                                wheeler_options, coordinate_scale)
                                                    : compute_branch_quadrature(std::move(moment_sequence), node_count_limit.ceiling, family,
                                                                                node_count, wheeler_options, coordinate_scale);
                if (branch_growth_trial_allowed(request.allow_active_branch_count_growth, wheeler_options, node_count_limit, maximum_node_count,
                                                quadrature))
                {
                    const std::size_t growth_ceiling = *node_count_limit.active_node_count + 1;
                    Quadrature1D growth =
                        compute_branch_quadrature(std::move(moment_sequence), growth_ceiling, family, node_count, wheeler_options, coordinate_scale);
                    if (growth.ok() && growth.weights.size() == growth_ceiling)
                    {
                        quadrature = std::move(growth);
                        selected_node_count_ceiling = growth_ceiling;
                    }
                }
            }
            branch_diagnostics.requested_node_count = selected_node_count_ceiling;
            branch_diagnostics.wheeler_status = quadrature.status;
            branch_diagnostics.actual_node_count = quadrature.weights.size();
            // A generalized branch is reduced when it did not return the GQMOM
            // rule of the base node count it requested.
            branch_diagnostics.adaptive_node_count_reduced =
                family == QmomFamily::generalized
                    ? quadrature.ok() && (generalized_base_node_count < requested_base_node_count || quadrature.weights.size() != maximum_node_count)
                    : support_driven_reduction || (quadrature.ok() && quadrature.weights.size() < selected_node_count_ceiling);
            if (!quadrature.ok())
            {
                branch_diagnostics.message = quadrature.message;
                publish_branch_diagnostics(branch_diagnostics);
                record_failure(result, RecursiveQuadratureStatus::wheeler_failed, branch.path, level, quadrature.message);
                return result;
            }
            if (active_counts != nullptr && !branch_limit_invalidated(branch.path, invalidated_active_count_prefixes) &&
                node_count_limit.active_node_count.has_value() && quadrature.weights.size() != *node_count_limit.active_node_count)
            {
                for (std::size_t child = 0; child < quadrature.weights.size(); ++child)
                {
                    invalidated_active_count_prefixes.push_back(branch.path.with_child(child));
                }
            }
            if (quadrature.weights.empty() || quadrature.weights.size() != quadrature.abscissas.size() ||
                quadrature.weights.size() > selected_node_count_ceiling ||
                (!wheeler_options.adaptive && quadrature.weights.size() != selected_node_count_ceiling))
            {
                branch_diagnostics.wheeler_status = quadrature.status;
                branch_diagnostics.message = "Wheeler inversion returned an unexpected node count.";
                publish_branch_diagnostics(branch_diagnostics);
                record_failure(result, RecursiveQuadratureStatus::wheeler_failed, branch.path, level, branch_diagnostics.message);
                return result;
            }

            ConditionalSliceResult conditional_slices;
            internal::ChyqmomChildStatistics block_children;
            // Where the first of three chyqmom levels computes the statistics
            // of its children, third_children and correlation hold the
            // statistics of the third coordinate and the conditional
            // correlation.
            internal::ChyqmomChildStatistics third_children;
            double correlation = 0.0;
            if (block_parent && first_block_level)
            {
                // The slice of the first chyqmom level holds, in conditioning
                // order, the moments M_{0,0}, ..., M_{0,4} of each further
                // chyqmom coordinate and the cross moment of every pair of
                // chyqmom coordinates, from which CHyQMOM computes the
                // statistics of the children.
                const BranchMomentLayout& layout = *branch.moment_slice.layout;
                const auto coordinate_moments = [&branch, &layout](const std::size_t axis)
                {
                    MultiIndex index(layout.extents.size(), 0);
                    std::vector<double> moments(layout.extents[axis]);
                    for (std::size_t order = 0; order < moments.size(); ++order)
                    {
                        index[axis] = order;
                        moments[order] = branch.moment_slice.values[local_branch_offset(layout, index)];
                    }
                    return MomentSet(std::move(moments));
                };
                const auto cross_moment = [&branch, &layout](const std::size_t first_axis, const std::size_t second_axis)
                {
                    MultiIndex index(layout.extents.size(), 0);
                    index[first_axis] = 1;
                    index[second_axis] = 1;
                    return branch.moment_slice.values[local_branch_offset(layout, index)];
                };
                // The rules of the marginals of the further chyqmom coordinates
                // take the coordinate scales of those coordinates, as the rule
                // of the first takes its own, and 0 at the root.
                const auto scale_at_level = [&](const std::size_t chyqmom_level)
                { return level == 0 ? 0.0 : coordinate_scales[request.hierarchy.conditioning_order()[chyqmom_level]]; };
                if (pair_parent)
                {
                    internal::ChyqmomPairStatistics pair = internal::compute_chyqmom_pair_statistics(
                        block_rule, coordinate_moments(1), coordinate_moments(2), cross_moment(0, 1), cross_moment(0, 2), cross_moment(1, 2),
                        wheeler_options, scale_at_level(level + 1), scale_at_level(level + 2));
                    block_children = std::move(pair.second);
                    third_children = std::move(pair.third);
                    correlation = pair.correlation;
                    branch_diagnostics.chyqmom_correlation_limited = pair.correlation_limited;
                }
                else
                {
                    block_children = internal::compute_chyqmom_child_statistics(block_rule, coordinate_moments(1), cross_moment(0, 1),
                                                                                wheeler_options, scale_at_level(level + 1));
                }
                // The statistics fail only when the rule of the marginal of a
                // further chyqmom coordinate fails, first that of the second
                // coordinate, then that of the third. That marginal is
                // conditioned on no node of this branch, so its record has the
                // level of its coordinate and the path of this branch as its
                // parent path.
                const auto record_marginal_failure = [&](const internal::ChyqmomChildStatistics& statistics, const std::size_t marginal_level)
                {
                    RecursiveQuadratureBranchDiagnostics marginal_diagnostics{};
                    marginal_diagnostics.conditioning_level = marginal_level;
                    marginal_diagnostics.phase_space_dimension = request.hierarchy.conditioning_order()[marginal_level];
                    marginal_diagnostics.requested_node_count = request.hierarchy.maximum_node_counts()[marginal_diagnostics.phase_space_dimension];
                    marginal_diagnostics.adaptive_branch_counts_enabled = wheeler_options.adaptive;
                    marginal_diagnostics.wheeler_status = statistics.status;
                    marginal_diagnostics.message = statistics.message;
                    publish_branch_diagnostics(marginal_diagnostics);
                    record_failure(result, RecursiveQuadratureStatus::wheeler_failed, branch.path, marginal_level, statistics.message);
                };
                if (block_children.status != QuadratureStatus::success)
                {
                    record_marginal_failure(block_children, level + 1);
                    return result;
                }
                if (third_children.status != QuadratureStatus::success)
                {
                    record_marginal_failure(third_children, level + 2);
                    return result;
                }
                branch_diagnostics.chyqmom_limited = block_children.limited;
                branch_diagnostics.chyqmom_projected = block_children.projected;
                branch_diagnostics.chyqmom_third_limited = third_children.limited;
                branch_diagnostics.chyqmom_third_projected = third_children.projected;
            }
            else if (block_parent)
            {
                // The second of three chyqmom levels computes the statistics of
                // the third coordinate at its nodes from the statistics that its
                // parent passed. They are the 2D child statistics of the second
                // and the third coordinate with the conditional correlation rho
                // (Patel, Desjardins & Fox 2019, Appendix A.3), computed from the
                // covariance rho (C_{2,0|a} C_{0,2|a})^(1/2) and the determinant
                // C_{2,0|a} C_{0,2|a} (1 - rho) (1 + rho). The determinant is
                // exactly zero where |rho| = 1, which the call treats as a
                // perfect correlation. The rule from statistics has weights that
                // sum to one.
                const internal::ThreeNodeStatistics& third = branch.block_child.next_statistics;
                const double rho = branch.block_child.correlation;
                const double variance_product = block_rule.statistics.variance * third.variance;
                block_children = internal::compute_chyqmom_child_statistics(block_rule, 1.0, third, branch.block_child.next_on_boundary,
                                                                            rho * std::sqrt(variance_product),
                                                                            variance_product * (1.0 - rho) * (1.0 + rho), std::abs(rho) == 1.0);
                branch_diagnostics.chyqmom_limited = block_children.limited;
                branch_diagnostics.chyqmom_projected = block_children.projected;
            }
            else if (level + 1 < dimensions)
            {
                conditional_slices =
                    reconstruct_child_slices(branch.moment_slice, quadrature.abscissas, quadrature.weights, classical_abscissas,
                                             request.conditional_options, request.diagnostic_level, request.conditional_vandermonde_solver);
                branch_diagnostics.conditional_moment_status = conditional_slices.status;
                branch_diagnostics.conditional_moment_diagnostics = conditional_slices.diagnostics;
                branch_diagnostics.conditional_vandermonde_requested_solver = conditional_slices.vandermonde_requested_solver;
                branch_diagnostics.conditional_vandermonde_selected_solver = conditional_slices.vandermonde_selected_solver;
                if (conditional_slices.status != ConditionalMomentStatus::success)
                {
                    branch_diagnostics.message = conditional_slices.message;
                    publish_branch_diagnostics(branch_diagnostics);
                    record_failure(result, RecursiveQuadratureStatus::conditional_moment_failed, branch.path, level, conditional_slices.message);
                    return result;
                }
            }

            if (records_success_branch_diagnostics(request.diagnostic_level))
            {
                branch_diagnostics.message = "Recursive branch level constructed.";
                publish_branch_diagnostics(branch_diagnostics);
            }
            if (wheeler_options.adaptive && request.record_active_branch_counts)
            {
                const std::size_t base_node_count = family == QmomFamily::generalized
                                                        ? generalized_base_node_count
                                                        : branch_base_node_count(family, node_count, quadrature.weights.size());
                result.active_branch_counts.push_back(
                    {level, branch.path, phase_space_dimension, maximum_node_count, quadrature.weights.size(), base_node_count});
            }

            if (level + 1 == dimensions)
            {
                // A terminal node needs no branch record. Its weight, its
                // abscissas and its path go straight into the terminal storage,
                // and the path is the branch path followed by the node.
                std::vector<std::size_t> path = branch.path.node_indices_by_level();
                path.push_back(0);
                for (std::size_t node = 0; node < quadrature.weights.size(); ++node)
                {
                    path.back() = node;
                    const ConditioningPathView terminal_path(path.data(), path.size());
                    // Terminal weights are products of all conditional local
                    // weights encountered along the branch path.
                    const double weight = branch.accumulated_weight * quadrature.weights[node];
                    terminal_weights.push_back(weight);
                    for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                    {
                        terminal_abscissas[dimension].push_back(dimension == phase_space_dimension ? quadrature.abscissas[node]
                                                                                                   : branch.abscissas_by_dimension[dimension]);
                    }
                    terminal_paths.push_back(terminal_path);

                    if (!wheeler_options.adaptive)
                    {
                        // Fixed-node hierarchies also populate rectangular
                        // storage indexed directly by the full node multi-index.
                        const MultiIndex node_index = recursive_path_to_node_index(request.hierarchy, terminal_path);
                        result.quadrature.set_weight(node_index, weight);
                        for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                        {
                            result.quadrature.set_abscissa(dimension, node_index,
                                                           dimension == phase_space_dimension ? quadrature.abscissas[node]
                                                                                              : branch.abscissas_by_dimension[dimension]);
                        }
                    }
                }
                continue;
            }

            for (std::size_t node = 0; node < quadrature.weights.size(); ++node)
            {
                BranchState child;
                child.path = branch.path.with_child(node);
                child.accumulated_weight = branch.accumulated_weight * quadrature.weights[node];
                child.abscissas_by_dimension = branch.abscissas_by_dimension;
                child.abscissas_by_dimension[phase_space_dimension] = quadrature.abscissas[node];
                if (block_parent)
                {
                    child.block_child.statistics = block_children.children[node];
                    child.block_child.on_boundary = block_children.on_boundary;
                    if (pair_parent)
                    {
                        child.block_child.next_statistics = third_children.children[node];
                        child.block_child.next_on_boundary = third_children.on_boundary;
                        child.block_child.correlation = correlation;
                    }
                }
                else
                {
                    child.moment_slice = std::move(conditional_slices.child_slices[node]);
                }
                next_branches.push_back(std::move(child));
            }
        }

        current_branches = std::move(next_branches);
    }

    if (wheeler_options.adaptive)
    {
        result.quadrature.set_terminal_quadrature(std::move(terminal_weights), std::move(terminal_abscissas), std::move(terminal_paths));
        // The traversal visits the branches level by level. Lexicographic
        // parent-path order lists every branch before its descendants, as the
        // terminal paths do.
        std::sort(result.active_branch_counts.begin(), result.active_branch_counts.end(), parent_path_less);
    }

    result.status = RecursiveQuadratureStatus::success;
    result.message = "Recursive quadrature constructed.";
    return result;
}

} // namespace

RecursiveQuadratureResult compute_recursive_quadrature_from_moment_data(const RecursiveQuadratureMomentDataRequest& request)
{
    RecursiveQuadratureResult result = create_recursive_result(request.hierarchy, request.wheeler_options.adaptive);

    if (!validate_recursive_request_preflight(request.conditional_options, request.diagnostic_level, result))
    {
        return result;
    }

    try
    {
        validate_cqmom_moment_data_matches_hierarchy(request.moments, request.hierarchy,
                                                     {"CQMOM moment data layout must match the recursive hierarchy.",
                                                      "CQMOM moment data values must match the layout size.",
                                                      "CQMOM moment data values must be finite."});
    }
    catch (const std::exception& ex)
    {
        record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, ex.what());
        return result;
    }

    return compute_recursive_quadrature_from_validated_moment_data(request);
}

RecursiveQuadratureResult compute_recursive_quadrature_from_trusted_moment_data(const RecursiveQuadratureMomentDataRequest& request)
{
    RecursiveQuadratureResult result = create_recursive_result(request.hierarchy, request.wheeler_options.adaptive);

    if (!validate_recursive_request_preflight(request.conditional_options, request.diagnostic_level, result))
    {
        return result;
    }

    try
    {
        validate_cqmom_moment_values_match_layout(
            request.moments, {"", "CQMOM moment data values must match the layout size.", "CQMOM moment data values must be finite."});
    }
    catch (const std::exception& ex)
    {
        record_failure(result, RecursiveQuadratureStatus::invalid_input, {}, 0, ex.what());
        return result;
    }

    return compute_recursive_quadrature_from_validated_moment_data(request);
}

} // namespace internal

} // namespace qmomkit
