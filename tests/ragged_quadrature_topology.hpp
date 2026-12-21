#pragma once

#include "internal/recursive_quadrature.hpp"
#include "qmomkit/conditioning_path.hpp"
#include "qmomkit/phase_space_hierarchy.hpp"

#include <cstddef>
#include <vector>

// This helper checks the branches of an adaptive CQMOM reconstruction from its
// terminal storage. Every prefix of a terminal path is a branch of the
// traversal. The quadrature keeps no record of its branches, so tests derive
// them here.
namespace qmomkit::test
{

// True when the ragged terminal storage of `quadrature` describes the branches
// of a traversal:
// - every terminal path holds one node index per conditioning level, and the
//   paths are in lexicographic order, as docs/developer/numerical_conventions.md
//   states;
// - the children of every branch carry the node indices 0, 1, ..., k - 1, with
//   k no larger than the maximum node count of the coordinate of that level;
// - the terminal nodes below a branch share the abscissas of the coordinates
//   conditioned above it.
// In lexicographic order, the terminal nodes below a branch are consecutive,
// so comparing each terminal node with the previous one checks all three.
[[nodiscard]] inline bool ragged_quadrature_is_consistent(const internal::RecursiveQuadrature& quadrature)
{
    const PhaseSpaceHierarchy& hierarchy = quadrature.hierarchy();
    const std::size_t dimensions = hierarchy.number_of_dimensions();
    const std::vector<std::size_t>& order = hierarchy.conditioning_order();
    const std::vector<std::size_t>& maximum_node_counts = hierarchy.maximum_node_counts();
    const std::size_t count = quadrature.total_nodes();
    const ConditioningPathTable& paths = quadrature.terminal_paths();
    if (!quadrature.adaptive_branch_counts_enabled() || quadrature.has_rectangular_storage() || count == 0 || paths.size() != count ||
        quadrature.abscissas().size() != dimensions)
    {
        return false;
    }
    for (const std::vector<double>& dimension_abscissas : quadrature.abscissas())
    {
        if (dimension_abscissas.size() != count)
        {
            return false;
        }
    }

    for (std::size_t terminal = 0; terminal < count; ++terminal)
    {
        const ConditioningPathView path = paths[terminal];
        if (path.size() != dimensions)
        {
            return false;
        }
        for (std::size_t level = 0; level < dimensions; ++level)
        {
            if (path.node_index_at_level(level) >= maximum_node_counts[order[level]])
            {
                return false;
            }
        }

        // At `level`, this path leaves the previous one, and there it must take
        // the next child of their shared branch. The first path leaves the
        // root at level 0 and takes its first child.
        std::size_t level = 0;
        bool takes_next_child = path.node_index_at_level(0) == 0;
        if (terminal > 0)
        {
            const ConditioningPathView previous = paths[terminal - 1];
            while (level < dimensions && path.node_index_at_level(level) == previous.node_index_at_level(level))
            {
                ++level;
            }
            takes_next_child = level < dimensions && path.node_index_at_level(level) == previous.node_index_at_level(level) + 1;
            // The two terminal nodes share the branches above `level`, and with
            // them the abscissas of the coordinates conditioned there. Each
            // terminal node holds a copy of the same value, so the copies are
            // equal.
            for (std::size_t shared = 0; shared < level; ++shared)
            {
                if (quadrature.abscissas()[order[shared]][terminal] != quadrature.abscissas()[order[shared]][terminal - 1])
                {
                    return false;
                }
            }
        }
        if (!takes_next_child)
        {
            return false;
        }
        // Every branch below the one this path enters starts at its first child.
        for (std::size_t below = level + 1; below < dimensions; ++below)
        {
            if (path.node_index_at_level(below) != 0)
            {
                return false;
            }
        }
    }
    return true;
}

} // namespace qmomkit::test
