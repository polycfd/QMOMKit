// CQMOM with a generalized last coordinate, against references computed from
// the mathematics in exact rational arithmetic and with mpmath at 50 digits.
//
// What is verified
//   That each branch of a generalized coordinate, last in conditioning order,
//   holds the GQMOM rule computed from its conditional moments, in two
//   dimensions. In every case, x is classical with n = 2 at exactly two
//   points, so that its nodes are those points, and y is generalized with
//   n = 2 and N_G = 6 at four weighted points in each branch, so that the
//   conditional moments of y in a branch are the moments of its points. Each
//   branch must return the GQMOM rule of these moments from two base nodes,
//   with its weights scaled by the weight of its parent node:
//   - generalized_last_coordinate_normal: the normal continuation with nu = 1;
//   - generalized_last_coordinate_gamma_on_its_default_support: the gamma
//     continuation without abscissa bounds, on its default support
//     [0, the largest double];
//   - generalized_last_coordinate_beta_on_given_bounds: the beta continuation
//     on the abscissa bounds [-1, 4] of y.
//   Every case runs in fixed and in adaptive mode.
//
// How the reference is constructed
//   The script generalized_coordinates.py, beside this file, generated the
//   moments and references stored here. Its points have short binary
//   coordinates and weights, and it asserts that every raw moment is exactly
//   a double, so the moments stored here are the exact moments of the points.
//   The GQMOM rule of a branch comes from the reference functions of
//   tests/verification/qmom/generalized_quadrature_exact.py, which compute
//   the recurrence and the continuation (Fox, Laurent & Passalacqua 2023,
//   Definitions 1, 2 and 4) in exact rational arithmetic and the Gauss
//   quadrature of the Jacobi matrix with mpmath at 50 digits, rounded to
//   double. The script asserts that the decisions QMOMKit takes are not
//   marginal: every sigma(k, k), k = 1, 2, of every branch exceeds a
//   thousandfold its rounding bound at the coordinate scale of y, the classical
//   two-node rule of every branch passes the rmin test with a margin, the cases
//   of the beta continuation are taken with a margin, and the nodes of the
//   gamma and beta rules lie inside their supports with a margin.
//
// Error metric and pass criteria
//   Positions relative to the largest |position| of their coordinate in the
//   reference, and weights relative to the total weight, with the tolerance
//   1e-12 of the two-dimensional cases of README.md. The conditional moments
//   pass through a Vandermonde solve with two nodes, whose rounding stays far
//   below that tolerance. The largest errors observed are 8e-16 in the weights
//   and 1.1e-15 in the positions.
//
// Reproduce
//   ctest -R "^verification_cqmom_generalized_coordinates_"
//   The references: python3 generalized_coordinates.py, with mpmath, prints
//   the arrays stored below.
//
// Build modes
//   Both. QMOMKIT_VERIFY_CHECK and QMOMKIT_VERIFY_NEAR report and exit rather
//   than relying on assert(), so NDEBUG does not weaken this study.

#include "../verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace
{

constexpr double tolerance = 1.0e-12;

// A terminal node: its path in conditioning order, its weight and its
// abscissas in phase-space order.
struct ReferenceNode
{
    std::vector<std::size_t> path;
    double weight;
    std::vector<double> abscissas;
};

const std::vector<double> normal_moments{
    1.0, 0.3359375,   1.44921875,   1.830078125,   5.2958984375,   0.75,   0.22265625,   1.189453125,   1.4091796875,   4.74462890625,
    1.5, 0.474609375, 2.2763671875, 2.78173828125, 8.716552734375, 2.0625, 0.6416015625, 3.16845703125, 3.838623046875, 12.2750244140625};
const std::vector<ReferenceNode> normal_nodes{
    {{0, 0}, 0.003283702034707701, {-0.5, -1.758285146178415}}, {{0, 1}, 0.09156719696207326, {-0.5, -0.9079051024036633}},
    {{0, 2}, 0.12343997157585401, {-0.5, -0.0790212489415421}}, {{0, 3}, 0.09114314367146086, {-0.5, 1.1074777649064866}},
    {{0, 4}, 0.06215370710596276, {-0.5, 2.06837772469632}},    {{0, 5}, 0.003412278649941418, {-0.5, 2.8693560079208136}},
    {{1, 0}, 0.003533255332604631, {1.5, -2.4585961756950923}}, {{1, 1}, 0.1160776118080908, {1.5, -1.2858794786970322}},
    {{1, 2}, 0.23808241814991637, {1.5, -0.24740654905085804}}, {{1, 3}, 0.17851260853254702, {1.5, 1.134279524190003}},
    {{1, 4}, 0.08515302688643415, {1.5, 2.3156719725405224}},   {{1, 5}, 0.0036410792904070124, {1.5, 3.4315764832792146}},
};
const std::vector<double> gamma_moments{1.0,    1.2109375,    1.982421875,    4.00146484375,     9.3538818359375,
                                        0.75,   1.11328125,   1.9775390625,   4.288330078125,    10.83087158203125,
                                        1.5,    2.021484375,  3.46435546875,  7.2894287109375,   17.846282958984375,
                                        2.0625, 2.8564453125, 4.947509765625, 10.50567626953125, 25.969436645507812};
const std::vector<ReferenceNode> gamma_nodes{
    {{0, 0}, 0.16002685766671518, {-0.5, 0.33341052034502316}}, {{0, 1}, 0.07213984518596436, {-0.5, 0.7064847805698317}},
    {{0, 2}, 0.05921793451428203, {-0.5, 1.3479139568582015}},  {{0, 3}, 0.07836737866769719, {-0.5, 1.968542237427803}},
    {{0, 4}, 0.005238852527569377, {-0.5, 2.5039657647799576}}, {{0, 5}, 9.131437771886212e-06, {-0.5, 3.7317969770183304}},
    {{1, 0}, 0.26405922835097295, {1.5, 0.799849049353452}},    {{1, 1}, 0.19564325366166468, {1.5, 1.2761042326764578}},
    {{1, 2}, 0.12095191942575009, {1.5, 2.139769887348103}},    {{1, 3}, 0.0421808128625316, {1.5, 3.0917708733356313}},
    {{1, 4}, 0.0021547319187352107, {1.5, 4.279898241541034}},  {{1, 5}, 1.0053780345439931e-05, {1.5, 6.124677479597769}},
};
const std::vector<double> beta_moments{
    1.0, 0.6953125,   1.22265625,   2.224609375,   4.8173828125,   0.75,   0.66796875,   0.990234375,   1.8369140625,   4.20263671875,
    1.5, 1.189453125, 1.9072265625, 3.50537109375, 7.815673828125, 2.0625, 1.6904296875, 2.64990234375, 4.883056640625, 10.9676513671875};
const std::vector<ReferenceNode> beta_nodes{
    {{0, 0}, 0.13334850634629442, {-0.5, -0.37205979977088444}}, {{0, 1}, 0.07583931709183449, {-0.5, -0.011773197915826846}},
    {{0, 2}, 0.05673393055882551, {-0.5, 0.6871081742150125}},   {{0, 3}, 0.058163046144771205, {-0.5, 1.5084285459019493}},
    {{0, 4}, 0.046355686342573366, {-0.5, 2.1412874447121886}},  {{0, 5}, 0.004559513515701022, {-0.5, 2.6381091095314027}},
    {{1, 0}, 0.02693897579797386, {1.5, -0.666209153923279}},    {{1, 1}, 0.14721117789052168, {1.5, -0.010705874134954472}},
    {{1, 2}, 0.28952336495873426, {1.5, 0.7624691075371288}},    {{1, 3}, 0.12673073434921428, {1.5, 1.6555143036209026}},
    {{1, 4}, 0.03045410730985373, {1.5, 2.6997080535558844}},    {{1, 5}, 0.004141639693702193, {1.5, 3.5157941804592747}},
};

// x classical with n = 2, and y generalized with n = 2, N_G = 6 and the given
// continuation, conditioned on x.
qmomkit::PhaseSpaceHierarchy hierarchy_of(const qmomkit::GeneralizedContinuation continuation)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[1].family = qmomkit::QmomFamily::generalized;
    families.coordinates[1].generalized_options = {6, continuation, 1.0};
    return {{2, 2}, {0, 1}, families};
}

// The case of the required moments of the hierarchy, selected from the full
// tensor over its moment extents, with the abscissa bounds of y if given.
qmomkit::CqmomPreparedCase case_of(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<double>& moments, const bool adaptive,
                                   const std::optional<qmomkit::AbscissaBounds>& bounds)
{
    qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments({hierarchy.moment_extents(), moments}, qmomkit::create_cqmom_moment_layout(hierarchy))};
    cqmom_case.qmom_options.adaptive = adaptive;
    if (bounds.has_value())
    {
        cqmom_case.abscissa_bounds = {std::nullopt, bounds};
    }
    return qmomkit::CqmomPreparedCase{cqmom_case};
}

void verify_terminal_nodes(const qmomkit::CqmomResult& result, const std::vector<ReferenceNode>& reference)
{
    QMOMKIT_VERIFY_CHECK(result.ok());
    const qmomkit::CqmomQuadrature& quadrature = result.quadrature;
    const qmomkit::PhaseSpaceHierarchy& hierarchy = quadrature.hierarchy();
    QMOMKIT_VERIFY_CHECK(quadrature.total_nodes() == reference.size());

    double total_weight = 0.0;
    std::vector<double> position_scales(hierarchy.number_of_dimensions(), 0.0);
    for (const ReferenceNode& node : reference)
    {
        total_weight += node.weight;
        for (std::size_t dimension = 0; dimension < position_scales.size(); ++dimension)
        {
            position_scales[dimension] = std::max(position_scales[dimension], std::abs(node.abscissas[dimension]));
        }
    }

    // Fixed results store the nodes by phase-space node index, adaptive
    // results by terminal path.
    const std::vector<qmomkit::ConditioningPath> paths = quadrature.terminal_paths().to_conditioning_paths();
    for (const ReferenceNode& node : reference)
    {
        const qmomkit::ConditioningPath path(node.path);
        std::size_t position = 0;
        if (quadrature.has_rectangular_storage())
        {
            position = hierarchy.flatten_node_index(path.phase_space_node_index(hierarchy));
        }
        else
        {
            const auto found = std::find(paths.begin(), paths.end(), path);
            QMOMKIT_VERIFY_CHECK(found != paths.end());
            position = static_cast<std::size_t>(found - paths.begin());
        }
        QMOMKIT_VERIFY_NEAR(quadrature.weights()[position], node.weight, tolerance * total_weight);
        for (std::size_t dimension = 0; dimension < position_scales.size(); ++dimension)
        {
            QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[dimension][position], node.abscissas[dimension], tolerance * position_scales[dimension]);
        }
    }
}

void verify_both_modes(const qmomkit::GeneralizedContinuation continuation, const std::vector<double>& moments,
                       const std::vector<ReferenceNode>& reference, const std::optional<qmomkit::AbscissaBounds>& bounds)
{
    const qmomkit::PhaseSpaceHierarchy hierarchy = hierarchy_of(continuation);
    for (const bool adaptive : {false, true})
    {
        verify_terminal_nodes(qmomkit::compute_cqmom(case_of(hierarchy, moments, adaptive, bounds)), reference);
    }
}

void verify_generalized_last_coordinate_normal()
{
    verify_both_modes(qmomkit::GeneralizedContinuation::normal, normal_moments, normal_nodes, std::nullopt);
}

void verify_generalized_last_coordinate_gamma_on_its_default_support()
{
    verify_both_modes(qmomkit::GeneralizedContinuation::gamma, gamma_moments, gamma_nodes, std::nullopt);
}

void verify_generalized_last_coordinate_beta_on_given_bounds()
{
    verify_both_modes(qmomkit::GeneralizedContinuation::beta, beta_moments, beta_nodes, qmomkit::AbscissaBounds{-1.0, 4.0});
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"generalized_last_coordinate_normal", verify_generalized_last_coordinate_normal},
            {"generalized_last_coordinate_gamma_on_its_default_support", verify_generalized_last_coordinate_gamma_on_its_default_support},
            {"generalized_last_coordinate_beta_on_given_bounds", verify_generalized_last_coordinate_beta_on_given_bounds},
        });
}
