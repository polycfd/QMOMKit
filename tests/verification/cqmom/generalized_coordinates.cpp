// CQMOM with generalized coordinates, against references computed from the
// mathematics in exact rational arithmetic and with mpmath at 50 digits.
//
// What is verified
//   That each branch of a generalized coordinate, last in conditioning order,
//   holds the GQMOM rule computed from its conditional moments, in two
//   dimensions. In these cases, x is classical with n = 2 at exactly two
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
//   And that GCQMOM (Fox, Posey, Houim & Laurent 2024, App. F) conditions the
//   children of a generalized coordinate on the nodes of its GQMOM rule:
//   - generalized_parent_with_an_independent_child_gives_the_product_rule: x
//     generalized with n = 3, N_G = 9 and the normal continuation at five
//     points, and y classical with n = 2 at the same two points at every x.
//     The terminal nodes must be the product of the GQMOM rule of x and the two
//     points of y.
//   - generalized_parent_gives_the_gcqmom_quadrature_in_two_dimensions: x
//     generalized with n = 2, N_G = 6 and the gamma continuation at six
//     positive points, each with two points of y, classical with n = 2. The
//     GQMOM rule of x has one node below its first classical node and three
//     above its last. The terminal nodes must be the GQMOM nodes of x, each
//     with the classical two-node rule of the child moments that the GCQMOM
//     solve gives it, and must reproduce every moment of the layout.
//   - generalized_middle_coordinate_reproduces_the_joint_moments_in_three_dimensions:
//     x classical with n = 2 at exactly two points, y generalized with n = 2,
//     N_G = 6 and the normal continuation at four points in each branch, and z
//     classical with n = 2 at two points at each point of y, correlated with x
//     and y. The terminal nodes must reproduce every moment of the layout.
//   - generalized_parent_at_its_condition_number_extreme_reproduces_the_joint_moments:
//     x generalized with n = 5, N_G = 20 and the gamma continuation, a mixture
//     of three gamma laws, and y classical with n = 1, whose scaled GCQMOM
//     matrix has the condition number 1.6e7. In fixed mode, the reconstruction
//     must return the 20 nodes of x, each with one child, and reproduce every
//     moment of the layout.
//   - generalized_parent_on_the_boundary_equals_a_classical_parent: x
//     generalized with n = 2 and N_G = 6 at exactly two points, on the boundary
//     of moment space, holds its classical two-node rule, and its children come
//     from the conditional Vandermonde solve. The terminal nodes, weights and
//     paths must equal those of the same hierarchy with a classical x, bit for
//     bit. This case runs in adaptive mode, in which the boundary is accepted.
//   Every other case except the one at the condition-number extreme runs in
//   fixed and in adaptive mode.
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
//   gamma and beta rules lie inside their supports with a margin. Below a
//   generalized parent, the script also solves the GCQMOM system at 50 digits
//   (Fox et al. 2024, eqs. F.5 and F.6), interpolates the children with the hat
//   functions with constant extrapolation (eq. F.8), and asserts that the
//   classical two-node rule of every child has the same margins. The reference
//   terminal nodes of the two-dimensional case come from these children. The
//   GCQMOM rows are not realizable for every set of points, as in classical
//   CQMOM, so the points of the child spread evenly around a mean that varies
//   smoothly with the parent. The joint moments need no reference beyond the
//   exact moments of the points.
//   For the case at the condition-number extreme, the script draws 200
//   mixtures of three gamma laws with a seeded generator, as the probe of the
//   GCQMOM plan did: component weights from 1 to 20, normalized, shapes in
//   [0.5, 20] by halves, scales in [0.2, 3] by tenths, and one nonzero child
//   value in [-1, 1] by tenths per component. Of the draws whose decisions
//   have the margins above, it keeps the one whose scaled GCQMOM matrix has the
//   largest condition number, computed at 50 digits, and stores its exact
//   moments rounded to double.
//
// Error metric and pass criteria
//   Positions relative to the largest |position| of their coordinate in the
//   reference, and weights relative to the total weight, with the tolerance
//   1e-12 of the two-dimensional cases of README.md. The conditional moments
//   pass through a Vandermonde solve with two nodes, whose rounding stays far
//   below that tolerance. The largest errors observed are 8e-16 in the weights
//   and 1.1e-15 in the positions. A moment of the layout is compared relative
//   to the corresponding absolute moment sum_j |W_j| prod_d |x_(d,j)|^(k_d) of
//   the terminal nodes, the scale of its rounding, with the tolerance 1e-12 in
//   two dimensions and 1e-11 in three, as for the cases of README.md. The
//   GCQMOM systems of these cases have condition estimates of at most 36. The
//   largest errors observed with a generalized parent are 5.7e-16 in the
//   weights and 1.1e-15 in the positions of the terminal nodes, and 1.2e-15
//   in the moments of two dimensions and 5.3e-16 in those of three. The case
//   at the condition-number extreme has the tolerance 1e-10. The mixed
//   moments it reproduces measure the residual of the GCQMOM solve, not the
//   error of its rows, and the pivoted QR keeps that residual at rounding
//   level whatever the condition number: QMOMKit reports 1.2e-16 for it here.
//   The rest comes from the GQMOM rule in double, whose tolerance for the
//   gamma mixture at N = 5 of
//   tests/verification/qmom/generalized_quadrature_exact.cpp is 1e-10, for
//   errors up to 2.4e-12. The largest error observed is 2.1e-14.
//
// Reproduce
//   ctest -R "^verification_cqmom_generalized_coordinates_"
//   The references: python3 generalized_coordinates.py, with mpmath, prints
//   the arrays stored below, in about 20 seconds.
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
constexpr double three_dimensional_tolerance = 1.0e-11;
constexpr double hard_tolerance = 1.0e-10;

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

const std::vector<double> independent_moments{1.0,
                                              0.5625,
                                              1.78125,
                                              1.734375,
                                              0.25,
                                              0.140625,
                                              0.4453125,
                                              0.43359375,
                                              1.109375,
                                              0.6240234375,
                                              1.97607421875,
                                              1.924072265625,
                                              0.80078125,
                                              0.450439453125,
                                              1.4263916015625,
                                              1.38885498046875,
                                              2.8994140625,
                                              1.63092041015625,
                                              5.164581298828125,
                                              5.0286712646484375,
                                              3.293212890625,
                                              1.8524322509765625,
                                              5.866035461425781,
                                              5.711666107177734,
                                              9.67779541015625,
                                              5.443759918212891,
                                              17.23857307434082,
                                              16.784926414489746};
const std::vector<ReferenceNode> independent_nodes{
    {{0, 0}, 0.0001349484213172436, {-2.2425745532426404, -1.0}},
    {{0, 1}, 0.00022491403552873932, {-2.2425745532426404, 1.5}},
    {{1, 0}, 0.01955112364125034, {-1.6453433937391695, -1.0}},
    {{1, 1}, 0.03258520606875057, {-1.6453433937391695, 1.5}},
    {{2, 0}, 0.0427161441205452, {-1.2112246293629332, -1.0}},
    {{2, 1}, 0.07119357353424201, {-1.2112246293629332, 1.5}},
    {{3, 0}, 0.06786246900858611, {-0.45792774989569546, -1.0}},
    {{3, 1}, 0.1131041150143102, {-0.45792774989569546, 1.5}},
    {{4, 0}, 0.11447062961660218, {0.25, -1.0}},
    {{4, 1}, 0.19078438269433698, {0.25, 1.5}},
    {{5, 0}, 0.06786246900858611, {0.9579277498956955, -1.0}},
    {{5, 1}, 0.1131041150143102, {0.9579277498956955, 1.5}},
    {{6, 0}, 0.0427161441205452, {1.7112246293629332, -1.0}},
    {{6, 1}, 0.07119357353424201, {1.7112246293629332, 1.5}},
    {{7, 0}, 0.01955112364125034, {2.1453433937391697, -1.0}},
    {{7, 1}, 0.03258520606875057, {2.1453433937391697, 1.5}},
    {{8, 0}, 0.0001349484213172436, {2.7425745532426404, -1.0}},
    {{8, 1}, 0.00022491403552873932, {2.7425745532426404, 1.5}},
};
const std::vector<double> joint_two_d_moments{1.0,
                                              0.671875,
                                              1.619140625,
                                              2.701416015625,
                                              1.34375,
                                              1.23828125,
                                              2.71533203125,
                                              5.42095947265625,
                                              2.4765625,
                                              2.7431640625,
                                              5.8887939453125,
                                              12.795425415039062,
                                              5.486328125,
                                              6.824462890625,
                                              14.618194580078125,
                                              33.251468658447266,
                                              13.64892578125,
                                              18.26373291015625,
                                              39.20508575439453,
                                              91.52838230133057};
const std::vector<ReferenceNode> joint_two_d_nodes{
    {{0, 0}, 0.08857567709959145, {0.35228382780812173, -0.8245416984941897}},
    {{0, 1}, 0.11645769166684773, {0.35228382780812173, 1.0666184809818922}},
    {{1, 0}, 0.1776687377956338, {0.9218805848514784, -0.6647776529833975}},
    {{1, 1}, 0.19048299447953249, {0.9218805848514784, 1.3313386362182045}},
    {{2, 0}, 0.15428444892458543, {1.8890156130464315, -0.033677718187463165}},
    {{2, 1}, 0.1523861070036335, {1.8890156130464315, 2.0982669085315586}},
    {{3, 0}, 0.07333441126394492, {2.8879375917076855, 0.736827490296504}},
    {{3, 1}, 0.04253466226665016, {2.8879375917076855, 2.5990092798575777}},
    {{4, 0}, 0.0026964043713508467, {4.249275812071702, 0.736827490296504}},
    {{4, 1}, 0.0015639404106884188, {4.249275812071702, 2.5990092798575777}},
    {{5, 0}, 9.445966389657396e-06, {6.474115814581423, 0.736827490296504}},
    {{5, 1}, 5.478751151626726e-06, {6.474115814581423, 2.5990092798575777}},
};
const std::vector<double> joint_three_d_moments{1.0,
                                                0.35546875,
                                                1.51171875,
                                                1.59490966796875,
                                                0.3359375,
                                                0.7802734375,
                                                1.1204833984375,
                                                3.4904632568359375,
                                                1.44921875,
                                                1.21240234375,
                                                3.26776123046875,
                                                6.108665466308594,
                                                1.830078125,
                                                3.000244140625,
                                                5.733184814453125,
                                                14.935001373291016,
                                                5.2958984375,
                                                6.2723388671875,
                                                14.774887084960938,
                                                33.03034782409668,
                                                0.75,
                                                0.486328125,
                                                1.294921875,
                                                2.171905517578125,
                                                0.22265625,
                                                0.71337890625,
                                                1.18414306640625,
                                                3.5674209594726562,
                                                1.189453125,
                                                1.273681640625,
                                                3.269073486328125,
                                                7.071475982666016,
                                                1.4091796875,
                                                3.0677490234375,
                                                6.1882781982421875,
                                                17.053945541381836,
                                                4.74462890625,
                                                6.89923095703125,
                                                16.592811584472656,
                                                40.053677558898926,
                                                1.5,
                                                0.7529296875,
                                                2.4287109375,
                                                3.3680877685546875,
                                                0.474609375,
                                                1.298583984375,
                                                2.024505615234375,
                                                6.185268402099609,
                                                2.2763671875,
                                                2.1829833984375,
                                                5.7198944091796875,
                                                11.652975082397461,
                                                2.78173828125,
                                                5.31793212890625,
                                                10.488166809082031,
                                                28.255196571350098,
                                                8.716552734375,
                                                11.603485107421875,
                                                27.67397689819336,
                                                64.82643842697144,
                                                2.0625,
                                                1.11767578125,
                                                3.39990234375,
                                                4.997016906738281,
                                                0.6416015625,
                                                1.8336181640625,
                                                2.9126129150390625,
                                                8.860834121704102,
                                                3.16845703125,
                                                3.13824462890625,
                                                8.171699523925781,
                                                16.956582069396973,
                                                3.838623046875,
                                                7.618743896484375,
                                                15.129375457763672,
                                                41.045655727386475,
                                                12.2750244140625,
                                                16.777908325195312,
                                                40.11858558654785,
                                                94.86669659614563};
const std::vector<double> boundary_moments{1.0,         0.84375,       2.109375,  3.5859375,   0.75,         1.453125,      2.6953125,
                                           5.70703125,  1.5,           2.0859375, 4.27734375,  8.396484375,  2.0625,        3.17578125,
                                           6.298828125, 12.6767578125, 3.1875,    4.740234375, 9.5068359375, 18.97412109375};

const std::vector<double> hard_moments{1.0,
                                       0.5222222222222223,
                                       14.255555555555556,
                                       7.561111111111111,
                                       380.09222222222223,
                                       199.79611111111112,
                                       10975.754333333334,
                                       5736.502166666667,
                                       335177.6875666667,
                                       174674.65628333334,
                                       10767880.829816667,
                                       5607143.508658334,
                                       362805085.387715,
                                       189103049.4282325,
                                       12794433862.908176,
                                       6685985933.993151,
                                       471637155180.4094,
                                       247513722193.03674,
                                       18161196077248.203,
                                       9589336828847.295,
                                       730487852017315.1,
                                       388900279754036.06};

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

// x generalized with node count n, the given N_G and continuation, and y
// classical with n = 2, conditioned on x.
qmomkit::PhaseSpaceHierarchy generalized_parent_hierarchy(const std::size_t node_count, const std::size_t generalized_node_count,
                                                          const qmomkit::GeneralizedContinuation continuation)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::generalized;
    families.coordinates[0].generalized_options = {generalized_node_count, continuation, 1.0};
    return {{node_count, 2}, {0, 1}, families};
}

// Every moment of the layout of the hierarchy is reproduced by the terminal
// nodes, within the given tolerance times the corresponding absolute moment
// sum_j |W_j| prod_d |x_(d,j)|^(k_d), the scale of its rounding.
void verify_layout_moments(const qmomkit::CqmomResult& result, const std::vector<double>& moments, const double moment_tolerance)
{
    QMOMKIT_VERIFY_CHECK(result.ok());
    const std::vector<double>& weights = result.quadrature.weights();
    const std::vector<std::vector<double>>& abscissas = result.quadrature.abscissas();
    const qmomkit::PhaseSpaceHierarchy& hierarchy = result.quadrature.hierarchy();
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    for (const qmomkit::MultiIndexView index : qmomkit::create_cqmom_moment_layout(hierarchy).required_indices)
    {
        double reproduced = 0.0;
        double scale = 0.0;
        for (std::size_t node = 0; node < weights.size(); ++node)
        {
            double term = weights[node];
            for (std::size_t dimension = 0; dimension < hierarchy.number_of_dimensions(); ++dimension)
            {
                term *= std::pow(abscissas[dimension][node], static_cast<int>(index[dimension]));
            }
            reproduced += term;
            scale += std::abs(term);
        }
        QMOMKIT_VERIFY_NEAR(reproduced, moments[qmomkit::flatten_multi_index(index.to_multi_index(), extents)], moment_tolerance * scale);
    }
}

void verify_generalized_parent_with_an_independent_child_gives_the_product_rule()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy(3, 9, qmomkit::GeneralizedContinuation::normal);
    for (const bool adaptive : {false, true})
    {
        verify_terminal_nodes(qmomkit::compute_cqmom(case_of(hierarchy, independent_moments, adaptive, std::nullopt)), independent_nodes);
    }
}

void verify_generalized_parent_gives_the_gcqmom_quadrature_in_two_dimensions()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy(2, 6, qmomkit::GeneralizedContinuation::gamma);
    for (const bool adaptive : {false, true})
    {
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(case_of(hierarchy, joint_two_d_moments, adaptive, std::nullopt));
        verify_terminal_nodes(result, joint_two_d_nodes);
        verify_layout_moments(result, joint_two_d_moments, tolerance);
    }
}

void verify_generalized_middle_coordinate_reproduces_the_joint_moments_in_three_dimensions()
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(3)};
    families.coordinates[1].family = qmomkit::QmomFamily::generalized;
    families.coordinates[1].generalized_options = {6, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {0, 1, 2}, families);
    for (const bool adaptive : {false, true})
    {
        verify_layout_moments(qmomkit::compute_cqmom(case_of(hierarchy, joint_three_d_moments, adaptive, std::nullopt)), joint_three_d_moments,
                              three_dimensional_tolerance);
    }
}

void verify_generalized_parent_at_its_condition_number_extreme_reproduces_the_joint_moments()
{
    // x generalized with n = 5, N_G = 20 and the gamma continuation, and y
    // classical with n = 1, in fixed mode. Each node of x has one child.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::generalized;
    families.coordinates[0].generalized_options = {20, qmomkit::GeneralizedContinuation::gamma, 1.0};
    const qmomkit::PhaseSpaceHierarchy hierarchy({5, 1}, {0, 1}, families);
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(case_of(hierarchy, hard_moments, false, std::nullopt));
    QMOMKIT_VERIFY_CHECK(result.ok() && result.quadrature.weights().size() == 20);
    verify_layout_moments(result, hard_moments, hard_tolerance);
}

void verify_generalized_parent_on_the_boundary_equals_a_classical_parent()
{
    // A generalized parent at exactly two points holds its classical quadrature,
    // whose children come from the conditional Vandermonde solve, as those of a
    // classical parent do.
    const qmomkit::RawMomentTensor tensor{{5, 4}, boundary_moments};
    const auto reconstruct = [&tensor](const qmomkit::PhaseSpaceHierarchy& hierarchy)
    { return qmomkit::compute_cqmom(qmomkit::CqmomCase{qmomkit::extract_cqmom_moments(tensor, qmomkit::create_cqmom_moment_layout(hierarchy))}); };
    const qmomkit::CqmomResult generalized = reconstruct(generalized_parent_hierarchy(2, 6, qmomkit::GeneralizedContinuation::normal));
    const qmomkit::CqmomResult classical = reconstruct(qmomkit::PhaseSpaceHierarchy({2, 2}));
    QMOMKIT_VERIFY_CHECK(generalized.ok() && classical.ok());
    QMOMKIT_VERIFY_CHECK(generalized.quadrature.weights() == classical.quadrature.weights());
    QMOMKIT_VERIFY_CHECK(generalized.quadrature.abscissas() == classical.quadrature.abscissas());
    QMOMKIT_VERIFY_CHECK(generalized.quadrature.terminal_paths() == classical.quadrature.terminal_paths());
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
            {"generalized_parent_with_an_independent_child_gives_the_product_rule",
             verify_generalized_parent_with_an_independent_child_gives_the_product_rule},
            {"generalized_parent_gives_the_gcqmom_quadrature_in_two_dimensions",
             verify_generalized_parent_gives_the_gcqmom_quadrature_in_two_dimensions},
            {"generalized_middle_coordinate_reproduces_the_joint_moments_in_three_dimensions",
             verify_generalized_middle_coordinate_reproduces_the_joint_moments_in_three_dimensions},
            {"generalized_parent_at_its_condition_number_extreme_reproduces_the_joint_moments",
             verify_generalized_parent_at_its_condition_number_extreme_reproduces_the_joint_moments},
            {"generalized_parent_on_the_boundary_equals_a_classical_parent", verify_generalized_parent_on_the_boundary_equals_a_classical_parent},
        });
}
