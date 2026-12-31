// Two- and three-dimensional CHyQMOM through the public CQMOM workflow,
// against analytical moments of correlated Gaussians and references computed
// from the papers' formulas at 50 digits.
//
// What is verified
//   That a CQMOM hierarchy of two chyqmom coordinates, reconstructed through
//   compute_cqmom, a prepared case and its states, gives the quadrature of 2D
//   CHyQMOM (Fox, Laurent & Vie 2018, section 4; Patel, Desjardins & Fox 2019,
//   section 3.1) and stores the moments that this quadrature reproduces:
//   - correlated_gaussians_reproduce_the_central_moments: for four correlated
//     Gaussians, in both conditioning orders, the terminal quadrature
//     reproduces every central moment of degree at most 5;
//   - terminal_nodes_match_the_papers_form: for four sets of weighted points
//     that take neither the limiter nor the projection, the limiter only, the
//     projection only and both, the terminal weights and abscissas equal those
//     of the papers' form, and the record of the first level reports the
//     papers' flags;
//   - states_store_the_ten_moments: for 200 seeded mixtures of two Gaussians
//     with u first, the moments that a state stores equal those of its
//     quadrature. They equal the ten moments of the minimal set where the
//     papers' form does not project, and all but M_{0,3} and M_{0,4}, at least
//     one of which changes, where it does. The record of the first level
//     reports the projection exactly for the inputs that the papers' form
//     projects. At most half of the inputs project and at least one does, so
//     the case cannot pass vacuously;
//   - two_weighted_points_are_recovered: two weighted points, in both
//     conditioning orders, give a terminal quadrature of the same two points
//     to rounding, with two nodes at the root and one node at each child in
//     the active counts of the state, which stores the input moments;
//   - order_inside_the_block_keeps_the_ten_moments: with v first, as
//     states_store_the_ten_moments with u first, the record of the first level
//     reports the projection exactly for the seeded inputs that the papers'
//     form projects. For the seeded inputs that the papers' form projects in
//     neither conditioning order, the states of both orders store the ten
//     moments. Where it limits in neither order, the cross moments M_{2,1} and
//     M_{1,2} of the two quadratures agree, since both orders close them as
//     C_{2,1} = C_{1,1} C_{3,0} / C_{2,0} and
//     C_{1,2} = C_{1,1} C_{0,3} / C_{0,2} (2018, sections 4.3.1 and 4.3.2),
//     which the limiter breaks. The moments of fourth order M_{2,2}, M_{3,1}
//     and M_{1,3} close differently in the two orders (2018, section 4.4), and
//     each differs for more than half of the inputs.
//   That a CQMOM hierarchy of three chyqmom coordinates, reconstructed likewise,
//   gives the quadrature of 3D CHyQMOM (Patel, Desjardins & Fox 2019, section
//   4.1 and Appendix A) and stores the moments that this quadrature
//   reproduces:
//   - trivariate_gaussians_reproduce_the_central_moments: for four trivariate
//     Gaussians, in all six conditioning orders, the terminal quadrature
//     reproduces every central moment of total degree at most 5;
//   - terminal_nodes_of_three_coordinates_match_the_papers_form: for seven sets
//     of weighted points that take no branch, the limiter of v, the limiter of
//     w, the limiter of the middle level, the projection of v, the projection
//     of the middle level and a conditional correlation set to +1 or -1, the
//     terminal weights and abscissas equal those of the paper's form. The
//     record of the first level reports the paper's flags of the statistics of
//     v and of w and of the correlation, and the records of the second level
//     report the limiter and the projection of the middle level exactly where
//     the paper's form takes them;
//   - states_store_the_sixteen_moments: for 200 seeded mixtures of two
//     trivariate Gaussians in the order u, v, w, the moments that a state
//     stores equal those of its quadrature. They equal the sixteen moments of
//     eq. 26, except those that the branches of the paper's form change: a
//     projection of v changes M_{0,3,0} and M_{0,4,0}, a projection of w or of
//     the middle level M_{0,0,3} and M_{0,0,4}, and a correlation set to +1 or
//     -1 these and M_{0,1,1}. At least one of these changes exactly where the
//     paper's form takes such a branch, which the records report there and
//     nowhere else. At least one input and at most half take one, so the case
//     cannot pass vacuously;
//   - order_inside_three_coordinates_keeps_the_sixteen_moments: for the seeded
//     mixtures in each of the six conditioning orders, the records report the
//     branches that change moments exactly where the paper's form takes them
//     in that order, and where it takes none, the state stores the sixteen
//     moments, which holds for at least half of the combinations.
//   That a CQMOM hierarchy with one or two classical coordinates before the
//   chyqmom coordinates gives at each parent node the quadrature of CHyQMOM
//   for the conditional moments of that node:
//   - joint_gaussians_under_a_classical_coordinate_reproduce_the_moments: for
//     two joint Gaussians of a classical coordinate of node count 4 and two
//     chyqmom coordinates, and two with three, the moments of the chyqmom
//     coordinates conditioned on the classical one are polynomials in it of
//     degree at most 4, which the conditional solve on its four nodes gives
//     exactly, and each node holds a conditional Gaussian, whose moments
//     CHyQMOM reproduces to total degree 5. The terminal quadrature therefore
//     reproduces every joint moment of order at most 5 in the chyqmom
//     coordinates and at most 7 in all;
//   - terminal_nodes_under_a_classical_coordinate_match_the_papers_form: for
//     the point sets above as clusters at values near zero of one classical
//     coordinate, the four sets of two coordinates under a node count of 4,
//     four sets of three under a node count of 4 and the other three under a
//     node count of 3, the terminal points at each parent node equal those of
//     the papers' form for the moments of its cluster, at the cluster's value,
//     and the records of that parent node report the papers' flags of the
//     cluster;
//   - terminal_nodes_under_two_classical_coordinates_match_the_papers_form: as
//     the previous case, for four clusters on a grid of two classical
//     coordinates of node count 2, with two and with three chyqmom
//     coordinates.
//
// How the reference is constructed
//   The script chyqmom_coordinates.py, beside this file, generated
//   chyqmom_coordinates.inc from the inputs and the papers' form of
//   chyqmom_child_statistics.py. Every input moment is computed in exact
//   rational arithmetic and rounded to double once. The Gaussian central
//   moments follow from Isserlis' theorem. The terminal nodes of the papers'
//   form are evaluated at 50 digits with mpmath, from the three-node rule of
//   2018 eqs. 16 and 19 for the first coordinate and for each child of the
//   child statistics of chyqmom_child_statistics.py. The script gives the
//   seeded mixtures the limited and projected flags of the papers' form with u
//   first and with v first. The two weighted points have binary weights and
//   abscissas, so their moments are exact in double precision. The inputs of
//   three chyqmom coordinates and the paper's form come from
//   chyqmom_pair_statistics.py, which computes them likewise and evaluates the
//   terminal points of the paper's form at 50 digits, with the departures of
//   the implementation that chyqmom_pair_statistics.cpp states. The script
//   gives the seeded mixtures the flags of the paper's form in each of the six
//   conditioning orders. The script also gives the raw moments of the joint
//   Gaussians, from Stein's lemma in exact rational arithmetic, rounded to
//   double once, and the terminal points and the flags of the papers' form of
//   each cluster at 50 digits, from the functions above. The clusters have
//   binary weights, abscissas and parent values, from which this case computes
//   their moments.
//
// Error metric and pass criteria
//   A central moment C_{i,j} relative to sigma_u^i sigma_v^j, a raw moment
//   M_{i,j} relative to M_{0,0} (|mean_u| + sigma_u)^i (|mean_v| + sigma_v)^j,
//   a terminal weight relative to M_{0,0}, and an abscissa relative to the
//   standard deviation of its coordinate, each with the tolerance 1e-12 of the
//   two-dimensional cases of README.md. The largest errors observed are
//   5.8e-15 for the Gaussians, 2.1e-15 for the papers' form, 3.8e-15 for the
//   stored moments, 9.2e-16 for the two points and 8.6e-16 for M_{2,1} and
//   M_{1,2} of the two orders. A change of M_{0,3} or M_{0,4} by the
//   projection counts when it exceeds the tolerance, and a moment of fourth
//   order differs between the orders when the difference exceeds 1e-3 of its
//   scale. Five of the 200 seeded inputs project with u first, 180 project in
//   neither order, and 165 of these are limited in neither order. M_{2,2},
//   M_{3,1} and M_{1,3} differ for 131, 149 and 146 of the 180. For three
//   coordinates, the moments and positions are measured likewise, in three
//   coordinates, with the same tolerance. The largest errors observed are
//   2.2e-14 for the trivariate Gaussians, 2.4e-15 for the paper's form,
//   5.9e-15 for the stored moments and 8.9e-15 for the six orders. Four of the
//   200 seeded inputs take a branch that changes moments in the order u, v, w,
//   and 1167 of the 1200 combinations of inputs and orders take none. Under
//   classical coordinates, a joint moment is measured relative to the product
//   of the mean's magnitude plus the standard deviation to the power of each
//   order, a terminal weight relative to the total weight, a position of a
//   chyqmom coordinate relative to the standard deviation of that coordinate
//   in its cluster, and a parent position relative to the larger of 1 and the
//   parent's value, with the same tolerance. The conditional moments carry the
//   rounding of the conditional solve, which the rules amplify near their
//   branches. The largest errors observed are 7.2e-15 for the joint
//   Gaussians, 6.5e-14 for the clusters under one classical coordinate and
//   1.3e-14 under two.
//
// Reproduce
//   ctest -R "^verification_cqmom_chyqmom_coordinates_"
//   The references: python3 -B chyqmom_coordinates.py, with mpmath, writes
//   chyqmom_coordinates.inc.
//
// Build modes
//   Both. QMOMKIT_VERIFY_CHECK and QMOMKIT_VERIFY_NEAR report and exit rather
//   than relying on assert(), so NDEBUG does not weaken this study.

#include "../verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace
{

constexpr double tolerance = 1.0e-12;

struct GaussianCase
{
    double rho = 0.0;
    double sigma_u = 0.0;
    double sigma_v = 0.0;
    double mean_u = 0.0;
    double mean_v = 0.0;
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
    // central[i][j] = C_{i,j}, for i + j <= 5.
    std::vector<std::vector<double>> central;
};

struct PointSetCase
{
    const char* name = "";
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
    bool limited = false;
    bool projected = false;
    // The terminal weights and the abscissas of u and v of the papers' form,
    // the first level in increasing order of u and the nodes of each child in
    // increasing order of v.
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
};

struct SeededCase
{
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
    // Whether the papers' form limits and whether it projects the child
    // statistics, with u first and with v first.
    bool limited_u_first = false;
    bool projected_u_first = false;
    bool limited_v_first = false;
    bool projected_v_first = false;
};

// The sixteen moments of three chyqmom coordinates (Patel, Desjardins & Fox
// 2019, eq. 26): M_{0,0,0}, ..., M_{4,0,0} of u, M_{0,0,0}, ..., M_{0,4,0} of
// v, M_{0,0,0}, ..., M_{0,0,4} of w, and the cross moments M_{1,1,0},
// M_{1,0,1} and M_{0,1,1}.
struct ThreeCoordinateMoments
{
    std::vector<double> first;
    std::vector<double> second;
    std::vector<double> third;
    double second_cross = 0.0;
    double third_cross = 0.0;
    double pair_cross = 0.0;
};

struct OrderedMoment
{
    int u = 0;
    int v = 0;
    int w = 0;
    double value = 0.0;
};

struct TrivariateGaussianCase
{
    std::array<double, 3> sigma{};
    ThreeCoordinateMoments moments;
    // The central moments C_{i,j,k} of total degree at most 5.
    std::vector<OrderedMoment> central;
};

// The flags of the paper's form in a conditioning order: the limiter and the
// projection of the statistics of the second and of the third coordinate at
// the first level, a conditional correlation set to +1 or -1, and the
// limiter and the projection of the middle level at any node of the first.
struct ThreeCoordinateFlags
{
    bool second_limited = false;
    bool second_projected = false;
    bool third_limited = false;
    bool third_projected = false;
    bool correlation_limited = false;
    bool middle_limited = false;
    bool middle_projected = false;
};

struct ThreeCoordinatePointSetCase
{
    const char* name = "";
    ThreeCoordinateMoments moments;
    ThreeCoordinateFlags flags;
    // The terminal points of the paper's form as u, v, w and the weight, the
    // first level in increasing order of u, the nodes of v at each node of u
    // in increasing order of v, and the nodes of w likewise.
    std::vector<std::array<double, 4>> points;
};

struct ThreeCoordinateSeededCase
{
    ThreeCoordinateMoments moments;
    // The flags of the paper's form in each conditioning order, the orders in
    // the sequence of std::next_permutation from 0, 1, 2.
    std::vector<ThreeCoordinateFlags> flags_by_order;
};

// A moment of a classical coordinate and up to three chyqmom coordinates, as
// the orders of the coordinates in phase-space order, unused orders zero.
struct ParentMoment
{
    std::array<int, 4> orders{};
    double value = 0.0;
};

// A joint Gaussian of a classical coordinate x, phase-space dimension 0, and
// two or three chyqmom coordinates, with the moments that a layout under a
// classical coordinate of node count 4 reads and the joint moments that the
// terminal quadrature reproduces.
struct JointGaussianCase
{
    std::size_t chyqmom_count = 0;
    std::vector<double> mean;
    std::vector<double> sigma;
    std::vector<ParentMoment> inputs;
    std::vector<ParentMoment> reproduced;
};

// A cluster of weighted points of the chyqmom coordinates at given values of
// the classical coordinates before them. The weights include the weight of
// the cluster. The terminal points of the papers' form for the cluster's
// moments hold the chyqmom abscissas and the weight, in the order of the
// reconstruction. With two chyqmom coordinates, the flags of the third
// coordinate, of the correlation and of the middle level are false.
struct ParentCluster
{
    std::vector<double> parent;
    std::vector<double> weights;
    std::vector<std::vector<double>> abscissas;
    ThreeCoordinateFlags flags;
    std::vector<std::vector<double>> points;
};

// Clusters under one or two classical coordinates, in the order of the
// parent nodes: by the value of the first parent, then of the second.
struct ClusterCase
{
    std::vector<std::size_t> parent_node_counts;
    std::size_t chyqmom_count = 0;
    std::vector<ParentCluster> clusters;
};

#include "chyqmom_coordinates.inc"

// The conditioning orders with u, phase-space dimension 0, first and with v,
// dimension 1, first.
const std::vector<std::size_t> u_first{0, 1};
const std::vector<std::size_t> v_first{1, 0};

// The ten moments of the minimal set (Fox, Laurent & Vie 2018, eq. 35) as
// orders (i, j) of u and v.
const std::vector<std::pair<int, int>> minimal_set{{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}, {3, 0}, {0, 3}, {4, 0}, {0, 4}};

qmomkit::PhaseSpaceHierarchy block_hierarchy(const std::vector<std::size_t>& order)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::chyqmom;
    families.coordinates[1].family = qmomkit::QmomFamily::chyqmom;
    return qmomkit::PhaseSpaceHierarchy({2, 2}, order, families);
}

// M_{i,j} of the moments M_{0,0}, ..., M_{4,0} of u, M_{0,0}, ..., M_{0,4} of v
// and M_{1,1}.
double input_moment(const std::vector<double>& first, const std::vector<double>& second, const double cross, const int order_u, const int order_v)
{
    if (order_u == 0)
    {
        return second[static_cast<std::size_t>(order_v)];
    }
    if (order_v == 0)
    {
        return first[static_cast<std::size_t>(order_u)];
    }
    return cross;
}

// The layout of two chyqmom coordinates holds exactly the ten moments, each
// written in phase-space order, so the moment data of a case are the input
// moments.
qmomkit::CqmomCase block_case(const std::vector<std::size_t>& order, const std::vector<double>& first, const std::vector<double>& second,
                              const double cross, const qmomkit::CqmomDiagnosticLevel diagnostic_level = qmomkit::CqmomDiagnosticLevel::none)
{
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(block_hierarchy(order));
    std::vector<double> values;
    for (const qmomkit::MultiIndexView index : layout.required_indices)
    {
        values.push_back(input_moment(first, second, cross, static_cast<int>(index[0]), static_cast<int>(index[1])));
    }
    return qmomkit::CqmomCase{qmomkit::CqmomMomentData{layout, std::move(values)}, {}, qmomkit::QmomOptions{}, diagnostic_level};
}

double raw_moment(const qmomkit::CqmomQuadrature& quadrature, const int order_u, const int order_v)
{
    double sum = 0.0;
    for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
    {
        sum += quadrature.weights()[node] * std::pow(quadrature.abscissas()[0][node], order_u) * std::pow(quadrature.abscissas()[1][node], order_v);
    }
    return sum;
}

double central_moment(const qmomkit::CqmomQuadrature& quadrature, const int order_u, const int order_v)
{
    const double total = raw_moment(quadrature, 0, 0);
    const double mean_u = raw_moment(quadrature, 1, 0) / total;
    const double mean_v = raw_moment(quadrature, 0, 1) / total;
    double sum = 0.0;
    for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
    {
        sum += quadrature.weights()[node] * std::pow(quadrature.abscissas()[0][node] - mean_u, order_u) *
               std::pow(quadrature.abscissas()[1][node] - mean_v, order_v);
    }
    return sum / total;
}

double standard_deviation(const std::vector<double>& moments)
{
    const double mean = moments[1] / moments[0];
    return std::sqrt((moments[2] / moments[0]) - (mean * mean));
}

double moment_scale(const std::vector<double>& first, const std::vector<double>& second, const int order_u, const int order_v)
{
    const double mean_u = first[1] / first[0];
    const double mean_v = second[1] / first[0];
    return first[0] * std::pow(std::abs(mean_u) + standard_deviation(first), order_u) *
           std::pow(std::abs(mean_v) + standard_deviation(second), order_v);
}

// Checks that the state stores the ten input moments, each within the
// tolerance relative to its scale.
void verify_stored_moments(const qmomkit::CqmomState& state, const std::vector<double>& first, const std::vector<double>& second, const double cross)
{
    for (const auto& [order_u, order_v] : minimal_set)
    {
        const std::optional<double> stored = state.moment(qmomkit::MultiIndex{static_cast<std::size_t>(order_u), static_cast<std::size_t>(order_v)});
        QMOMKIT_VERIFY_CHECK(stored.has_value());
        QMOMKIT_VERIFY_NEAR(*stored, input_moment(first, second, cross, order_u, order_v), tolerance * moment_scale(first, second, order_u, order_v));
    }
}

// The sixteen moments as orders (i, j, k) of u, v and w.
const std::vector<std::array<int, 3>> sixteen_moments{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}, {4, 0, 0}, {0, 1, 0}, {0, 2, 0}, {0, 3, 0},
                                                      {0, 4, 0}, {0, 0, 1}, {0, 0, 2}, {0, 0, 3}, {0, 0, 4}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}};

qmomkit::PhaseSpaceHierarchy three_coordinate_hierarchy(const std::vector<std::size_t>& order)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(3)};
    for (qmomkit::CoordinateFamily& coordinate : families.coordinates)
    {
        coordinate.family = qmomkit::QmomFamily::chyqmom;
    }
    return qmomkit::PhaseSpaceHierarchy({2, 2, 2}, order, families);
}

// M_{i,j,k} of the sixteen moments, in phase-space order.
double input_moment(const ThreeCoordinateMoments& moments, const std::array<int, 3>& order)
{
    const auto [i, j, k] = order;
    if (j == 0 && k == 0)
    {
        return moments.first[static_cast<std::size_t>(i)];
    }
    if (i == 0 && k == 0)
    {
        return moments.second[static_cast<std::size_t>(j)];
    }
    if (i == 0 && j == 0)
    {
        return moments.third[static_cast<std::size_t>(k)];
    }
    if (k == 0)
    {
        return moments.second_cross;
    }
    return j == 0 ? moments.third_cross : moments.pair_cross;
}

// The layout of three chyqmom coordinates holds exactly the sixteen moments,
// each written in phase-space order, in every conditioning order, so the
// moment data of a case are the input moments.
qmomkit::CqmomCase three_coordinate_case(const std::vector<std::size_t>& order, const ThreeCoordinateMoments& moments,
                                         const qmomkit::CqmomDiagnosticLevel diagnostic_level = qmomkit::CqmomDiagnosticLevel::none)
{
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(three_coordinate_hierarchy(order));
    std::vector<double> values;
    for (const qmomkit::MultiIndexView index : layout.required_indices)
    {
        values.push_back(input_moment(moments, {static_cast<int>(index[0]), static_cast<int>(index[1]), static_cast<int>(index[2])}));
    }
    return qmomkit::CqmomCase{qmomkit::CqmomMomentData{layout, std::move(values)}, {}, qmomkit::QmomOptions{}, diagnostic_level};
}

double raw_moment(const qmomkit::CqmomQuadrature& quadrature, const std::array<int, 3>& order)
{
    double sum = 0.0;
    for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
    {
        double contribution = quadrature.weights()[node];
        for (std::size_t d = 0; d < 3; ++d)
        {
            contribution *= std::pow(quadrature.abscissas()[d][node], order[d]);
        }
        sum += contribution;
    }
    return sum;
}

double central_moment(const qmomkit::CqmomQuadrature& quadrature, const std::array<int, 3>& order)
{
    const double total = raw_moment(quadrature, {0, 0, 0});
    const std::array<double, 3> mean{raw_moment(quadrature, {1, 0, 0}) / total, raw_moment(quadrature, {0, 1, 0}) / total,
                                     raw_moment(quadrature, {0, 0, 1}) / total};
    double sum = 0.0;
    for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
    {
        double contribution = quadrature.weights()[node];
        for (std::size_t d = 0; d < 3; ++d)
        {
            contribution *= std::pow(quadrature.abscissas()[d][node] - mean[d], order[d]);
        }
        sum += contribution;
    }
    return sum / total;
}

std::array<double, 3> standard_deviations(const ThreeCoordinateMoments& moments)
{
    return {standard_deviation(moments.first), standard_deviation(moments.second), standard_deviation(moments.third)};
}

double moment_scale(const ThreeCoordinateMoments& moments, const std::array<int, 3>& order)
{
    const std::array<const std::vector<double>*, 3> marginals{&moments.first, &moments.second, &moments.third};
    double scale = moments.first[0];
    for (std::size_t d = 0; d < 3; ++d)
    {
        const std::vector<double>& marginal = *marginals[d];
        scale *= std::pow(std::abs(marginal[1] / marginal[0]) + standard_deviation(marginal), order[d]);
    }
    return scale;
}

// Whether a moment changes on the branches that the flags of a conditioning
// order mark: a projection of the statistics of the second coordinate changes
// its moments of orders 3 and 4, a projection of those of the third or of the
// middle level the moments of orders 3 and 4 of the third, and a correlation
// set to +1 or -1 these and the cross moment of the second and the third
// coordinate. The limiters change no moment.
bool changed_by_branches(const ThreeCoordinateFlags& flags, const std::vector<std::size_t>& conditioning_order, const std::array<int, 3>& order)
{
    const std::size_t first = conditioning_order[0];
    const std::size_t second = conditioning_order[1];
    const std::size_t third = conditioning_order[2];
    const bool higher_of_second = order[first] == 0 && order[third] == 0 && order[second] >= 3;
    const bool higher_of_third = order[first] == 0 && order[second] == 0 && order[third] >= 3;
    const bool cross_of_second_and_third = order[first] == 0 && order[second] == 1 && order[third] == 1;
    return (flags.second_projected && higher_of_second) ||
           ((flags.third_projected || flags.middle_projected || flags.correlation_limited) && higher_of_third) ||
           (flags.correlation_limited && cross_of_second_and_third);
}

bool changes_a_moment(const ThreeCoordinateFlags& flags)
{
    return flags.second_projected || flags.third_projected || flags.middle_projected || flags.correlation_limited;
}

// Checks that the records of a reconstruction report the projections and the
// conditional correlation set to +1 or -1 exactly where the paper's form takes
// them: the record of the first coordinate for the first level, and the
// records of the second coordinate together for the middle level.
void verify_moment_changing_flags(const qmomkit::CqmomResult& result, const ThreeCoordinateFlags& flags)
{
    QMOMKIT_VERIFY_CHECK(!result.diagnostics.empty() && result.diagnostics.front().conditioning_level == 0);
    const qmomkit::CqmomDiagnostics& record = result.diagnostics.front();
    QMOMKIT_VERIFY_CHECK(record.chyqmom_projected == flags.second_projected && record.chyqmom_third_projected == flags.third_projected);
    QMOMKIT_VERIFY_CHECK(record.chyqmom_correlation_limited == flags.correlation_limited);
    bool middle_projected = false;
    for (const qmomkit::CqmomDiagnostics& branch_record : result.diagnostics)
    {
        middle_projected = middle_projected || (branch_record.conditioning_level == 1 && branch_record.chyqmom_projected);
    }
    QMOMKIT_VERIFY_CHECK(middle_projected == flags.middle_projected);
}

void verify_correlated_gaussians_reproduce_the_central_moments()
{
    for (const GaussianCase& gaussian : gaussian_cases)
    {
        for (const std::vector<std::size_t>& order : {u_first, v_first})
        {
            const qmomkit::CqmomResult result =
                qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{block_case(order, gaussian.first, gaussian.second, gaussian.cross)});
            QMOMKIT_VERIFY_CHECK(result.ok() && result.quadrature.weights().size() == 9);
            for (int order_u = 0; order_u <= 5; ++order_u)
            {
                for (int order_v = 0; order_u + order_v <= 5; ++order_v)
                {
                    QMOMKIT_VERIFY_NEAR(central_moment(result.quadrature, order_u, order_v),
                                        gaussian.central[static_cast<std::size_t>(order_u)][static_cast<std::size_t>(order_v)],
                                        tolerance * std::pow(gaussian.sigma_u, order_u) * std::pow(gaussian.sigma_v, order_v));
                }
            }
        }
    }
}

void verify_terminal_nodes_match_the_papers_form()
{
    for (const PointSetCase& point_set : point_set_cases)
    {
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{
            block_case(u_first, point_set.first, point_set.second, point_set.cross, qmomkit::CqmomDiagnosticLevel::detailed)});
        QMOMKIT_VERIFY_CHECK(result.ok());
        const qmomkit::CqmomQuadrature& quadrature = result.quadrature;
        QMOMKIT_VERIFY_CHECK(quadrature.weights().size() == point_set.weights.size());
        const double sigma_u = standard_deviation(point_set.first);
        const double sigma_v = standard_deviation(point_set.second);
        for (std::size_t node = 0; node < point_set.weights.size(); ++node)
        {
            QMOMKIT_VERIFY_NEAR(quadrature.weights()[node], point_set.weights[node], tolerance * point_set.first[0]);
            QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[0][node], point_set.u[node], tolerance * sigma_u);
            QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[1][node], point_set.v[node], tolerance * sigma_v);
        }
        const qmomkit::CqmomDiagnostics& record = result.diagnostics.front();
        QMOMKIT_VERIFY_CHECK(record.conditioning_level == 0);
        QMOMKIT_VERIFY_CHECK(record.chyqmom_limited == point_set.limited && record.chyqmom_projected == point_set.projected);
    }
}

void verify_states_store_the_ten_moments()
{
    std::size_t projected = 0;
    for (const SeededCase& seeded : seeded_cases)
    {
        const qmomkit::CqmomPreparedCase prepared{
            block_case(u_first, seeded.first, seeded.second, seeded.cross, qmomkit::CqmomDiagnosticLevel::basic)};
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared);
        QMOMKIT_VERIFY_CHECK(result.ok() && !result.diagnostics.empty());
        QMOMKIT_VERIFY_CHECK(result.diagnostics.front().chyqmom_projected == seeded.projected_u_first);
        projected += seeded.projected_u_first ? 1 : 0;

        const qmomkit::CqmomState state = prepared.initial_state();
        bool projection_changed_a_moment = false;
        for (const auto& [order_u, order_v] : minimal_set)
        {
            const std::optional<double> stored =
                state.moment(qmomkit::MultiIndex{static_cast<std::size_t>(order_u), static_cast<std::size_t>(order_v)});
            QMOMKIT_VERIFY_CHECK(stored.has_value());
            const double bound = tolerance * moment_scale(seeded.first, seeded.second, order_u, order_v);
            QMOMKIT_VERIFY_NEAR(*stored, raw_moment(state.quadrature(), order_u, order_v), bound);
            const double input = input_moment(seeded.first, seeded.second, seeded.cross, order_u, order_v);
            // The projection changes M_{0,3} and M_{0,4} only.
            if (seeded.projected_u_first && order_u == 0 && order_v >= 3)
            {
                projection_changed_a_moment = projection_changed_a_moment || std::abs(*stored - input) > bound;
                continue;
            }
            QMOMKIT_VERIFY_NEAR(*stored, input, bound);
        }
        QMOMKIT_VERIFY_CHECK(projection_changed_a_moment == seeded.projected_u_first);
    }
    QMOMKIT_VERIFY_CHECK(projected > 0 && 2 * projected <= seeded_cases.size());
}

void verify_two_weighted_points_are_recovered()
{
    // Two weighted points with binary weights and abscissas, whose moments are
    // exact in double precision.
    const std::vector<double> weights{0.375, 0.625};
    const std::vector<double> u{-1.0, 1.5};
    const std::vector<double> v{2.0, -0.75};
    std::vector<double> first(5, 0.0);
    std::vector<double> second(5, 0.0);
    double cross = 0.0;
    for (std::size_t point = 0; point < weights.size(); ++point)
    {
        for (int order = 0; order < 5; ++order)
        {
            first[static_cast<std::size_t>(order)] += weights[point] * std::pow(u[point], order);
            second[static_cast<std::size_t>(order)] += weights[point] * std::pow(v[point], order);
        }
        cross += weights[point] * u[point] * v[point];
    }
    const double sigma_u = standard_deviation(first);
    const double sigma_v = standard_deviation(second);

    for (const std::vector<std::size_t>& order : {u_first, v_first})
    {
        const qmomkit::CqmomPreparedCase prepared{block_case(order, first, second, cross)};
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared);
        QMOMKIT_VERIFY_CHECK(result.ok() && result.quadrature.weights().size() == 2);
        // The first level holds the two values of the first coordinate in
        // increasing order: u = -1 before u = 1.5, and v = -0.75 before v = 2.
        for (std::size_t node = 0; node < 2; ++node)
        {
            const std::size_t point = order == u_first ? node : 1 - node;
            QMOMKIT_VERIFY_NEAR(result.quadrature.weights()[node], weights[point], tolerance);
            QMOMKIT_VERIFY_NEAR(result.quadrature.abscissas()[0][node], u[point], tolerance * sigma_u);
            QMOMKIT_VERIFY_NEAR(result.quadrature.abscissas()[1][node], v[point], tolerance * sigma_v);
        }

        const qmomkit::CqmomState state = prepared.initial_state();
        const std::vector<qmomkit::CqmomActiveBranchCount>& counts = state.active_branch_counts();
        QMOMKIT_VERIFY_CHECK(counts.size() == 3);
        QMOMKIT_VERIFY_CHECK(counts[0].active_node_count == 2 && counts[1].active_node_count == 1 && counts[2].active_node_count == 1);
        verify_stored_moments(state, first, second, cross);
    }
}

void verify_order_inside_the_block_keeps_the_ten_moments()
{
    const std::vector<std::pair<int, int>> third_order{{2, 1}, {1, 2}};
    const std::vector<std::pair<int, int>> fourth_order{{2, 2}, {3, 1}, {1, 3}};
    std::size_t compared = 0;
    std::size_t without_limiter = 0;
    std::vector<std::size_t> differ(fourth_order.size(), 0);
    for (const SeededCase& seeded : seeded_cases)
    {
        const qmomkit::CqmomPreparedCase v_case{block_case(v_first, seeded.first, seeded.second, seeded.cross, qmomkit::CqmomDiagnosticLevel::basic)};
        const qmomkit::CqmomResult v_result = qmomkit::compute_cqmom(v_case);
        QMOMKIT_VERIFY_CHECK(v_result.ok() && !v_result.diagnostics.empty());
        QMOMKIT_VERIFY_CHECK(v_result.diagnostics.front().chyqmom_projected == seeded.projected_v_first);
        if (seeded.projected_u_first || seeded.projected_v_first)
        {
            continue;
        }
        ++compared;
        const qmomkit::CqmomPreparedCase u_case{block_case(u_first, seeded.first, seeded.second, seeded.cross)};
        const qmomkit::CqmomState u_state = u_case.initial_state();
        const qmomkit::CqmomState v_state = v_case.initial_state();
        verify_stored_moments(u_state, seeded.first, seeded.second, seeded.cross);
        verify_stored_moments(v_state, seeded.first, seeded.second, seeded.cross);
        const auto difference = [&](const int order_u, const int order_v)
        { return std::abs(raw_moment(u_state.quadrature(), order_u, order_v) - raw_moment(v_state.quadrature(), order_u, order_v)); };
        if (!seeded.limited_u_first && !seeded.limited_v_first)
        {
            ++without_limiter;
            for (const auto& [order_u, order_v] : third_order)
            {
                QMOMKIT_VERIFY_NEAR(difference(order_u, order_v), 0.0, tolerance * moment_scale(seeded.first, seeded.second, order_u, order_v));
            }
        }
        for (std::size_t k = 0; k < fourth_order.size(); ++k)
        {
            const auto [order_u, order_v] = fourth_order[k];
            differ[k] += difference(order_u, order_v) > 1.0e-3 * moment_scale(seeded.first, seeded.second, order_u, order_v) ? 1 : 0;
        }
    }
    QMOMKIT_VERIFY_CHECK(2 * compared >= seeded_cases.size() && 2 * without_limiter >= compared);
    for (const std::size_t count : differ)
    {
        QMOMKIT_VERIFY_CHECK(2 * count > compared);
    }
}

void verify_trivariate_gaussians_reproduce_the_central_moments()
{
    for (const TrivariateGaussianCase& gaussian : trivariate_gaussian_cases)
    {
        std::vector<std::size_t> order{0, 1, 2};
        do
        {
            const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{three_coordinate_case(order, gaussian.moments)});
            QMOMKIT_VERIFY_CHECK(result.ok() && result.quadrature.weights().size() == 27);
            for (const OrderedMoment& central : gaussian.central)
            {
                QMOMKIT_VERIFY_NEAR(central_moment(result.quadrature, {central.u, central.v, central.w}), central.value,
                                    tolerance * std::pow(gaussian.sigma[0], central.u) * std::pow(gaussian.sigma[1], central.v) *
                                        std::pow(gaussian.sigma[2], central.w));
            }
        } while (std::next_permutation(order.begin(), order.end()));
    }
}

void verify_terminal_nodes_of_three_coordinates_match_the_papers_form()
{
    for (const ThreeCoordinatePointSetCase& point_set : three_coordinate_point_set_cases)
    {
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(
            qmomkit::CqmomPreparedCase{three_coordinate_case({0, 1, 2}, point_set.moments, qmomkit::CqmomDiagnosticLevel::detailed)});
        QMOMKIT_VERIFY_CHECK(result.ok());
        const qmomkit::CqmomQuadrature& quadrature = result.quadrature;
        QMOMKIT_VERIFY_CHECK(quadrature.weights().size() == point_set.points.size());
        const std::array<double, 3> sigma = standard_deviations(point_set.moments);
        for (std::size_t node = 0; node < point_set.points.size(); ++node)
        {
            const std::array<double, 4>& point = point_set.points[node];
            QMOMKIT_VERIFY_NEAR(quadrature.weights()[node], point[3], tolerance * point_set.moments.first[0]);
            for (std::size_t d = 0; d < 3; ++d)
            {
                QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[d][node], point[d], tolerance * sigma[d]);
            }
        }
        const ThreeCoordinateFlags& flags = point_set.flags;
        const qmomkit::CqmomDiagnostics& record = result.diagnostics.front();
        QMOMKIT_VERIFY_CHECK(record.conditioning_level == 0);
        QMOMKIT_VERIFY_CHECK(record.chyqmom_limited == flags.second_limited && record.chyqmom_projected == flags.second_projected);
        QMOMKIT_VERIFY_CHECK(record.chyqmom_third_limited == flags.third_limited && record.chyqmom_third_projected == flags.third_projected);
        QMOMKIT_VERIFY_CHECK(record.chyqmom_correlation_limited == flags.correlation_limited);
        bool middle_limited = false;
        bool middle_projected = false;
        for (const qmomkit::CqmomDiagnostics& branch_record : result.diagnostics)
        {
            if (branch_record.conditioning_level == 1)
            {
                middle_limited = middle_limited || branch_record.chyqmom_limited;
                middle_projected = middle_projected || branch_record.chyqmom_projected;
            }
        }
        QMOMKIT_VERIFY_CHECK(middle_limited == flags.middle_limited && middle_projected == flags.middle_projected);
    }
}

void verify_states_store_the_sixteen_moments()
{
    const std::vector<std::size_t> order{0, 1, 2};
    std::size_t changing = 0;
    for (const ThreeCoordinateSeededCase& seeded : three_coordinate_seeded_cases)
    {
        const ThreeCoordinateFlags& flags = seeded.flags_by_order.front();
        const qmomkit::CqmomPreparedCase prepared{three_coordinate_case(order, seeded.moments, qmomkit::CqmomDiagnosticLevel::basic)};
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared);
        QMOMKIT_VERIFY_CHECK(result.ok());
        verify_moment_changing_flags(result, flags);
        changing += changes_a_moment(flags) ? 1 : 0;

        const qmomkit::CqmomState state = prepared.initial_state();
        bool branches_changed_a_moment = false;
        for (const std::array<int, 3>& moment : sixteen_moments)
        {
            const std::optional<double> stored = state.moment(
                qmomkit::MultiIndex{static_cast<std::size_t>(moment[0]), static_cast<std::size_t>(moment[1]), static_cast<std::size_t>(moment[2])});
            QMOMKIT_VERIFY_CHECK(stored.has_value());
            const double bound = tolerance * moment_scale(seeded.moments, moment);
            QMOMKIT_VERIFY_NEAR(*stored, raw_moment(state.quadrature(), moment), bound);
            const double input = input_moment(seeded.moments, moment);
            if (changed_by_branches(flags, order, moment))
            {
                branches_changed_a_moment = branches_changed_a_moment || std::abs(*stored - input) > bound;
                continue;
            }
            QMOMKIT_VERIFY_NEAR(*stored, input, bound);
        }
        QMOMKIT_VERIFY_CHECK(branches_changed_a_moment == changes_a_moment(flags));
    }
    QMOMKIT_VERIFY_CHECK(changing > 0 && 2 * changing <= three_coordinate_seeded_cases.size());
}

void verify_order_inside_three_coordinates_keeps_the_sixteen_moments()
{
    std::size_t combinations = 0;
    std::size_t compared = 0;
    for (const ThreeCoordinateSeededCase& seeded : three_coordinate_seeded_cases)
    {
        std::vector<std::size_t> order{0, 1, 2};
        std::size_t order_index = 0;
        do
        {
            const ThreeCoordinateFlags& flags = seeded.flags_by_order[order_index++];
            ++combinations;
            const qmomkit::CqmomPreparedCase prepared{three_coordinate_case(order, seeded.moments, qmomkit::CqmomDiagnosticLevel::basic)};
            const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared);
            QMOMKIT_VERIFY_CHECK(result.ok());
            verify_moment_changing_flags(result, flags);
            if (changes_a_moment(flags))
            {
                continue;
            }
            ++compared;
            const qmomkit::CqmomState state = prepared.initial_state();
            for (const std::array<int, 3>& moment : sixteen_moments)
            {
                const std::optional<double> stored = state.moment(qmomkit::MultiIndex{
                    static_cast<std::size_t>(moment[0]), static_cast<std::size_t>(moment[1]), static_cast<std::size_t>(moment[2])});
                QMOMKIT_VERIFY_CHECK(stored.has_value());
                QMOMKIT_VERIFY_NEAR(*stored, input_moment(seeded.moments, moment), tolerance * moment_scale(seeded.moments, moment));
            }
        } while (std::next_permutation(order.begin(), order.end()));
    }
    QMOMKIT_VERIFY_CHECK(2 * compared >= combinations);
}

// A hierarchy of classical coordinates with the given node counts, the first
// phase-space dimensions, before two or three chyqmom coordinates, in
// phase-space order.
qmomkit::PhaseSpaceHierarchy hierarchy_under_parents(const std::vector<std::size_t>& parent_node_counts, const std::size_t chyqmom_count)
{
    const std::size_t dimensions = parent_node_counts.size() + chyqmom_count;
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(dimensions)};
    std::vector<std::size_t> node_counts(dimensions, 2);
    std::vector<std::size_t> order(dimensions);
    for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
    {
        const bool parent = dimension < parent_node_counts.size();
        families.coordinates[dimension].family = parent ? qmomkit::QmomFamily::classical : qmomkit::QmomFamily::chyqmom;
        node_counts[dimension] = parent ? parent_node_counts[dimension] : 2;
        order[dimension] = dimension;
    }
    return {node_counts, order, families};
}

qmomkit::CqmomCase case_of_tensor(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<std::size_t>& extents,
                                  const std::vector<double>& values)
{
    qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments(qmomkit::RawMomentTensor{extents, values}, qmomkit::create_cqmom_moment_layout(hierarchy))};
    cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::detailed;
    return cqmom_case;
}

void verify_joint_gaussians_under_a_classical_coordinate_reproduce_the_moments()
{
    // The moments of the velocities conditioned on x are polynomials in x of
    // degree at most 4, which the conditional solve on the four nodes of x
    // gives exactly, and each node of x holds a conditional Gaussian, whose
    // moments CHyQMOM reproduces to total degree 5.
    for (const JointGaussianCase& gaussian : joint_gaussian_cases)
    {
        const std::size_t dimensions = 1 + gaussian.chyqmom_count;
        std::vector<std::size_t> extents(dimensions, 5);
        extents[0] = 8;
        std::vector<double> values(qmomkit::product_extents(extents), 0.0);
        for (const ParentMoment& moment : gaussian.inputs)
        {
            const qmomkit::MultiIndex index(moment.orders.begin(), moment.orders.begin() + static_cast<std::ptrdiff_t>(dimensions));
            values[qmomkit::flatten_multi_index(index, extents)] = moment.value;
        }
        const qmomkit::CqmomResult result =
            qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{case_of_tensor(hierarchy_under_parents({4}, gaussian.chyqmom_count), extents, values)});
        QMOMKIT_VERIFY_CHECK(result.ok());
        const qmomkit::CqmomQuadrature& quadrature = result.quadrature;
        for (const ParentMoment& moment : gaussian.reproduced)
        {
            double sum = 0.0;
            double scale = 1.0;
            for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
            {
                double contribution = quadrature.weights()[node];
                for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                {
                    contribution *= std::pow(quadrature.abscissas()[dimension][node], moment.orders[dimension]);
                }
                sum += contribution;
            }
            for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
            {
                scale *= std::pow(std::abs(gaussian.mean[dimension]) + gaussian.sigma[dimension], moment.orders[dimension]);
            }
            QMOMKIT_VERIFY_NEAR(sum, moment.value, tolerance * scale);
        }
    }
}

// Checks that the reconstruction of the clusters under their classical
// coordinates holds at each parent node the terminal points of the papers'
// form of its cluster, at the cluster's parent values, and that the records
// of that parent node report the papers' flags of the cluster.
void verify_clusters_match_the_papers_form(const ClusterCase& cluster_case)
{
    const std::size_t parents = cluster_case.parent_node_counts.size();
    const std::size_t dimensions = parents + cluster_case.chyqmom_count;
    std::vector<std::size_t> extents(dimensions, 5);
    for (std::size_t parent = 0; parent < parents; ++parent)
    {
        extents[parent] = 2 * cluster_case.parent_node_counts[parent];
    }
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    double total = 0.0;
    for (const ParentCluster& cluster : cluster_case.clusters)
    {
        for (std::size_t point = 0; point < cluster.weights.size(); ++point)
        {
            total += cluster.weights[point];
            for (std::size_t flat = 0; flat < values.size(); ++flat)
            {
                const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
                double contribution = cluster.weights[point];
                for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                {
                    const double abscissa = dimension < parents ? cluster.parent[dimension] : cluster.abscissas[dimension - parents][point];
                    contribution *= std::pow(abscissa, static_cast<int>(index[dimension]));
                }
                values[flat] += contribution;
            }
        }
    }
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{
        case_of_tensor(hierarchy_under_parents(cluster_case.parent_node_counts, cluster_case.chyqmom_count), extents, values)});
    QMOMKIT_VERIFY_CHECK(result.ok());
    const qmomkit::CqmomQuadrature& quadrature = result.quadrature;

    // The parent nodes are those of the clusters in order, the first parent's
    // index running slowest.
    std::vector<std::size_t> matched(cluster_case.clusters.size(), 0);
    for (std::size_t node = 0; node < quadrature.weights().size(); ++node)
    {
        const qmomkit::ConditioningPathView path = quadrature.terminal_paths()[node];
        std::size_t index = path.begin()[0];
        if (parents == 2)
        {
            index = (index * cluster_case.parent_node_counts[1]) + path.begin()[1];
        }
        QMOMKIT_VERIFY_CHECK(index < cluster_case.clusters.size());
        const ParentCluster& cluster = cluster_case.clusters[index];
        QMOMKIT_VERIFY_CHECK(matched[index] < cluster.points.size());
        const std::vector<double>& point = cluster.points[matched[index]++];
        QMOMKIT_VERIFY_NEAR(quadrature.weights()[node], point[cluster_case.chyqmom_count], tolerance * total);
        for (std::size_t parent = 0; parent < parents; ++parent)
        {
            QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[parent][node], cluster.parent[parent],
                                tolerance * std::max(1.0, std::abs(cluster.parent[parent])));
        }
        for (std::size_t coordinate = 0; coordinate < cluster_case.chyqmom_count; ++coordinate)
        {
            double weight = 0.0;
            double first = 0.0;
            double second = 0.0;
            for (std::size_t point_index = 0; point_index < cluster.weights.size(); ++point_index)
            {
                const double abscissa = cluster.abscissas[coordinate][point_index];
                weight += cluster.weights[point_index];
                first += cluster.weights[point_index] * abscissa;
                second += cluster.weights[point_index] * abscissa * abscissa;
            }
            const double sigma = std::sqrt((second / weight) - ((first / weight) * (first / weight)));
            QMOMKIT_VERIFY_NEAR(quadrature.abscissas()[parents + coordinate][node], point[coordinate], tolerance * sigma);
        }
    }
    for (std::size_t index = 0; index < cluster_case.clusters.size(); ++index)
    {
        const ParentCluster& cluster = cluster_case.clusters[index];
        QMOMKIT_VERIFY_CHECK(matched[index] == cluster.points.size());
        std::vector<std::size_t> parent_path{index};
        if (parents == 2)
        {
            parent_path = {index / cluster_case.parent_node_counts[1], index % cluster_case.parent_node_counts[1]};
        }
        const qmomkit::ConditioningPath path(parent_path);
        bool found = false;
        bool middle_limited = false;
        bool middle_projected = false;
        for (const qmomkit::CqmomDiagnostics& record : result.diagnostics)
        {
            const std::vector<std::size_t>& record_path = record.parent_path.node_indices_by_level();
            if (record.conditioning_level == parents && record.parent_path == path)
            {
                const ThreeCoordinateFlags& flags = cluster.flags;
                QMOMKIT_VERIFY_CHECK(record.chyqmom_limited == flags.second_limited && record.chyqmom_projected == flags.second_projected);
                QMOMKIT_VERIFY_CHECK(record.chyqmom_third_limited == flags.third_limited && record.chyqmom_third_projected == flags.third_projected);
                QMOMKIT_VERIFY_CHECK(record.chyqmom_correlation_limited == flags.correlation_limited);
                found = true;
            }
            else if (record.conditioning_level == parents + 1 && std::equal(parent_path.begin(), parent_path.end(), record_path.begin()))
            {
                middle_limited = middle_limited || record.chyqmom_limited;
                middle_projected = middle_projected || record.chyqmom_projected;
            }
        }
        QMOMKIT_VERIFY_CHECK(found);
        if (cluster_case.chyqmom_count == 3)
        {
            QMOMKIT_VERIFY_CHECK(middle_limited == cluster.flags.middle_limited && middle_projected == cluster.flags.middle_projected);
        }
    }
}

void verify_terminal_nodes_under_a_classical_coordinate_match_the_papers_form()
{
    for (const ClusterCase& cluster_case : cluster_cases)
    {
        if (cluster_case.parent_node_counts.size() == 1)
        {
            verify_clusters_match_the_papers_form(cluster_case);
        }
    }
}

void verify_terminal_nodes_under_two_classical_coordinates_match_the_papers_form()
{
    for (const ClusterCase& cluster_case : cluster_cases)
    {
        if (cluster_case.parent_node_counts.size() == 2)
        {
            verify_clusters_match_the_papers_form(cluster_case);
        }
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"correlated_gaussians_reproduce_the_central_moments", verify_correlated_gaussians_reproduce_the_central_moments},
            {"terminal_nodes_match_the_papers_form", verify_terminal_nodes_match_the_papers_form},
            {"states_store_the_ten_moments", verify_states_store_the_ten_moments},
            {"two_weighted_points_are_recovered", verify_two_weighted_points_are_recovered},
            {"order_inside_the_block_keeps_the_ten_moments", verify_order_inside_the_block_keeps_the_ten_moments},
            {"trivariate_gaussians_reproduce_the_central_moments", verify_trivariate_gaussians_reproduce_the_central_moments},
            {"terminal_nodes_of_three_coordinates_match_the_papers_form", verify_terminal_nodes_of_three_coordinates_match_the_papers_form},
            {"states_store_the_sixteen_moments", verify_states_store_the_sixteen_moments},
            {"order_inside_three_coordinates_keeps_the_sixteen_moments", verify_order_inside_three_coordinates_keeps_the_sixteen_moments},
            {"joint_gaussians_under_a_classical_coordinate_reproduce_the_moments",
             verify_joint_gaussians_under_a_classical_coordinate_reproduce_the_moments},
            {"terminal_nodes_under_a_classical_coordinate_match_the_papers_form",
             verify_terminal_nodes_under_a_classical_coordinate_match_the_papers_form},
            {"terminal_nodes_under_two_classical_coordinates_match_the_papers_form",
             verify_terminal_nodes_under_two_classical_coordinates_match_the_papers_form},
        });
}
