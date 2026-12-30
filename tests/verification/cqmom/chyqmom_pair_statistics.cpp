// The statistics of the first level of a 3D CHyQMOM block, composed with the
// middle level into the block's weighted points, against analytical moments
// of trivariate Gaussians and references computed from the paper's formulas
// at 50 digits.
//
// What is verified
//   That compute_chyqmom_pair_statistics and the overload of
//   compute_chyqmom_child_statistics for statistics give the statistics and
//   weighted points of 3D CHyQMOM (Patel, Desjardins & Fox 2019, section 4.1
//   and Appendix A). Each case composes the block's weighted points from
//   compute_three_node_hyqmom of the u moments, the pair statistics of v and
//   w, three_node_hyqmom_from_statistics of the statistics of v at each node
//   of u, the middle level from the overload for statistics, and
//   three_node_hyqmom_from_statistics of each child of the middle level. The
//   middle level takes the covariance rho (C_{2,0|a} C_{0,2|a})^(1/2) and the
//   determinant C_{2,0|a} C_{0,2|a} (1 - rho) (1 + rho) for the conditional
//   correlation rho, and treats v and w as perfectly correlated where
//   |rho| = 1:
//   - trivariate_gaussians_are_exact: for four trivariate Gaussians, the
//     statistics of v and w at the nodes of u have the linear conditional
//     means, the conditional variances sigma^2 (1 - rho^2), the skewness 0 and
//     the flatness 3, the conditional correlation is the partial correlation
//     of v and w, and the composed points reproduce every central moment of
//     total degree at most 5;
//   - points_match_the_papers_form: for seven sets of weighted points, which
//     take no branch, the limiter of v, the limiter of w, the limiter of the
//     middle level, the projection of v, the projection of the middle level and
//     a conditional correlation beyond one, the flags, the correlation and the
//     composed points equal those of the paper's form;
//   - seeded_inputs_reproduce_the_sixteen_moments: for 200 seeded mixtures of
//     two trivariate Gaussians, the composed points reproduce the sixteen
//     moments of eq. 26, except those that a branch changes: a projection of
//     v changes M_{0,3,0} and M_{0,4,0}, a projection of w or of the middle
//     level M_{0,0,3} and M_{0,0,4}, and a correlation set to +1 or -1
//     M_{0,1,1}, M_{0,0,3} and M_{0,0,4}. At least half of the inputs take no
//     branch, and every limiter and projection acts on at least one input, so
//     the case cannot pass vacuously. On at least one input that takes no
//     branch, the implemented flatness of the middle level differs by more
//     than 0.1 from the flatness of 2019 eq. A.29 as printed, so a return to
//     the misprint would fail this case;
//   - degenerate_inputs_take_their_branch: six exactly degenerate shapes of
//     weighted points, a constant u, a constant v, a constant w, points on a
//     line, points on a plane w = c_0 + c_1 u + c_2 v with c_1 nonzero and
//     points on a plane w = c_0 + c_2 v, at offsets from 0 to 1000 standard
//     deviations, in units from 1e-6 to 1e6 and with M_{0,0,0} from 1e-20 to
//     1e20, and 100 random planes w = c_0 + c_2 v, each at one of these
//     offsets, units and M_{0,0,0}, half of them with the offset on v alone
//     and w of mean zero, give finite points and the degenerate statistics,
//     and without offset the sixteen moments that their branches keep. A
//     plane w = c_0 + c_2 v makes the two conditional variances
//     proportional, so that the quotient of eq. 30 is +1 or -1 up to rounding,
//     and the correlation must be +1 or -1 exactly without
//     correlation_limited. A plane w = c_0 + c_2 v disturbed so that the
//     quotient lies 1e-8 below one in magnitude must keep the quotient as its
//     correlation;
//   - order_inside_the_block_keeps_the_sixteen_moments: for the seeded inputs
//     in each of the six conditioning orders, the composed points reproduce
//     the sixteen moments where no projection acts and the correlation is not
//     set to +1 or -1, which holds for at least half of the combinations;
//   - middle_level_does_not_depend_on_the_node_of_u: for the seeded inputs
//     whose conditional variances at the nodes of u are positive, the middle
//     level has the same scaled variances, skewness and flatness at every node
//     of u, as 2019 Appendix A.2 states for three nodes.
//
// How the reference is constructed
//   The script chyqmom_pair_statistics.py, beside this file, generated
//   chyqmom_pair_statistics.inc. Every input moment is computed in exact
//   rational arithmetic and rounded to double once. The Gaussian moments
//   follow from Isserlis' theorem. The paper's form is evaluated at 50 digits
//   with mpmath: the rules from the closed form of Fox, Laurent & Vie (2018,
//   eqs. 16 and 19), the statistics of 2019 eqs. 28 to 32 and A.24 to A.31,
//   with the flatness of A.29 corrected as that of 2018 eq. 47, and the
//   projection of 2018 section 4.3.2. It departs from the paper as the
//   implementation does: a correlation of magnitude one gives the middle
//   level the children on the line of its conditional mean, where A.28 and
//   A.29 would divide by zero, and a zero conditional variance at a node of u
//   gives the degenerate cases of 2D CHyQMOM instead of three coincident
//   nodes. The script asserts that every decision of the seven sets of
//   weighted points lies at least 1e-3 from its threshold, so that rounding
//   cannot take another branch. The seeded mixtures have binary means,
//   Cholesky factors and weights. The correlation of the disturbed plane is
//   the quotient of eq. 30 in the paper's form, and the script asserts that
//   it lies 1e-8 below one in magnitude to within 1e-11.
//
// Error metric and pass criteria
//   Positions relative to the standard deviation of their coordinate,
//   weights relative to M_{0,0,0}, means and variances relative to the
//   standard deviation and variance of their coordinate, skewness and
//   flatness relative to 1 + |reference|, a central moment C_{i,j,k} relative
//   to sigma_u^i sigma_v^j sigma_w^k, and a raw moment M_{i,j,k} relative to
//   M_{0,0,0} (|mean_u| + sigma_u)^i (|mean_v| + sigma_v)^j
//   (|mean_w| + sigma_w)^k, and the correlation absolutely, each with the
//   tolerance 1e-12 of the two-dimensional CHyQMOM cases of README.md. The
//   skewness and flatness of the middle level at different nodes of u are
//   compared to 1e-11, since their rounding grows where v and w are strongly
//   correlated given u, and random weighted points spread them by up to
//   6.3e-13. The largest errors observed are 1.6e-14 for the Gaussians,
//   2.4e-15 for the paper's form, 5.6e-15 for the sixteen moments of the
//   seeded inputs, 1.2e-14 for the degenerate inputs, 5.6e-16 for the
//   correlation of the disturbed plane, 7.9e-15 for the six orders, and
//   9.4e-16 for the middle level across the nodes of u.
//
// Reproduce
//   ctest -R "^verification_cqmom_chyqmom_pair_statistics_"
//   The references: python3 chyqmom_pair_statistics.py, with mpmath, writes
//   chyqmom_pair_statistics.inc.
//
// Build modes
//   Both. QMOMKIT_VERIFY_CHECK and QMOMKIT_VERIFY_NEAR report and exit rather
//   than relying on assert(), so NDEBUG does not weaken this study.

#include "../verification_helpers.hpp"
#include "internal/recursive_quadrature.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace
{

constexpr double tolerance = 1.0e-12;
constexpr double middle_statistics_tolerance = 1.0e-11;

// The sixteen moments that a 3D block reads: M_{0,0,0}, ..., M_{4,0,0} of u,
// M_{0,0,0}, ..., M_{0,4,0} of v and M_{0,0,0}, ..., M_{0,0,4} of w, and the
// cross moments M_{1,1,0}, M_{1,0,1} and M_{0,1,1}.
struct BlockMoments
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

struct GaussianCase
{
    std::array<double, 3> mean{};
    std::array<double, 3> sigma{};
    double rho_uv = 0.0;
    double rho_uw = 0.0;
    double rho_vw = 0.0;
    BlockMoments moments;
    // The central moments C_{i,j,k} of total degree at most 5.
    std::vector<OrderedMoment> central;
};

// The flags of a block: the limiter and the projection of v and of w at the
// first level, a correlation set to +1 or -1, and the limiter and the
// projection of the middle level at any node of u.
struct BlockFlags
{
    bool second_limited = false;
    bool second_projected = false;
    bool third_limited = false;
    bool third_projected = false;
    bool correlation_limited = false;
    bool middle_limited = false;
    bool middle_projected = false;
};

struct PapersCase
{
    const char* name = "";
    BlockMoments moments;
    BlockFlags flags;
    double correlation = 0.0;
    // The weighted points as u, v, w and the weight, in the order of
    // compose_block.
    std::vector<std::array<double, 4>> points;
};

struct SeededCase
{
    BlockMoments moments;
    // The flatness of the middle level from 2019 eq. A.29 as printed, NaN for
    // inputs that take a branch.
    double printed_flatness = 0.0;
};

enum class DegenerateShape
{
    u_constant,
    v_constant,
    w_constant,
    points_on_a_line,
    points_on_a_plane,
    points_on_a_plane_of_v
};

struct DegenerateCase
{
    DegenerateShape shape = DegenerateShape::u_constant;
    bool without_offset = false;
    BlockMoments moments;
};

#include "chyqmom_pair_statistics.inc"

using Points = std::vector<std::array<double, 4>>;

struct Block
{
    qmomkit::internal::ThreeNodeHyqmom first_level;
    qmomkit::internal::ChyqmomPairStatistics pair;
    // The middle level at each node of u.
    std::vector<qmomkit::internal::ChyqmomChildStatistics> middle;
    BlockFlags flags;
    Points points;
};

// The block's weighted points are composed from the rule of u, the pair
// statistics, the rule of v at each node of u, the middle level and the rule
// of each child of w. Each point has the weight of a node of u times the
// weights of its nodes of v and w.
Block compose_block(const BlockMoments& moments)
{
    Block block;
    block.first_level = qmomkit::internal::compute_three_node_hyqmom(qmomkit::MomentSet(moments.first), {});
    QMOMKIT_VERIFY_CHECK(block.first_level.quadrature.ok());
    block.pair =
        qmomkit::internal::compute_chyqmom_pair_statistics(block.first_level, qmomkit::MomentSet(moments.second), qmomkit::MomentSet(moments.third),
                                                           moments.second_cross, moments.third_cross, moments.pair_cross, {});
    QMOMKIT_VERIFY_CHECK(block.pair.second.status == qmomkit::QuadratureStatus::success);
    QMOMKIT_VERIFY_CHECK(block.pair.third.status == qmomkit::QuadratureStatus::success);
    const double rho = block.pair.correlation;
    const qmomkit::Quadrature1D& rule = block.first_level.quadrature;
    for (std::size_t node = 0; node < rule.weights.size(); ++node)
    {
        const qmomkit::internal::ThreeNodeStatistics& v_given_u = block.pair.second.children[node];
        const qmomkit::internal::ThreeNodeStatistics& w_given_u = block.pair.third.children[node];
        const qmomkit::Quadrature1D v_rule = qmomkit::internal::three_node_hyqmom_from_statistics(v_given_u, block.pair.second.on_boundary);
        QMOMKIT_VERIFY_CHECK(v_rule.ok());
        const double variance_product = v_given_u.variance * w_given_u.variance;
        block.middle.push_back(qmomkit::internal::compute_chyqmom_child_statistics(
            qmomkit::internal::ThreeNodeHyqmom{v_rule, v_given_u}, 1.0, w_given_u, block.pair.third.on_boundary, rho * std::sqrt(variance_product),
            variance_product * (1.0 - rho) * (1.0 + rho), std::abs(rho) == 1.0));
        const qmomkit::internal::ChyqmomChildStatistics& middle = block.middle.back();
        block.flags.middle_limited = block.flags.middle_limited || middle.limited;
        block.flags.middle_projected = block.flags.middle_projected || middle.projected;
        for (std::size_t v_node = 0; v_node < v_rule.weights.size(); ++v_node)
        {
            const qmomkit::Quadrature1D w_rule = qmomkit::internal::three_node_hyqmom_from_statistics(middle.children[v_node], middle.on_boundary);
            QMOMKIT_VERIFY_CHECK(w_rule.ok());
            for (std::size_t w_node = 0; w_node < w_rule.weights.size(); ++w_node)
            {
                block.points.push_back({rule.abscissas[node], v_rule.abscissas[v_node], w_rule.abscissas[w_node],
                                        rule.weights[node] * v_rule.weights[v_node] * w_rule.weights[w_node]});
            }
        }
    }
    block.flags.second_limited = block.pair.second.limited;
    block.flags.second_projected = block.pair.second.projected;
    block.flags.third_limited = block.pair.third.limited;
    block.flags.third_projected = block.pair.third.projected;
    block.flags.correlation_limited = block.pair.correlation_limited;
    return block;
}

bool any_branch(const BlockFlags& flags)
{
    return flags.second_limited || flags.second_projected || flags.third_limited || flags.third_projected || flags.correlation_limited ||
           flags.middle_limited || flags.middle_projected;
}

double raw_moment(const Points& points, const std::array<int, 3>& order)
{
    double sum = 0.0;
    for (const std::array<double, 4>& point : points)
    {
        sum += point[3] * std::pow(point[0], order[0]) * std::pow(point[1], order[1]) * std::pow(point[2], order[2]);
    }
    return sum;
}

double central_moment(const Points& points, const std::array<int, 3>& order)
{
    const double total = raw_moment(points, {0, 0, 0});
    const std::array<double, 3> mean{raw_moment(points, {1, 0, 0}) / total, raw_moment(points, {0, 1, 0}) / total,
                                     raw_moment(points, {0, 0, 1}) / total};
    double sum = 0.0;
    for (const std::array<double, 4>& point : points)
    {
        sum += point[3] * std::pow(point[0] - mean[0], order[0]) * std::pow(point[1] - mean[1], order[1]) * std::pow(point[2] - mean[2], order[2]);
    }
    return sum / total;
}

// The sixteen moments of 2019 eq. 26 as orders (i, j, k).
const std::vector<std::array<int, 3>> sixteen_moments{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}, {4, 0, 0}, {0, 1, 0}, {0, 2, 0}, {0, 3, 0},
                                                      {0, 4, 0}, {0, 0, 1}, {0, 0, 2}, {0, 0, 3}, {0, 0, 4}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}};

double input_moment(const BlockMoments& moments, const std::array<int, 3>& order)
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

// The mean and standard deviation of each coordinate from the input moments.
std::array<std::array<double, 2>, 3> coordinate_statistics(const BlockMoments& moments)
{
    std::array<std::array<double, 2>, 3> statistics{};
    const std::array<const std::vector<double>*, 3> marginals{&moments.first, &moments.second, &moments.third};
    for (std::size_t d = 0; d < 3; ++d)
    {
        const double mean = (*marginals[d])[1] / (*marginals[d])[0];
        // The variance of a constant coordinate can come out slightly negative
        // from the rounding of its moments.
        statistics[d] = {mean, std::sqrt(std::max(0.0, ((*marginals[d])[2] / (*marginals[d])[0]) - (mean * mean)))};
    }
    return statistics;
}

double moment_scale(const BlockMoments& moments, const std::array<int, 3>& order)
{
    const std::array<std::array<double, 2>, 3> statistics = coordinate_statistics(moments);
    double scale = moments.first[0];
    for (std::size_t d = 0; d < 3; ++d)
    {
        scale *= std::pow(std::abs(statistics[d][0]) + statistics[d][1], order[d]);
    }
    return scale;
}

// Whether the branches that a block took keep an input moment: a projection of
// v changes M_{0,3,0} and M_{0,4,0}, a projection of w or of the middle level
// M_{0,0,3} and M_{0,0,4}, and a correlation set to +1 or -1 M_{0,1,1},
// M_{0,0,3} and M_{0,0,4}. The limiters change no moment.
bool kept(const BlockFlags& flags, const std::array<int, 3>& order)
{
    const bool higher_of_v = order[0] == 0 && order[2] == 0 && order[1] >= 3;
    const bool higher_of_w = order[0] == 0 && order[1] == 0 && order[2] >= 3;
    const bool cross_of_v_and_w = order == std::array<int, 3>{0, 1, 1};
    return !(flags.second_projected && higher_of_v) &&
           !((flags.third_projected || flags.middle_projected || flags.correlation_limited) && higher_of_w) &&
           !(flags.correlation_limited && cross_of_v_and_w);
}

void verify_kept_moments(const Block& block, const BlockMoments& moments)
{
    for (const std::array<int, 3>& order : sixteen_moments)
    {
        if (kept(block.flags, order))
        {
            QMOMKIT_VERIFY_NEAR(raw_moment(block.points, order), input_moment(moments, order), tolerance * moment_scale(moments, order));
        }
    }
}

void verify_trivariate_gaussians_are_exact()
{
    for (const GaussianCase& gaussian : gaussian_cases)
    {
        const Block block = compose_block(gaussian.moments);
        QMOMKIT_VERIFY_CHECK(block.first_level.quadrature.weights.size() == 3 && !any_branch(block.flags));
        const std::array<double, 2> rho{gaussian.rho_uv, gaussian.rho_uw};
        const std::array<const qmomkit::internal::ChyqmomChildStatistics*, 2> children{&block.pair.second, &block.pair.third};
        for (std::size_t pair = 0; pair < 2; ++pair)
        {
            const double sigma = gaussian.sigma[pair + 1];
            for (std::size_t node = 0; node < 3; ++node)
            {
                const qmomkit::internal::ThreeNodeStatistics& child = children[pair]->children[node];
                const double mean = gaussian.mean[pair + 1] +
                                    (rho[pair] * sigma / gaussian.sigma[0] * (block.first_level.quadrature.abscissas[node] - gaussian.mean[0]));
                QMOMKIT_VERIFY_NEAR(child.mean, mean, tolerance * sigma);
                QMOMKIT_VERIFY_NEAR(child.variance, sigma * sigma * (1.0 - (rho[pair] * rho[pair])), tolerance * sigma * sigma);
                QMOMKIT_VERIFY_NEAR(child.skewness, 0.0, tolerance);
                QMOMKIT_VERIFY_NEAR(child.flatness, 3.0, tolerance * 4.0);
            }
        }
        const double partial = (gaussian.rho_vw - (gaussian.rho_uv * gaussian.rho_uw)) /
                               std::sqrt((1.0 - (gaussian.rho_uv * gaussian.rho_uv)) * (1.0 - (gaussian.rho_uw * gaussian.rho_uw)));
        QMOMKIT_VERIFY_NEAR(block.pair.correlation, partial, tolerance);
        for (const OrderedMoment& moment : gaussian.central)
        {
            QMOMKIT_VERIFY_NEAR(central_moment(block.points, {moment.u, moment.v, moment.w}), moment.value,
                                tolerance * std::pow(gaussian.sigma[0], moment.u) * std::pow(gaussian.sigma[1], moment.v) *
                                    std::pow(gaussian.sigma[2], moment.w));
        }
    }
}

void verify_points_match_the_papers_form()
{
    for (const PapersCase& papers : papers_cases)
    {
        const Block block = compose_block(papers.moments);
        const BlockFlags& flags = block.flags;
        QMOMKIT_VERIFY_CHECK(flags.second_limited == papers.flags.second_limited && flags.second_projected == papers.flags.second_projected);
        QMOMKIT_VERIFY_CHECK(flags.third_limited == papers.flags.third_limited && flags.third_projected == papers.flags.third_projected);
        QMOMKIT_VERIFY_CHECK(flags.correlation_limited == papers.flags.correlation_limited);
        QMOMKIT_VERIFY_CHECK(flags.middle_limited == papers.flags.middle_limited && flags.middle_projected == papers.flags.middle_projected);
        QMOMKIT_VERIFY_NEAR(block.pair.correlation, papers.correlation, tolerance);
        QMOMKIT_VERIFY_CHECK(block.points.size() == papers.points.size());
        const std::array<std::array<double, 2>, 3> statistics = coordinate_statistics(papers.moments);
        for (std::size_t point = 0; point < papers.points.size(); ++point)
        {
            for (std::size_t d = 0; d < 3; ++d)
            {
                QMOMKIT_VERIFY_NEAR(block.points[point][d], papers.points[point][d], tolerance * statistics[d][1]);
            }
            QMOMKIT_VERIFY_NEAR(block.points[point][3], papers.points[point][3], tolerance * papers.moments.first[0]);
        }
    }
}

void verify_seeded_inputs_reproduce_the_sixteen_moments()
{
    std::size_t no_branch = 0;
    std::size_t first_level_limited = 0;
    std::size_t first_level_projected = 0;
    std::size_t middle_limited = 0;
    std::size_t middle_projected = 0;
    bool printed_flatness_differs = false;
    for (const SeededCase& seeded : seeded_cases)
    {
        const Block block = compose_block(seeded.moments);
        const BlockFlags& flags = block.flags;
        no_branch += any_branch(flags) ? 0 : 1;
        first_level_limited += (flags.second_limited || flags.third_limited) ? 1 : 0;
        first_level_projected += (flags.second_projected || flags.third_projected) ? 1 : 0;
        middle_limited += flags.middle_limited ? 1 : 0;
        middle_projected += flags.middle_projected ? 1 : 0;
        verify_kept_moments(block, seeded.moments);
        if (std::isfinite(seeded.printed_flatness) && !any_branch(flags))
        {
            const double flatness = block.middle.front().children.front().flatness;
            printed_flatness_differs = printed_flatness_differs || std::abs(flatness - seeded.printed_flatness) > 0.1;
        }
    }
    QMOMKIT_VERIFY_CHECK(2 * no_branch >= seeded_cases.size());
    QMOMKIT_VERIFY_CHECK(first_level_limited > 0 && first_level_projected > 0 && middle_limited > 0 && middle_projected > 0);
    QMOMKIT_VERIFY_CHECK(printed_flatness_differs);
}

void verify_degenerate_inputs_take_their_branch()
{
    const auto zero_variance = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance == 0.0; };
    const auto positive_variance = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance > 0.0; };
    for (const DegenerateCase& degenerate : degenerate_cases)
    {
        const Block block = compose_block(degenerate.moments);
        for (const std::array<double, 4>& point : block.points)
        {
            QMOMKIT_VERIFY_CHECK(std::all_of(point.begin(), point.end(), [](const double value) { return std::isfinite(value); }));
        }
        const std::vector<qmomkit::internal::ThreeNodeStatistics>& second = block.pair.second.children;
        const std::vector<qmomkit::internal::ThreeNodeStatistics>& third = block.pair.third.children;
        const bool uncorrelated = block.pair.correlation == 0.0 && !block.pair.correlation_limited;
        switch (degenerate.shape)
        {
        case DegenerateShape::u_constant:
            QMOMKIT_VERIFY_CHECK(block.first_level.quadrature.weights.size() == 1 && std::all_of(second.begin(), second.end(), positive_variance) &&
                                 std::all_of(third.begin(), third.end(), positive_variance) && !block.pair.correlation_limited);
            break;
        case DegenerateShape::v_constant:
            QMOMKIT_VERIFY_CHECK(std::all_of(second.begin(), second.end(), zero_variance) && uncorrelated);
            break;
        case DegenerateShape::w_constant:
            QMOMKIT_VERIFY_CHECK(std::all_of(third.begin(), third.end(), zero_variance) && uncorrelated);
            break;
        case DegenerateShape::points_on_a_line:
            QMOMKIT_VERIFY_CHECK(std::all_of(second.begin(), second.end(), zero_variance) && std::all_of(third.begin(), third.end(), zero_variance) &&
                                 uncorrelated);
            break;
        case DegenerateShape::points_on_a_plane:
        case DegenerateShape::points_on_a_plane_of_v:
            // A plane with c_1 nonzero gives a quotient of Patel, Desjardins &
            // Fox (2019, eq. 30) beyond one, and a plane with c_1 = 0 one
            // within the rounding bound of one.
            QMOMKIT_VERIFY_CHECK(std::abs(block.pair.correlation) == 1.0 &&
                                 block.pair.correlation_limited == (degenerate.shape == DegenerateShape::points_on_a_plane));
            for (const qmomkit::internal::ChyqmomChildStatistics& middle : block.middle)
            {
                QMOMKIT_VERIFY_CHECK(std::all_of(middle.children.begin(), middle.children.end(), zero_variance));
            }
            break;
        }
        if (degenerate.without_offset)
        {
            verify_kept_moments(block, degenerate.moments);
        }
    }

    // A plane w = c_0 + c_2 v disturbed so that the quotient of Patel,
    // Desjardins & Fox (2019, eq. 30) lies 1e-8 below one in magnitude keeps
    // its quotient as the correlation.
    const Block near = compose_block(near_plane);
    QMOMKIT_VERIFY_CHECK(!near.pair.correlation_limited);
    QMOMKIT_VERIFY_NEAR(near.pair.correlation, near_plane_correlation, tolerance);
    verify_kept_moments(near, near_plane);
}

// The moments of the block in another conditioning order, in which
// coordinate d is coordinate order[d] of the input.
BlockMoments reordered(const BlockMoments& moments, const std::array<std::size_t, 3>& order)
{
    const std::array<const std::vector<double>*, 3> marginals{&moments.first, &moments.second, &moments.third};
    const auto cross = [&moments](const std::size_t a, const std::size_t b)
    {
        const std::size_t sum = a + b;
        return sum == 1 ? moments.second_cross : (sum == 2 ? moments.third_cross : moments.pair_cross);
    };
    return {*marginals[order[0]],      *marginals[order[1]],      *marginals[order[2]],
            cross(order[0], order[1]), cross(order[0], order[2]), cross(order[1], order[2])};
}

void verify_order_inside_the_block_keeps_the_sixteen_moments()
{
    std::size_t combinations = 0;
    std::size_t compared = 0;
    for (const SeededCase& seeded : seeded_cases)
    {
        std::array<std::size_t, 3> order{0, 1, 2};
        do
        {
            ++combinations;
            const Block block = compose_block(reordered(seeded.moments, order));
            const BlockFlags& flags = block.flags;
            if (flags.second_projected || flags.third_projected || flags.middle_projected || flags.correlation_limited)
            {
                continue;
            }
            ++compared;
            for (const std::array<int, 3>& moment : sixteen_moments)
            {
                const std::array<int, 3> reordered_moment{moment[order[0]], moment[order[1]], moment[order[2]]};
                QMOMKIT_VERIFY_NEAR(raw_moment(block.points, reordered_moment), input_moment(seeded.moments, moment),
                                    tolerance * moment_scale(seeded.moments, moment));
            }
        } while (std::next_permutation(order.begin(), order.end()));
    }
    QMOMKIT_VERIFY_CHECK(2 * compared >= combinations);
}

void verify_middle_level_does_not_depend_on_the_node_of_u()
{
    std::size_t compared = 0;
    for (const SeededCase& seeded : seeded_cases)
    {
        const Block block = compose_block(seeded.moments);
        const std::vector<qmomkit::internal::ThreeNodeStatistics>& second = block.pair.second.children;
        const std::vector<qmomkit::internal::ThreeNodeStatistics>& third = block.pair.third.children;
        const auto positive = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance > 0.0; };
        if (block.first_level.quadrature.weights.size() != 3 || !std::all_of(second.begin(), second.end(), positive) ||
            !std::all_of(third.begin(), third.end(), positive))
        {
            continue;
        }
        ++compared;
        const qmomkit::internal::ChyqmomChildStatistics& reference = block.middle.front();
        for (std::size_t node = 1; node < 3; ++node)
        {
            const qmomkit::internal::ChyqmomChildStatistics& middle = block.middle[node];
            QMOMKIT_VERIFY_CHECK(middle.children.size() == reference.children.size());
            QMOMKIT_VERIFY_CHECK(middle.limited == reference.limited && middle.projected == reference.projected);
            for (std::size_t child = 0; child < reference.children.size(); ++child)
            {
                const qmomkit::internal::ThreeNodeStatistics& statistics = middle.children[child];
                const qmomkit::internal::ThreeNodeStatistics& expected = reference.children[child];
                QMOMKIT_VERIFY_NEAR(statistics.variance / third[node].variance, expected.variance / third.front().variance, tolerance);
                QMOMKIT_VERIFY_NEAR(statistics.skewness, expected.skewness, middle_statistics_tolerance * (1.0 + std::abs(expected.skewness)));
                QMOMKIT_VERIFY_NEAR(statistics.flatness, expected.flatness, middle_statistics_tolerance * (1.0 + std::abs(expected.flatness)));
            }
        }
    }
    QMOMKIT_VERIFY_CHECK(2 * compared >= seeded_cases.size());
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"trivariate_gaussians_are_exact", verify_trivariate_gaussians_are_exact},
            {"points_match_the_papers_form", verify_points_match_the_papers_form},
            {"seeded_inputs_reproduce_the_sixteen_moments", verify_seeded_inputs_reproduce_the_sixteen_moments},
            {"degenerate_inputs_take_their_branch", verify_degenerate_inputs_take_their_branch},
            {"order_inside_the_block_keeps_the_sixteen_moments", verify_order_inside_the_block_keeps_the_sixteen_moments},
            {"middle_level_does_not_depend_on_the_node_of_u", verify_middle_level_does_not_depend_on_the_node_of_u},
        });
}
