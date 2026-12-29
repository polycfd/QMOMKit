// The child statistics of a 2D CHyQMOM block, against analytical moments of
// correlated Gaussians and references computed from the papers' formulas at
// 50 digits.
//
// What is verified
//   That compute_chyqmom_child_statistics gives, for each node of the
//   three-node rule of the first coordinate u, the conditional statistics of
//   the second coordinate v of 2D CHyQMOM (Fox, Laurent & Vie 2018, section
//   4.3; Patel, Desjardins & Fox 2019, section 3.1). Each case composes the
//   block's weighted points from compute_three_node_hyqmom of the u moments,
//   the child statistics, and three_node_hyqmom_from_statistics of each child:
//   - correlated_gaussians_are_exact: for four correlated Gaussians, the
//     children have the conditional mean of v, linear in u, the conditional
//     variance sigma_v^2 (1 - rho^2), the skewness 0 and the flatness 3, and
//     the composed points reproduce every central moment of degree at most 5;
//   - children_match_the_papers_form: for four sets of weighted points that
//     take neither the limiter nor the projection, the limiter only, the
//     projection only and both, the children and the flags equal those of the
//     papers' form;
//   - seeded_inputs_reproduce_the_ten_moments: for 200 seeded mixtures of two
//     Gaussians, the composed points reproduce the ten moments of the minimal
//     set where the projection does not act, and all but M_{0,3} and M_{0,4}
//     where it does. At least half of the inputs take neither branch, and each
//     branch is taken at least once, so the case cannot pass vacuously. On at
//     least one input whose moments are reproduced, the implemented flatness
//     differs by more than 0.1 from the flatness of 2018 eq. 47 as printed,
//     so a return to the misprint would fail this case;
//   - degenerate_inputs_take_their_branch: five exactly degenerate shapes of
//     weighted points, a constant u, a constant v, two values of u, crossing
//     jets and points on a line, at offsets from 0 to 1000 standard
//     deviations, in units from 1e-6 to 1e6 and with M_{0,0} from 1e-20 to
//     1e20, give the degenerate children, which the number of first-level
//     nodes, the number of children and their zero variances show. A
//     near-perfect correlation, 1 - rho^2 = 1e-8, is resolved as such, and so
//     is 1 - rho^2 = 1e-4 with u and v moved by 1000;
//   - order_inside_the_block_keeps_the_ten_moments: for the seeded inputs
//     with u and v exchanged, both orders reproduce the ten moments where
//     neither projects, and the cross moments M_{2,1}, M_{1,2}, M_{2,2},
//     M_{3,1} and M_{1,3} of the two orders differ, as 2018 section 4.4
//     states for the order of the coordinates.
//
// How the reference is constructed
//   The script chyqmom_child_statistics.py, beside this file, generated
//   chyqmom_child_statistics.inc. Every input moment is computed in exact
//   rational arithmetic and rounded to double once. The Gaussian moments
//   follow from Isserlis' theorem. The papers' form is evaluated at 50 digits
//   with mpmath: the first level from the closed form of 2018 eqs. 16 and 19,
//   the conditional means of 2018 eq. 39, the conditional variances with the
//   limiter, skewness and flatness of 2019 eqs. 29, 31 and 32 in two
//   dimensions, and the projection of 2018 section 4.3.2. The seeded mixtures
//   have binary means, Cholesky factors and weights. The script also asserts,
//   for 2000 random clouds over the same offsets, units and M_{0,0}, that the
//   rounding of the covariance determinant, evaluated from the means and
//   variances of Wheeler's recurrence, stays within the bound that decides a
//   perfect correlation. The largest ratio is 0.009.
//
// Error metric and pass criteria
//   Means relative to the standard deviation of v, variances relative to its
//   variance, skewness and flatness relative to 1 + |reference|, a central
//   moment C_{i,j} relative to sigma_u^i sigma_v^j, and a raw moment M_{i,j}
//   relative to M_{0,0} (|mean_u| + sigma_u)^i (|mean_v| + sigma_v)^j, each
//   with the tolerance 1e-12 of the two-dimensional cases of README.md. The
//   inputs lie within a few standard deviations of the origin, and the
//   largest errors observed are 4.0e-15 for the Gaussians, 1.7e-15 for the
//   papers' form and 4.5e-15 for the ten moments.
//
// Reproduce
//   ctest -R "^verification_cqmom_chyqmom_child_statistics_"
//   The references: python3 chyqmom_child_statistics.py, with mpmath, writes
//   chyqmom_child_statistics.inc.
//
// Build modes
//   Both. QMOMKIT_VERIFY_CHECK and QMOMKIT_VERIFY_NEAR report and exit rather
//   than relying on assert(), so NDEBUG does not weaken this study.

#include "../verification_helpers.hpp"
#include "internal/recursive_quadrature.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace
{

constexpr double tolerance = 1.0e-12;

// The moments that the child statistics read: M_{0,0}, ..., M_{4,0} of u,
// M_{0,0}, ..., M_{0,4} of v and M_{1,1}.
struct BlockMoments
{
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
};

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

struct PapersCase
{
    const char* name = "";
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
    bool limited = false;
    bool projected = false;
    // Mean, variance, skewness and flatness of each child.
    std::vector<std::vector<double>> children;
};

struct SeededCase
{
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
    // The flatness of 2018 eq. 47 as printed, NaN for inputs that take the
    // limiter or the projection.
    double printed_flatness = 0.0;
};

enum class DegenerateShape
{
    u_constant,
    v_constant,
    two_u_values,
    crossing_jets,
    points_on_a_line
};

struct DegenerateCase
{
    DegenerateShape shape = DegenerateShape::u_constant;
    std::vector<double> first;
    std::vector<double> second;
    double cross = 0.0;
};

#include "chyqmom_child_statistics.inc"

struct WeightedPoints
{
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
};

struct Block
{
    qmomkit::internal::ThreeNodeHyqmom first_level;
    qmomkit::internal::ChyqmomChildStatistics children;
    WeightedPoints points;
};

// The block's weighted points are composed from the first level of the u
// moments, the child statistics and the rule of each child. Each point has
// the weight of a node of the first level times the weight of a node of its
// child.
Block compose_block(const std::vector<double>& first, const std::vector<double>& second, const double cross)
{
    Block block{qmomkit::internal::compute_three_node_hyqmom(qmomkit::MomentSet(first), {}), {}, {}};
    QMOMKIT_VERIFY_CHECK(block.first_level.quadrature.ok());
    block.children = qmomkit::internal::compute_chyqmom_child_statistics(block.first_level, qmomkit::MomentSet(second), cross, {});
    QMOMKIT_VERIFY_CHECK(block.children.status == qmomkit::QuadratureStatus::success);
    QMOMKIT_VERIFY_CHECK(block.children.children.size() == block.first_level.quadrature.weights.size());
    for (std::size_t node = 0; node < block.children.children.size(); ++node)
    {
        const qmomkit::Quadrature1D rule =
            qmomkit::internal::three_node_hyqmom_from_statistics(block.children.children[node], block.children.on_boundary);
        QMOMKIT_VERIFY_CHECK(rule.ok());
        for (std::size_t child = 0; child < rule.weights.size(); ++child)
        {
            block.points.weights.push_back(block.first_level.quadrature.weights[node] * rule.weights[child]);
            block.points.u.push_back(block.first_level.quadrature.abscissas[node]);
            block.points.v.push_back(rule.abscissas[child]);
        }
    }
    return block;
}

double raw_moment(const WeightedPoints& points, const int order_u, const int order_v)
{
    double sum = 0.0;
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        sum += points.weights[i] * std::pow(points.u[i], order_u) * std::pow(points.v[i], order_v);
    }
    return sum;
}

double central_moment(const WeightedPoints& points, const int order_u, const int order_v)
{
    const double total = raw_moment(points, 0, 0);
    const double mean_u = raw_moment(points, 1, 0) / total;
    const double mean_v = raw_moment(points, 0, 1) / total;
    double sum = 0.0;
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        sum += points.weights[i] * std::pow(points.u[i] - mean_u, order_u) * std::pow(points.v[i] - mean_v, order_v);
    }
    return sum / total;
}

// The ten moments of the minimal set (Fox, Laurent & Vie 2018, eq. 35) as
// orders (i, j), and the scale M_{0,0} (|mean_u| + sigma_u)^i
// (|mean_v| + sigma_v)^j against which a raw moment is compared.
const std::vector<std::pair<int, int>> minimal_set{{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}, {3, 0}, {0, 3}, {4, 0}, {0, 4}};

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

double moment_scale(const std::vector<double>& first, const std::vector<double>& second, const int order_u, const int order_v)
{
    const double zeroth = first[0];
    const double mean_u = first[1] / zeroth;
    const double mean_v = second[1] / zeroth;
    const double sigma_u = std::sqrt((first[2] / zeroth) - (mean_u * mean_u));
    const double sigma_v = std::sqrt((second[2] / zeroth) - (mean_v * mean_v));
    return zeroth * std::pow(std::abs(mean_u) + sigma_u, order_u) * std::pow(std::abs(mean_v) + sigma_v, order_v);
}

void verify_correlated_gaussians_are_exact()
{
    for (const GaussianCase& gaussian : gaussian_cases)
    {
        const Block block = compose_block(gaussian.first, gaussian.second, gaussian.cross);
        QMOMKIT_VERIFY_CHECK(block.children.children.size() == 3);
        QMOMKIT_VERIFY_CHECK(!block.children.limited && !block.children.projected && !block.children.on_boundary);
        const double variance_v = gaussian.sigma_v * gaussian.sigma_v;
        for (std::size_t node = 0; node < 3; ++node)
        {
            const qmomkit::internal::ThreeNodeStatistics& child = block.children.children[node];
            const double mean = gaussian.mean_v + (gaussian.rho * gaussian.sigma_v / gaussian.sigma_u *
                                                   (block.first_level.quadrature.abscissas[node] - gaussian.mean_u));
            QMOMKIT_VERIFY_NEAR(child.mean, mean, tolerance * gaussian.sigma_v);
            QMOMKIT_VERIFY_NEAR(child.variance, variance_v * (1.0 - (gaussian.rho * gaussian.rho)), tolerance * variance_v);
            QMOMKIT_VERIFY_NEAR(child.skewness, 0.0, tolerance);
            QMOMKIT_VERIFY_NEAR(child.flatness, 3.0, tolerance * 4.0);
        }
        for (int order_u = 0; order_u <= 5; ++order_u)
        {
            for (int order_v = 0; order_u + order_v <= 5; ++order_v)
            {
                QMOMKIT_VERIFY_NEAR(central_moment(block.points, order_u, order_v),
                                    gaussian.central[static_cast<std::size_t>(order_u)][static_cast<std::size_t>(order_v)],
                                    tolerance * std::pow(gaussian.sigma_u, order_u) * std::pow(gaussian.sigma_v, order_v));
            }
        }
    }
}

void verify_children_match_the_papers_form()
{
    for (const PapersCase& papers : papers_cases)
    {
        const Block block = compose_block(papers.first, papers.second, papers.cross);
        QMOMKIT_VERIFY_CHECK(block.children.limited == papers.limited && block.children.projected == papers.projected);
        QMOMKIT_VERIFY_CHECK(block.children.on_boundary == papers.projected);
        QMOMKIT_VERIFY_CHECK(block.children.children.size() == papers.children.size());
        const double mean_v = papers.second[1] / papers.second[0];
        const double variance_v = (papers.second[2] / papers.second[0]) - (mean_v * mean_v);
        for (std::size_t node = 0; node < papers.children.size(); ++node)
        {
            const qmomkit::internal::ThreeNodeStatistics& child = block.children.children[node];
            const std::vector<double>& reference = papers.children[node];
            QMOMKIT_VERIFY_NEAR(child.mean, reference[0], tolerance * std::sqrt(variance_v));
            QMOMKIT_VERIFY_NEAR(child.variance, reference[1], tolerance * variance_v);
            QMOMKIT_VERIFY_NEAR(child.skewness, reference[2], tolerance * (1.0 + std::abs(reference[2])));
            QMOMKIT_VERIFY_NEAR(child.flatness, reference[3], tolerance * (1.0 + std::abs(reference[3])));
        }
    }
}

void verify_seeded_inputs_reproduce_the_ten_moments()
{
    std::size_t neither = 0;
    std::size_t limited = 0;
    std::size_t projected = 0;
    bool printed_flatness_differs = false;
    for (const SeededCase& seeded : seeded_cases)
    {
        const Block block = compose_block(seeded.first, seeded.second, seeded.cross);
        neither += (!block.children.limited && !block.children.projected) ? 1 : 0;
        limited += block.children.limited ? 1 : 0;
        projected += block.children.projected ? 1 : 0;
        for (const auto& [order_u, order_v] : minimal_set)
        {
            // The projection changes M_{0,3} and M_{0,4} only.
            if (block.children.projected && order_u == 0 && order_v >= 3)
            {
                continue;
            }
            QMOMKIT_VERIFY_NEAR(raw_moment(block.points, order_u, order_v), input_moment(seeded.first, seeded.second, seeded.cross, order_u, order_v),
                                tolerance * moment_scale(seeded.first, seeded.second, order_u, order_v));
        }
        if (std::isfinite(seeded.printed_flatness) && !block.children.limited && !block.children.projected)
        {
            printed_flatness_differs = printed_flatness_differs || std::abs(block.children.children.front().flatness - seeded.printed_flatness) > 0.1;
        }
    }
    QMOMKIT_VERIFY_CHECK(2 * neither >= seeded_cases.size());
    QMOMKIT_VERIFY_CHECK(limited > 0 && projected > 0);
    QMOMKIT_VERIFY_CHECK(printed_flatness_differs);
}

void verify_degenerate_inputs_take_their_branch()
{
    const auto zero_variance = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance == 0.0; };
    const auto positive_variance = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance > 0.0; };
    for (const DegenerateCase& degenerate : degenerate_cases)
    {
        const Block block = compose_block(degenerate.first, degenerate.second, degenerate.cross);
        const std::vector<qmomkit::internal::ThreeNodeStatistics>& children = block.children.children;
        const std::size_t first_level_nodes = block.first_level.quadrature.weights.size();
        switch (degenerate.shape)
        {
        case DegenerateShape::u_constant:
            QMOMKIT_VERIFY_CHECK(first_level_nodes == 1 && std::all_of(children.begin(), children.end(), positive_variance));
            break;
        case DegenerateShape::v_constant:
            QMOMKIT_VERIFY_CHECK(std::all_of(children.begin(), children.end(), zero_variance));
            break;
        case DegenerateShape::two_u_values:
            QMOMKIT_VERIFY_CHECK(first_level_nodes == 2 && std::all_of(children.begin(), children.end(), positive_variance));
            break;
        case DegenerateShape::crossing_jets:
            QMOMKIT_VERIFY_CHECK(first_level_nodes == 2 && std::all_of(children.begin(), children.end(), zero_variance));
            break;
        case DegenerateShape::points_on_a_line:
            QMOMKIT_VERIFY_CHECK(first_level_nodes >= 2 && std::all_of(children.begin(), children.end(), zero_variance));
            break;
        }
    }

    // A near-perfect correlation, and a strong correlation far from zero, take
    // the general case, whose limiter may set one conditional variance to zero
    // but not all of them.
    for (const BlockMoments& near_perfect : {near_perfect_correlation, near_perfect_correlation_far_from_zero})
    {
        const Block near = compose_block(near_perfect.first, near_perfect.second, near_perfect.cross);
        QMOMKIT_VERIFY_CHECK(near.first_level.quadrature.weights.size() == 3);
        QMOMKIT_VERIFY_CHECK(std::any_of(near.children.children.begin(), near.children.children.end(), positive_variance));
    }
}

void verify_order_inside_the_block_keeps_the_ten_moments()
{
    const std::vector<std::pair<int, int>> cross_moments{{2, 1}, {1, 2}, {2, 2}, {3, 1}, {1, 3}};
    std::size_t compared = 0;
    bool cross_moments_differ = false;
    for (const SeededCase& seeded : seeded_cases)
    {
        const Block block = compose_block(seeded.first, seeded.second, seeded.cross);
        const Block transposed = compose_block(seeded.second, seeded.first, seeded.cross);
        if (block.children.projected || transposed.children.projected)
        {
            continue;
        }
        ++compared;
        for (const auto& [order_u, order_v] : minimal_set)
        {
            QMOMKIT_VERIFY_NEAR(raw_moment(transposed.points, order_v, order_u),
                                input_moment(seeded.first, seeded.second, seeded.cross, order_u, order_v),
                                tolerance * moment_scale(seeded.first, seeded.second, order_u, order_v));
        }
        for (const auto& [order_u, order_v] : cross_moments)
        {
            const double difference = std::abs(raw_moment(block.points, order_u, order_v) - raw_moment(transposed.points, order_v, order_u));
            cross_moments_differ = cross_moments_differ || difference > 1.0e-3 * moment_scale(seeded.first, seeded.second, order_u, order_v);
        }
    }
    QMOMKIT_VERIFY_CHECK(2 * compared >= seeded_cases.size());
    QMOMKIT_VERIFY_CHECK(cross_moments_differ);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"correlated_gaussians_are_exact", verify_correlated_gaussians_are_exact},
            {"children_match_the_papers_form", verify_children_match_the_papers_form},
            {"seeded_inputs_reproduce_the_ten_moments", verify_seeded_inputs_reproduce_the_ten_moments},
            {"degenerate_inputs_take_their_branch", verify_degenerate_inputs_take_their_branch},
            {"order_inside_the_block_keeps_the_ten_moments", verify_order_inside_the_block_keeps_the_ten_moments},
        });
}
