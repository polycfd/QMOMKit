// The 2D CHyQMOM velocity block through the public CQMOM workflow, against
// analytical moments of correlated Gaussians and references computed from the
// papers' formulas at 50 digits.
//
// What is verified
//   That a CQMOM hierarchy of two chyqmom coordinates, reconstructed through
//   compute_cqmom, a prepared case and its states, gives the quadrature of 2D
//   CHyQMOM (Fox, Laurent & Vie 2018, section 4; Patel, Desjardins & Fox 2019,
//   section 3.1) and stores the moments that this quadrature reproduces:
//   - correlated_gaussians_reproduce_the_central_moments: for four correlated
//     Gaussians, in both conditioning orders, the terminal quadrature
//     reproduces every central moment of degree at most 5, and a case and a
//     prepared case give the same quadrature;
//   - terminal_nodes_match_the_papers_form: for four sets of weighted points
//     that take neither the limiter nor the projection, the limiter only, the
//     projection only and both, the terminal weights and abscissas equal those
//     of the papers' form, and the record of the first level reports the
//     papers' flags;
//   - states_store_the_ten_moments: for 200 seeded mixtures of two Gaussians,
//     the moments that a state stores equal the ten moments of the minimal set
//     where the papers' form does not project, and all but M_{0,3} and
//     M_{0,4}, at least one of which changes, where it does. At diagnostic
//     level none, a reconstruction publishes the record of the first level
//     exactly for the inputs that the papers' form projects. At most half of
//     the inputs project and at least one does, so the case cannot pass
//     vacuously;
//   - two_weighted_points_are_recovered: two weighted points, in both
//     conditioning orders, give a terminal quadrature of the same two points
//     to rounding, with two nodes at the root and one node at each child in
//     the active counts of the state, which stores the input moments;
//   - order_inside_the_block_keeps_the_ten_moments: for the seeded inputs that
//     neither conditioning order projects, the states of both orders store the
//     ten moments, and the cross moments M_{2,1}, M_{1,2}, M_{2,2}, M_{3,1}
//     and M_{1,3} of their quadratures differ, as 2018 section 4.4 states for
//     the order of the coordinates.
//
// How the reference is constructed
//   The script chyqmom_velocity_block.py, beside this file, generated
//   chyqmom_velocity_block.inc from the inputs and the papers' form of
//   chyqmom_child_statistics.py. Every input moment is computed in exact
//   rational arithmetic and rounded to double once. The Gaussian central
//   moments follow from Isserlis' theorem. The terminal nodes of the papers'
//   form are evaluated at 50 digits with mpmath, from the three-node rule of
//   2018 eqs. 16 and 19 for the first coordinate and for each child of the
//   child statistics of chyqmom_child_statistics.py. The two weighted points
//   have binary weights and abscissas, so their moments are exact in double
//   precision.
//
// Error metric and pass criteria
//   A central moment C_{i,j} relative to sigma_u^i sigma_v^j, a raw moment
//   M_{i,j} relative to M_{0,0} (|mean_u| + sigma_u)^i (|mean_v| + sigma_v)^j,
//   a terminal weight relative to M_{0,0}, and an abscissa relative to the
//   standard deviation of its coordinate, each with the tolerance 1e-12 of the
//   two-dimensional cases of README.md. The largest errors observed are
//   5.8e-15 for the Gaussians, 2.1e-15 for the papers' form, 3.8e-15 for the
//   stored moments and 9.2e-16 for the two points. A change of M_{0,3} or
//   M_{0,4} by the projection counts when it exceeds the tolerance, and the
//   cross moments of the two orders differ when they differ by more than 1e-3
//   of their scale. Five of the 200 seeded inputs project, and 180 project in
//   neither order.
//
// Reproduce
//   ctest -R "^verification_cqmom_chyqmom_velocity_block_"
//   The references: python3 chyqmom_velocity_block.py, with mpmath, writes
//   chyqmom_velocity_block.inc.
//
// Build modes
//   Both. QMOMKIT_VERIFY_CHECK and QMOMKIT_VERIFY_NEAR report and exit rather
//   than relying on assert(), so NDEBUG does not weaken this study.

#include "../verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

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
    // Whether the papers' form projects the child statistics.
    bool projected = false;
};

#include "chyqmom_velocity_block.inc"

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

// The layout of a velocity block holds exactly the ten moments, each written
// in phase-space order, so the moment data of a case are the input moments.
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

void verify_correlated_gaussians_reproduce_the_central_moments()
{
    for (const GaussianCase& gaussian : gaussian_cases)
    {
        for (const std::vector<std::size_t>& order : {u_first, v_first})
        {
            const qmomkit::CqmomCase open_case = block_case(order, gaussian.first, gaussian.second, gaussian.cross);
            const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{open_case});
            QMOMKIT_VERIFY_CHECK(result.ok() && result.quadrature.weights().size() == 9);
            const qmomkit::CqmomResult open_result = qmomkit::compute_cqmom(open_case);
            QMOMKIT_VERIFY_CHECK(open_result.ok());
            QMOMKIT_VERIFY_CHECK(open_result.quadrature.weights() == result.quadrature.weights());
            QMOMKIT_VERIFY_CHECK(open_result.quadrature.abscissas() == result.quadrature.abscissas());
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
        const qmomkit::CqmomPreparedCase prepared{block_case(u_first, seeded.first, seeded.second, seeded.cross)};
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared);
        QMOMKIT_VERIFY_CHECK(result.ok());
        QMOMKIT_VERIFY_CHECK(result.diagnostics.size() == (seeded.projected ? 1 : 0));
        projected += seeded.projected ? 1 : 0;

        const qmomkit::CqmomState state = prepared.initial_state();
        bool projection_changed_a_moment = false;
        for (const auto& [order_u, order_v] : minimal_set)
        {
            const std::optional<double> stored =
                state.moment(qmomkit::MultiIndex{static_cast<std::size_t>(order_u), static_cast<std::size_t>(order_v)});
            QMOMKIT_VERIFY_CHECK(stored.has_value());
            const double input = input_moment(seeded.first, seeded.second, seeded.cross, order_u, order_v);
            const double bound = tolerance * moment_scale(seeded.first, seeded.second, order_u, order_v);
            // The projection changes M_{0,3} and M_{0,4} only.
            if (seeded.projected && order_u == 0 && order_v >= 3)
            {
                projection_changed_a_moment = projection_changed_a_moment || std::abs(*stored - input) > bound;
                continue;
            }
            QMOMKIT_VERIFY_NEAR(*stored, input, bound);
        }
        QMOMKIT_VERIFY_CHECK(projection_changed_a_moment == seeded.projected);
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
    const std::vector<std::pair<int, int>> cross_moments{{2, 1}, {1, 2}, {2, 2}, {3, 1}, {1, 3}};
    std::size_t compared = 0;
    bool cross_moments_differ = false;
    for (const SeededCase& seeded : seeded_cases)
    {
        const qmomkit::CqmomPreparedCase u_case{block_case(u_first, seeded.first, seeded.second, seeded.cross)};
        const qmomkit::CqmomPreparedCase v_case{block_case(v_first, seeded.first, seeded.second, seeded.cross)};
        const qmomkit::CqmomResult u_result = qmomkit::compute_cqmom(u_case);
        const qmomkit::CqmomResult v_result = qmomkit::compute_cqmom(v_case);
        QMOMKIT_VERIFY_CHECK(u_result.ok() && v_result.ok());
        // At diagnostic level none, a successful reconstruction publishes a
        // record only when its child statistics were projected.
        if (!u_result.diagnostics.empty() || !v_result.diagnostics.empty())
        {
            continue;
        }
        ++compared;
        verify_stored_moments(u_case.initial_state(), seeded.first, seeded.second, seeded.cross);
        verify_stored_moments(v_case.initial_state(), seeded.first, seeded.second, seeded.cross);
        for (const auto& [order_u, order_v] : cross_moments)
        {
            const double difference = std::abs(raw_moment(u_result.quadrature, order_u, order_v) - raw_moment(v_result.quadrature, order_u, order_v));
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
            {"correlated_gaussians_reproduce_the_central_moments", verify_correlated_gaussians_reproduce_the_central_moments},
            {"terminal_nodes_match_the_papers_form", verify_terminal_nodes_match_the_papers_form},
            {"states_store_the_ten_moments", verify_states_store_the_ten_moments},
            {"two_weighted_points_are_recovered", verify_two_weighted_points_are_recovered},
            {"order_inside_the_block_keeps_the_ten_moments", verify_order_inside_the_block_keeps_the_ten_moments},
        });
}
