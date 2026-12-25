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
//
// How the reference is constructed
//   The script chyqmom_velocity_block.py, beside this file, generated
//   chyqmom_velocity_block.inc from the inputs and the papers' form of
//   chyqmom_child_statistics.py. Every input moment is computed in exact
//   rational arithmetic and rounded to double once. The Gaussian central
//   moments follow from Isserlis' theorem. The terminal nodes of the papers'
//   form are evaluated at 50 digits with mpmath, from the three-node rule of
//   2018 eqs. 16 and 19 for the first coordinate and for each child of the
//   child statistics of chyqmom_child_statistics.py. The script gives the
//   seeded mixtures the limited and projected flags of the papers' form with u
//   first and with v first. The two weighted points have binary weights and
//   abscissas, so their moments are exact in double precision.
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
//   M_{3,1} and M_{1,3} differ for 131, 149 and 146 of the 180.
//
// Reproduce
//   ctest -R "^verification_cqmom_chyqmom_velocity_block_"
//   The references: python3 -B chyqmom_velocity_block.py, with mpmath, writes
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
    // Whether the papers' form limits and whether it projects the child
    // statistics, with u first and with v first.
    bool limited_u_first = false;
    bool projected_u_first = false;
    bool limited_v_first = false;
    bool projected_v_first = false;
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
