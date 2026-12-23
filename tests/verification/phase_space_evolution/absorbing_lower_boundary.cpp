// QMOM states with an absorbing lower abscissa bound under constant shrinkage:
// the removal of the nodes that reach the bound, against exact trajectories and
// the exact number density.
//
// What is verified
//   That the nodes of a QMOM state with absorbing_lower leave the state at the
//   lower abscissa bound:
//   - classical nodes leave at the boundary: a classical state of three
//     weighted points, advected at constant velocity, loses exactly the nodes
//     whose trajectories have reached the bound, keeps the others on their
//     trajectories, and its m_0 is the weight of the nodes that remain;
//   - the number density of a GQMOM state follows the exact solution: a
//     gamma-continued state with N_G = 80 nodes, shrinking at a constant rate
//     in Strang steps with a zero source, keeps m_0 close to the number
//     density of the exact solution at the end of every step.
//
// How the reference is constructed
//   Closed form. At constant velocity -K, a node at xi_0 moves to xi_0 - K t
//   and reaches the bound 0 at t = xi_0 / K. For the number density f_0 of a
//   gamma distribution with shape 2 and scale 1, f_0(xi) = xi exp(-xi), whose
//   moments are m_j = (j + 1)!, the particles that remain at time t are those
//   that started above K t, so m_0(t) = integral from K t to infinity of
//   xi exp(-xi) dxi = exp(-K t) (1 + K t).
//
// Error metric and pass criteria
//   The removed node counts must match exactly. In the classical case, the
//   positions of the remaining nodes must match xi_0 - t, and m_0 the remaining
//   weight, to 1e-12 absolutely, as in the other cases of this directory. Every
//   Runge-Kutta stage is exact for a constant velocity, so the only error is
//   the rounding of ten steps, observed at most 2.8e-15 for positions and 0 for
//   m_0, which leaves a factor of 360. In the GQMOM case, the largest
//   |m_0 - m_0^exact| at the end of a step must stay below 0.02 m_0(0) for each
//   of three time steps. Removal moves whole weighted points, and the
//   reconstruction after each source stage places the nodes anew. A step can
//   therefore pass without a removal while the exact m_0 decreases, and a node
//   then leaves with its whole weight. For the time steps 0.1, 0.05 and 0.025,
//   1 of 40, 37 of 80 and 121 of 160 steps remove no node, so the error is of
//   the order of the weight of a node near the bound rather than of the number
//   density removed in one step. The observed largest errors are 0.0055,
//   0.0139 and 0.0113, and the last two exceed the exact removal of one step,
//   0.0092 and 0.0046. The tolerance is therefore empirical. It leaves a factor
//   of 1.4 over the largest observed error, and the observed errors are the
//   same to the digits given with Clang, GCC 12 and GCC 16. No order of
//   convergence is asserted, since the error depends on when the nodes near the
//   bound leave relative to the step ends.
//
// Reproduce
//   ctest -R verification_phase_space_evolution_absorbing_lower_boundary_
//
// Build modes
//   Both. Checks go through QMOMKIT_VERIFY_*, not assert().

#include "../verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace
{

constexpr double tolerance = 1.0e-12;
constexpr double number_density_tolerance = 0.02;

// The velocity `speed` at every node, continued beyond the bound, where it
// stays negative.
qmomkit::PhaseSpaceVelocity constant_velocity(const double speed)
{
    return [speed](double, const std::vector<double>&, std::vector<double>& rates, const std::size_t)
    { std::fill(rates.begin(), rates.end(), speed); };
}

qmomkit::QmomMomentRate zero_rate(double, const qmomkit::QmomSourceContext& context)
{
    return qmomkit::QmomMomentRate{std::vector<double>(context.size(), 0.0)};
}

std::vector<double> point_moments(const std::vector<double>& abscissas, const std::vector<double>& weights, const std::size_t count)
{
    std::vector<double> moments(count, 0.0);
    for (std::size_t order = 0; order < count; ++order)
    {
        for (std::size_t point = 0; point < abscissas.size(); ++point)
        {
            moments[order] += weights[point] * std::pow(abscissas[point], static_cast<int>(order));
        }
    }
    return moments;
}

void verify_classical_nodes_leave_at_the_boundary()
{
    // The points reach the bound at t = 0.3, 1.1 and 2.7. The steps end at
    // multiples of 0.25 up to 2.5, so no node is within rounding of the bound at
    // the end of a step, and the last node remains.
    constexpr double time_step = 0.25;
    constexpr std::size_t steps = 10;
    qmomkit::QmomCase qmom_case{qmomkit::MomentSet(point_moments({0.3, 1.1, 2.7}, {0.2, 0.5, 0.3}, 6)), 3, {}, qmomkit::AbscissaBounds{0.0, 4.0}};
    qmom_case.absorbing_lower = true;
    const qmomkit::QmomState initial = qmom_case.initial_state();
    QMOMKIT_VERIFY_CHECK(initial.active_node_count() == 3);
    const std::vector<double>& start = initial.quadrature().abscissas;
    const std::vector<double>& weights = initial.quadrature().weights;

    qmomkit::QmomState state = initial;
    std::size_t removed = 0;
    for (std::size_t step = 1; step <= steps; ++step)
    {
        const double t = static_cast<double>(step) * time_step;
        const qmomkit::QmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_qmom_advection(state, t - time_step, time_step, constant_velocity(-1.0));
        QMOMKIT_VERIFY_CHECK(result.ok());
        // The nodes are ascending, so the nodes that remain are the last ones.
        std::size_t reached = 0;
        while (reached < start.size() && start[reached] - t <= 0.0)
        {
            ++reached;
        }
        QMOMKIT_VERIFY_CHECK(result.diagnostics.removed_node_count == reached - removed);
        QMOMKIT_VERIFY_CHECK(result.state.active_node_count() == start.size() - reached);
        // The checks below index the remaining nodes, so they need their count.
        if (!result.ok() || result.state.active_node_count() != start.size() - reached)
        {
            return;
        }
        double remaining_weight = 0.0;
        for (std::size_t node = reached; node < start.size(); ++node)
        {
            QMOMKIT_VERIFY_NEAR(result.state.quadrature().abscissas[node - reached], start[node] - t, tolerance);
            QMOMKIT_VERIFY_CHECK(result.state.quadrature().weights[node - reached] == weights[node]);
            remaining_weight += weights[node];
        }
        QMOMKIT_VERIFY_NEAR(result.state.moment_values()[0], remaining_weight, tolerance);
        removed = reached;
        state = result.state;
    }
    QMOMKIT_VERIFY_CHECK(removed == 2);
}

void verify_gqmom_number_density_follows_the_exact_solution()
{
    constexpr double shrink_rate = 0.5;
    constexpr double final_time = 4.0;
    std::vector<double> moments(7);
    double factorial = 1.0;
    for (std::size_t order = 0; order < moments.size(); ++order)
    {
        factorial *= static_cast<double>(order + 1);
        moments[order] = factorial;
    }
    const qmomkit::QmomCase qmom_case{qmomkit::MomentSet(moments),
                                      3,
                                      {},
                                      qmomkit::AbscissaBounds{0.0, std::numeric_limits<double>::max()},
                                      qmomkit::QmomFamily::generalized,
                                      {80, qmomkit::GeneralizedContinuation::gamma},
                                      true};
    const qmomkit::QmomState initial = qmom_case.initial_state();
    QMOMKIT_VERIFY_CHECK(initial.active_node_count() == 80);
    for (const double time_step : {0.1, 0.05, 0.025})
    {
        const auto steps = static_cast<std::size_t>(std::llround(final_time / time_step));
        qmomkit::QmomState state = initial;
        double largest_error = 0.0;
        for (std::size_t step = 1; step <= steps; ++step)
        {
            const double t = static_cast<double>(step) * time_step;
            const qmomkit::QmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_qmom_phase_space(state, t - time_step, time_step, constant_velocity(-shrink_rate), zero_rate);
            QMOMKIT_VERIFY_CHECK(result.ok());
            if (!result.ok())
            {
                return;
            }
            const double exact = std::exp(-shrink_rate * t) * (1.0 + (shrink_rate * t));
            largest_error = std::max(largest_error, std::abs(result.state.moment_values()[0] - exact));
            state = result.state;
        }
        QMOMKIT_VERIFY_CHECK(largest_error <= number_density_tolerance * moments[0]);
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"classical_nodes_leave_at_the_boundary", verify_classical_nodes_leave_at_the_boundary},
            {"gqmom_number_density_follows_the_exact_solution", verify_gqmom_number_density_follows_the_exact_solution},
        });
}
