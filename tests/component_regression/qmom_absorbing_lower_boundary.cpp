#include "../verification/verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace
{

// The balance of m_0 is exact up to the rounding of the reconstructions, which
// can change the weights by a few units in the last place.
constexpr double balance_tolerance = 1.0e-14;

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

// Particles born at the size `size` at the constant rate `rate`, so that
// dm_k/dt = rate size^k.
qmomkit::QmomMomentSource nucleation(const double rate, const double size)
{
    return [rate, size](double, const qmomkit::QmomSourceContext& context)
    {
        std::vector<double> rates(context.size());
        for (std::size_t order = 0; order < rates.size(); ++order)
        {
            rates[order] = rate * std::pow(size, static_cast<int>(order));
        }
        return qmomkit::QmomMomentRate{std::move(rates)};
    };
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

void test_number_density_balances_nucleation_and_removal()
{
    // In a Strang step, m_0 changes by the number density the source adds and
    // the number density the removal reports, and by nothing else: SSP-RK3
    // integrates the constant nucleation rate exactly, every post-source
    // reconstruction reproduces m_0, and advection keeps the weights. The
    // classical state loses its node at 0.3 in the first advection stage and
    // the node at 0.8, moved to 0.3, in the second. The gamma state loses its
    // smallest node in each advection stage.
    constexpr double time_step = 1.0;
    constexpr double birth_rate = 0.2;
    qmomkit::QmomCase classical{qmomkit::MomentSet(point_moments({0.3, 0.8, 3.0}, {0.3, 0.4, 0.3}, 6)), 3, {}, qmomkit::AbscissaBounds{0.0, 10.0}};
    classical.absorbing_lower = true;
    const qmomkit::QmomCase gamma{qmomkit::MomentSet{1.0, 1.0, 2.0, 6.0, 24.0},
                                  2,
                                  {},
                                  qmomkit::AbscissaBounds{0.0, std::numeric_limits<double>::max()},
                                  qmomkit::QmomFamily::generalized,
                                  {10, qmomkit::GeneralizedContinuation::gamma},
                                  true};
    for (const qmomkit::QmomCase& qmom_case : {classical, gamma})
    {
        const qmomkit::QmomState state = qmom_case.initial_state();
        const qmomkit::QmomPhaseSpaceEvolutionResult step =
            qmomkit::advance_qmom_phase_space(state, 0.0, time_step, constant_velocity(-1.0), nucleation(birth_rate, 2.0));
        QMOMKIT_VERIFY_CHECK(step.ok());
        QMOMKIT_VERIFY_CHECK(step.diagnostics.removed_node_count == 2);
        const double expected = state.moment_values()[0] + (birth_rate * time_step) - step.diagnostics.removed_number_density;
        QMOMKIT_VERIFY_NEAR(step.state.moment_values()[0], expected, balance_tolerance);
    }
}

void test_last_node_failure_propagates_through_the_step()
{
    // The first advection stage removes the node at 0.2 and moves the node at
    // 0.7 to 0.2. The zero source keeps that one node, and the second advection
    // stage removes it, so the step fails there and returns the input state.
    qmomkit::QmomCase qmom_case{qmomkit::MomentSet(point_moments({0.2, 0.7}, {0.5, 0.5}, 4)), 2, {}, qmomkit::AbscissaBounds{0.0, 10.0}};
    qmom_case.absorbing_lower = true;
    const qmomkit::QmomState state = qmom_case.initial_state();
    const qmomkit::QmomPhaseSpaceEvolutionResult step = qmomkit::advance_qmom_phase_space(state, 2.0, 1.0, constant_velocity(-1.0), zero_rate);
    QMOMKIT_VERIFY_CHECK(step.status == qmomkit::PhaseSpaceEvolutionStatus::advection_failed);
    QMOMKIT_VERIFY_CHECK(step.diagnostics.failed_stage == qmomkit::PhaseSpaceEvolutionStage::second_advection_half_step);
    QMOMKIT_VERIFY_CHECK(step.message == "Every node of the state reached the absorbing lower boundary.");
    QMOMKIT_VERIFY_CHECK(step.final_time == 2.0);
    QMOMKIT_VERIFY_CHECK(step.state.quadrature().abscissas == state.quadrature().abscissas);
    QMOMKIT_VERIFY_CHECK(step.state.moment_values() == state.moment_values());
    QMOMKIT_VERIFY_CHECK(step.diagnostics.removed_node_count == 2);
    QMOMKIT_VERIFY_NEAR(step.diagnostics.removed_number_density, 1.0, balance_tolerance);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"number_density_balances_nucleation_and_removal", test_number_density_balances_nucleation_and_removal},
            {"last_node_failure_propagates_through_the_step", test_last_node_failure_propagates_through_the_step},
        });
}
