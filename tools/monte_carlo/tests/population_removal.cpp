#include "monte_carlo/evolution.hpp"
#include "monte_carlo/moments.hpp"
#include "monte_carlo/removal.hpp"
#include "test_case_dispatch.hpp"
#include "test_checks.hpp"

#include <cstddef>
#include <limits>
#include <vector>

namespace
{

using qmomkit::monte_carlo::Ensemble;
using qmomkit::monte_carlo::PopulationRemovalResult;
using qmomkit::monte_carlo::Sample;
using qmomkit::monte_carlo::SamplingStatus;

void test_samples_at_or_below_the_bound_are_removed()
{
    // With number density 2 over four samples, every sample weighs 0.5. The
    // samples at -0.1 and 0 leave, and those at 0.2 and 1 remain in their
    // order with the same weight.
    const Ensemble ensemble{{-0.1}, {0.2}, {0.0}, {1.0}};
    const PopulationRemovalResult result = qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 2.0, 0, 0.0);
    CHECK(result.ok());
    CHECK(result.removed_count == 2);
    CHECK(result.ensemble == (Ensemble{{0.2}, {1.0}}));
    CHECK_CLOSE(result.number_density, 1.0, 0.0);

    const qmomkit::monte_carlo::OneDimensionalMomentEstimate moments =
        qmomkit::monte_carlo::compute_ensemble_moments(result.ensemble, result.number_density, 2);
    CHECK(moments.ok());
    CHECK_CLOSE(moments.moments[0], 1.0, 0.0);
    CHECK_CLOSE(moments.moments[1], 0.5 * (0.2 + 1.0), 1.0e-15);
    CHECK_CLOSE(moments.moments[2], 0.5 * ((0.2 * 0.2) + 1.0), 1.0e-15);
}

void test_removal_uses_the_given_coordinate()
{
    // The bound applies to coordinate 1 only, so the sample whose coordinate 0
    // is negative remains.
    const Ensemble ensemble{{-1.0, 2.0}, {3.0, -0.5}, {4.0, 0.5}};
    const PopulationRemovalResult result = qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 3.0, 1, 0.0);
    CHECK(result.ok());
    CHECK(result.removed_count == 1);
    CHECK(result.ensemble == (Ensemble{{-1.0, 2.0}, {4.0, 0.5}}));
    CHECK_CLOSE(result.number_density, 2.0, 0.0);
}

void test_nothing_removed_keeps_the_ensemble_and_the_number_density()
{
    const Ensemble ensemble{{0.3}, {0.7}, {1.1}};
    const PopulationRemovalResult result = qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 0.9, 0, 0.0);
    CHECK(result.ok());
    CHECK(result.removed_count == 0);
    CHECK(result.ensemble == ensemble);
    CHECK(result.number_density == 0.9);
}

void test_removing_every_sample_leaves_an_empty_population()
{
    const Ensemble ensemble{{-0.5}, {0.0}};
    const PopulationRemovalResult result = qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 1.0, 0, 0.0);
    CHECK(result.ok());
    CHECK(result.removed_count == 2);
    CHECK(result.ensemble.empty());
    CHECK(result.number_density == 0.0);
}

void test_evolved_samples_that_crossed_are_removed()
{
    // At velocity -1 over 0.5, the samples that start at 0.25 and 0.5 reach
    // the bound 0, and the one at 0.75 remains at 0.25.
    const Ensemble ensemble{{0.25}, {0.5}, {0.75}};
    const qmomkit::PhaseSpaceVelocity velocity =
        qmomkit::make_phase_space_velocity([](double, const std::vector<double>&) { return std::vector<double>{-1.0}; });
    const qmomkit::monte_carlo::EnsembleEvolutionResult evolved = qmomkit::monte_carlo::evolve_ensemble(ensemble, velocity, 0.0, 0.5);
    CHECK(evolved.ok());
    const PopulationRemovalResult result = qmomkit::monte_carlo::remove_samples_at_or_below(evolved.ensemble, 3.0, 0, 0.0);
    CHECK(result.ok());
    CHECK(result.removed_count == 2);
    CHECK(result.ensemble.size() == 1);
    CHECK_CLOSE(result.ensemble.front()[0], 0.25, 1.0e-12);
    CHECK_CLOSE(result.number_density, 1.0, 0.0);
}

void test_invalid_inputs()
{
    const Ensemble ensemble{{1.0}, {2.0}};
    const auto check_failure = [](const PopulationRemovalResult& result, const SamplingStatus status)
    {
        CHECK(!result.ok());
        CHECK(result.status == status);
        CHECK(result.ensemble.empty());
        CHECK(!result.message.empty());
    };
    const double infinity = std::numeric_limits<double>::infinity();
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(Ensemble{}, 1.0, 0, 0.0), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(Ensemble{{1.0}, {2.0, 3.0}}, 1.0, 0, 0.0), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(Ensemble{{1.0}, {infinity}}, 1.0, 0, 0.0), SamplingStatus::non_finite_sample);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 1.0, 1, 0.0), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 1.0, 0, infinity), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 1.0, 0, std::numeric_limits<double>::quiet_NaN()),
                  SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, 0.0, 0, 0.0), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, -1.0, 0, 0.0), SamplingStatus::invalid_input);
    check_failure(qmomkit::monte_carlo::remove_samples_at_or_below(ensemble, infinity, 0, 0.0), SamplingStatus::invalid_input);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::monte_carlo::test::dispatch_test_case(
        argc, argv,
        {
            {"samples_at_or_below_the_bound_are_removed", test_samples_at_or_below_the_bound_are_removed},
            {"removal_uses_the_given_coordinate", test_removal_uses_the_given_coordinate},
            {"nothing_removed_keeps_the_ensemble_and_the_number_density", test_nothing_removed_keeps_the_ensemble_and_the_number_density},
            {"removing_every_sample_leaves_an_empty_population", test_removing_every_sample_leaves_an_empty_population},
            {"evolved_samples_that_crossed_are_removed", test_evolved_samples_that_crossed_are_removed},
            {"invalid_inputs", test_invalid_inputs},
        });
}
