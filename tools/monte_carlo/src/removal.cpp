#include "monte_carlo/removal.hpp"

#include "ensemble_checks.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <utility>

namespace qmomkit::monte_carlo
{
namespace
{

[[nodiscard]] PopulationRemovalResult removal_failure(const SamplingStatus status, std::string message)
{
    return PopulationRemovalResult{{}, 0.0, 0, status, std::move(message)};
}

} // namespace

PopulationRemovalResult remove_samples_at_or_below(const Ensemble& ensemble, const double number_density, const std::size_t coordinate,
                                                   const double bound)
{
    const internal::EnsembleCheck check = internal::check_ensemble(ensemble);
    if (check.problem != internal::EnsembleProblem::none)
    {
        return removal_failure(check.problem == internal::EnsembleProblem::non_finite_coordinate ? SamplingStatus::non_finite_sample
                                                                                                 : SamplingStatus::invalid_input,
                               internal::ensemble_problem_message(check.problem));
    }
    if (coordinate >= check.dimensions)
    {
        return removal_failure(SamplingStatus::invalid_input, "Removal coordinate must be a phase-space dimension of the ensemble.");
    }
    if (!std::isfinite(bound))
    {
        return removal_failure(SamplingStatus::invalid_input, "Removal bound must be finite.");
    }
    if (!std::isfinite(number_density) || number_density <= 0.0)
    {
        return removal_failure(SamplingStatus::invalid_input, "Population removal requires finite positive number density.");
    }

    Ensemble kept;
    kept.reserve(ensemble.size());
    for (const Sample& sample : ensemble)
    {
        if (sample[coordinate] > bound)
        {
            kept.push_back(sample);
        }
    }
    const std::size_t removed_count = ensemble.size() - kept.size();
    // n0 * N_kept / N. When nothing is removed, N_kept / N is exactly 1, so the
    // number density is n0 itself.
    const double kept_number_density = number_density * (static_cast<double>(kept.size()) / static_cast<double>(ensemble.size()));
    return PopulationRemovalResult{std::move(kept), kept_number_density, removed_count, SamplingStatus::success, ""};
}

} // namespace qmomkit::monte_carlo
