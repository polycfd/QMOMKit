#pragma once

#include "monte_carlo/sampling.hpp"

#include <cstddef>
#include <string>

namespace qmomkit::monte_carlo
{

/**
 * Result of removing the samples at or below an absorbing lower boundary.
 *
 * On success, `ensemble` holds the remaining samples in their order,
 * `number_density` is the absolute density they represent, and
 * `removed_count` is the number of samples removed. On failure, `ensemble` is
 * empty and its contents must not be used.
 */
struct PopulationRemovalResult
{
    Ensemble ensemble;
    double number_density = 0.0;
    std::size_t removed_count = 0;
    SamplingStatus status = SamplingStatus::success;
    std::string message;

    [[nodiscard]] bool ok() const noexcept
    {
        return status == SamplingStatus::success;
    }
};

/**
 * Remove the samples whose coordinate `coordinate` is at or below `bound` from
 * an equally weighted ensemble, as QMOMKit removes the nodes of a state at an
 * absorbing lower abscissa bound.
 *
 * For an ensemble of size `N` with number density `n0`, every sample has the
 * representative weight `w = n0 / N`. The operation keeps the other samples in
 * their order and returns `n0_new = n0 * N_kept / N`, so the weight of each
 * remaining sample is preserved, and `n0_new` is `n0` when nothing is removed.
 * Removing every sample succeeds with an empty ensemble and number density
 * zero.
 *
 * A host evolves the samples with `evolve_ensemble` first, so that a sample at
 * or below the bound is one that reached it during the step. As in QMOMKit,
 * the velocity is evaluated beyond the bound within the step, and a velocity
 * whose physics is undefined there returns zero at or below it.
 *
 * The ensemble must be non-empty, dimensionally consistent and finite,
 * `coordinate` must be one of its phase-space dimensions, `bound` must be
 * finite and `number_density` finite and positive.
 */
[[nodiscard]] PopulationRemovalResult remove_samples_at_or_below(const Ensemble& ensemble, double number_density, std::size_t coordinate,
                                                                 double bound);

} // namespace qmomkit::monte_carlo
