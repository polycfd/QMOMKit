#pragma once

#include "monte_carlo/sampled_initialization.hpp"

#include <cstddef>
#include <filesystem>
#include <optional>

namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
{

constexpr std::size_t initialization_sample_count = 50000;
constexpr unsigned long long initialization_seed = 12345;

/**
 * Samples the independent-product initial distribution configured in
 * `configuration_file` and estimates its moment tensor from the sample, up to
 * the orders that `initial.maximum_orders` gives. All three runs start from
 * this sample, so they begin from the same finite population. A failure is
 * reported on standard error and returns no value.
 */
[[nodiscard]] std::optional<qmomkit::monte_carlo::TensorSampledInitialization>
sample_initial_distribution(const std::filesystem::path& configuration_file);

} // namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
