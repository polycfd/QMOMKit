#include "monte_carlo/evolution.hpp"
#include "monte_carlo/moments.hpp"
#include "monte_carlo/output.hpp"
#include "physics.hpp"
#include "qmomkit/configuration.hpp"
#include "qmomkit/output.hpp"
#include "sampling.hpp"
#include "utilities.hpp"

#include <cmath>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

int main()
{
    // The particles do not depend on the family, so this run reads its initial
    // distribution and its output settings from generalized.qmom.
    const std::filesystem::path configuration_file = "generalized.qmom";
    const int step_count = 100;
    const double time_step = 0.1;

    auto configured_output = qmomkit::config::load_output_options(configuration_file);
    if (!configured_output)
    {
        std::cerr << configured_output.error() << '\n';
        return 1;
    }
    const qmomkit::OutputOptions output = std::move(configured_output).value();

    // The same sample the QMOMKit runs start from, here kept as particles of
    // equal statistical weight.
    std::optional<qmomkit::monte_carlo::TensorSampledInitialization> sampled =
        cqmom_3d_catalyst_deactivation_drag_with_mc::sample_initial_distribution(configuration_file);
    if (!sampled)
    {
        return 1;
    }
    qmomkit::monte_carlo::Ensemble particles = std::move(sampled->sampling.ensemble);
    const std::size_t initial_particle_count = particles.size();
    const double particle_weight = sampled->sampling.number_density / static_cast<double>(initial_particle_count);
    const std::vector<std::size_t> moment_extents = sampled->moments.moments.extents;
    const std::vector<std::size_t> maximum_orders{moment_extents[0] - 1, moment_extents[1] - 1, moment_extents[2] - 1};
    const qmomkit::PhaseSpaceVelocity velocity = cqmom_3d_catalyst_deactivation_drag_with_mc::coking_and_drag_velocity();
    const qmomkit::RawMomentRequest printed_moments = cqmom_3d_catalyst_deactivation_drag_with_mc::printed_moments();
    std::mt19937_64 generator(cqmom_3d_catalyst_deactivation_drag_with_mc::monte_carlo_seed);

    try
    {
        // The estimates throw with the message of a failure the companion
        // reports, and the writer when a file cannot be written.
        const auto estimate_printed_moments = [&]()
        {
            qmomkit::monte_carlo::SelectedEnsembleMomentEstimate estimate = qmomkit::monte_carlo::compute_requested_ensemble_moments(
                particles, particle_weight * static_cast<double>(particles.size()), printed_moments);
            if (!estimate.ok())
            {
                throw std::runtime_error(estimate.message);
            }
            return estimate.values;
        };
        const std::vector<double> initial_moments = estimate_printed_moments();

        std::optional<qmomkit::MomentWriter> moment_writer;
        if (output.write_moments)
        {
            std::filesystem::create_directories(output.directory);
            moment_writer.emplace(
                qmomkit::monte_carlo::make_moment_history_writer(output.directory / "moment_history_mc.txt", moment_extents, output));
        }
        const auto write_output = [&](const double time)
        {
            if (moment_writer)
            {
                const double number_density = particle_weight * static_cast<double>(particles.size());
                qmomkit::monte_carlo::TensorMomentEstimate estimate =
                    qmomkit::monte_carlo::compute_ensemble_moments(particles, number_density, maximum_orders);
                if (!estimate.ok())
                {
                    throw std::runtime_error(estimate.message);
                }
                qmomkit::monte_carlo::write_moment_history_row(*moment_writer, time, estimate.moments, particles, number_density, output);
            }
        };
        write_output(0.0);

        // Write every output interval of [output], and at the end without one.
        const int steps_per_output = output.interval ? static_cast<int>(std::lround(*output.interval / time_step)) : step_count;
        for (int step = 1; step <= step_count; ++step)
        {
            // The Strang-split step of the QMOMKit runs, applied to the particles:
            // coking and drag over half the step, random dispersion and removal
            // over the step, and coking and drag over the other half.
            const double time = (step - 1) * time_step;
            qmomkit::monte_carlo::EnsembleEvolutionResult first_half =
                qmomkit::monte_carlo::evolve_ensemble(particles, velocity, time, time + (0.5 * time_step));
            if (!first_half.ok())
            {
                throw std::runtime_error(first_half.message);
            }
            particles = std::move(first_half.ensemble);
            cqmom_3d_catalyst_deactivation_drag_with_mc::apply_dispersion(particles, time_step, generator);
            cqmom_3d_catalyst_deactivation_drag_with_mc::apply_removal(particles, time_step, generator);
            qmomkit::monte_carlo::EnsembleEvolutionResult second_half =
                qmomkit::monte_carlo::evolve_ensemble(particles, velocity, time + (0.5 * time_step), time + time_step);
            if (!second_half.ok())
            {
                throw std::runtime_error(second_half.message);
            }
            particles = std::move(second_half.ensemble);

            if (step % steps_per_output == 0 || step == step_count)
            {
                write_output(step * time_step);
            }
        }

        cqmom_3d_catalyst_deactivation_drag_with_mc::print_moments(std::cout, "Monte Carlo run", initial_moments, estimate_printed_moments());
        std::cout << "Particles: " << initial_particle_count << " -> " << particles.size() << '\n';
        if (moment_writer)
        {
            std::cout << "Output written to " << output.directory.string() << "/\n";
        }
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }

    return 0;
}
