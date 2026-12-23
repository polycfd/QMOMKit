#include "monte_carlo/birth.hpp"
#include "monte_carlo/evolution.hpp"
#include "monte_carlo/moments.hpp"
#include "monte_carlo/output.hpp"
#include "monte_carlo/removal.hpp"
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
#include <stdexcept>
#include <utility>
#include <vector>

int main()
{
    // The droplets do not depend on the QMOM family, so this run reads its
    // initial distribution and its output settings from generalized.qmom.
    const std::filesystem::path configuration_file = "generalized.qmom";
    const int step_count = 250;
    const double time_step = 0.02;

    auto configured_output = qmomkit::config::load_output_options(configuration_file);
    if (!configured_output)
    {
        std::cerr << configured_output.error() << '\n';
        return 1;
    }
    const qmomkit::OutputOptions output = std::move(configured_output).value();

    // The same sample the QMOMKit runs start from. Each sample stands for the
    // configured number density divided by the number of samples, 4 droplets
    // per cm^3, a weight that the injection and the removal preserve.
    std::optional<gqmom_1d_droplet_evaporation_with_mc::SamplingSetup> sampled =
        gqmom_1d_droplet_evaporation_with_mc::sample_initial_distribution(configuration_file);
    if (!sampled)
    {
        return 1;
    }
    qmomkit::monte_carlo::Ensemble samples = std::move(sampled->sampling.ensemble);
    double number_density = sampled->sampling.number_density;
    const std::size_t initial_sample_count = samples.size();
    const std::size_t maximum_order = sampled->moments.moments.values().size() - 1;
    const std::vector<double> initial_moments = sampled->moments.moments.values();
    const qmomkit::PhaseSpaceVelocity velocity = gqmom_1d_droplet_evaporation_with_mc::evaporation_velocity();
    const qmomkit::monte_carlo::BirthCoordinateSampler sample_injected_droplet = gqmom_1d_droplet_evaporation_with_mc::injected_droplet_sampler();
    double evaporated = 0.0;

    try
    {
        // The writer throws when a file cannot be written, current_moments when
        // the companion cannot estimate the moments of the samples, and
        // evaporate and the injection when the companion reports a failure.
        std::optional<qmomkit::MomentWriter> moment_writer;
        if (output.write_moments)
        {
            std::filesystem::create_directories(output.directory);
            moment_writer.emplace(
                qmomkit::monte_carlo::make_moment_history_writer(output.directory / "moment_history_mc.txt", initial_moments.size(), output));
        }
        const auto current_moments = [&]()
        {
            qmomkit::monte_carlo::OneDimensionalMomentEstimate estimate =
                qmomkit::monte_carlo::compute_ensemble_moments(samples, number_density, maximum_order);
            if (!estimate.ok())
            {
                throw std::runtime_error(estimate.message);
            }
            return estimate.moments;
        };
        const auto write_output = [&](const double time)
        {
            if (moment_writer)
            {
                qmomkit::monte_carlo::write_moment_history_row(*moment_writer, time, current_moments(), samples, number_density, output);
            }
        };
        write_output(0.0);

        // Evaporation from start to end, after which the samples at or below
        // S = 0 are removed, as the QMOMKit runs remove their nodes there.
        const auto evaporate = [&](const double start, const double end)
        {
            qmomkit::monte_carlo::EnsembleEvolutionResult evolution = qmomkit::monte_carlo::evolve_ensemble(samples, velocity, start, end);
            if (!evolution.ok())
            {
                throw std::runtime_error(evolution.message);
            }
            qmomkit::monte_carlo::PopulationRemovalResult removal =
                qmomkit::monte_carlo::remove_samples_at_or_below(evolution.ensemble, number_density, 0, 0.0);
            if (!removal.ok())
            {
                throw std::runtime_error(removal.message);
            }
            evaporated += number_density - removal.number_density;
            samples = std::move(removal.ensemble);
            number_density = removal.number_density;
        };

        // Write every output interval of [output], and at the end without one.
        const int steps_per_output = output.interval ? static_cast<int>(std::lround(*output.interval / time_step)) : step_count;
        for (int step = 1; step <= step_count; ++step)
        {
            // The order of the Strang step of the QMOMKit runs: half a step of
            // evaporation, the droplets the spray injects over the whole step,
            // and a second half step of evaporation.
            const double time = (step - 1) * time_step;
            evaporate(time, time + 0.5 * time_step);
            qmomkit::monte_carlo::PopulationBirthResult injection = qmomkit::monte_carlo::inject_population(
                samples, number_density, gqmom_1d_droplet_evaporation_with_mc::injection_rate * time_step, sample_injected_droplet,
                gqmom_1d_droplet_evaporation_with_mc::injection_seed + static_cast<unsigned long long>(step));
            if (!injection.ok())
            {
                throw std::runtime_error(injection.message);
            }
            samples = std::move(injection.ensemble);
            number_density = injection.number_density;
            evaporate(time + 0.5 * time_step, time + time_step);

            if (step % steps_per_output == 0 || step == step_count)
            {
                write_output(step * time_step);
            }
        }

        gqmom_1d_droplet_evaporation_with_mc::print_moments(std::cout, "Monte Carlo run", initial_moments, current_moments().values());
        std::cout << "Droplets evaporated per cm^3: " << evaporated << '\n';
        std::cout << "Samples: " << initial_sample_count << " -> " << samples.size() << '\n';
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
