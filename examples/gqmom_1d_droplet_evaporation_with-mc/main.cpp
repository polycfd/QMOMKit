#include "physics.hpp"
#include "qmomkit/qmomkit.hpp"
#include "sampling.hpp"
#include "utilities.hpp"

#include <cmath>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char* argv[])
{
    // The driver runs once with generalized.qmom and once with classical.qmom,
    // which differ only in the QMOM family and in the moments that family reads.
    if (argc != 2)
    {
        std::cerr << "Usage: " << argv[0] << " <path-to-configuration.qmom>\n";
        return 1;
    }
    const std::filesystem::path configuration_file = argv[1];
    const std::string run_name = configuration_file.stem().string();
    const int step_count = 250;
    const double time_step = 0.02;

    // The case and the output options come from the same file. A faulty file is
    // reported as a message naming the key and line.
    auto configured_case = qmomkit::config::load_qmom(configuration_file);
    if (!configured_case)
    {
        std::cerr << configured_case.error() << '\n';
        return 1;
    }
    auto configured_output = qmomkit::config::load_output_options(configuration_file);
    if (!configured_output)
    {
        std::cerr << configured_output.error() << '\n';
        return 1;
    }
    qmomkit::QmomCase qmom_case = std::move(configured_case).value();
    const qmomkit::OutputOptions output = std::move(configured_output).value();

    // Starting from the moments of the sample rather than from the configured
    // analytical moments is what makes the runs comparable with the Monte Carlo
    // run: all begin from the same finite population. Only the moments of the
    // case are replaced; its node counts and options are kept.
    const std::optional<gqmom_1d_droplet_evaporation_with_mc::SamplingSetup> sampled =
        gqmom_1d_droplet_evaporation_with_mc::sample_initial_distribution(configuration_file);
    if (!sampled)
    {
        return 1;
    }
    qmom_case.moments = sampled->moments.moments;

    // The model is the velocity of the d^2 law and the moment source of the
    // spray, defined in physics.cpp.
    const qmomkit::PhaseSpaceVelocity velocity = gqmom_1d_droplet_evaporation_with_mc::evaporation_velocity();
    const qmomkit::QmomMomentSource source = gqmom_1d_droplet_evaporation_with_mc::injection_source();

    try
    {
        // initial_state() throws when the sampled moments admit no quadrature,
        // and the writers throw when a file cannot be written.
        qmomkit::QmomState state = qmom_case.initial_state();
        const std::vector<double> initial_moments = state.moment_values();

        std::optional<qmomkit::MomentWriter> moment_writer;
        std::optional<qmomkit::QuadratureWriter> quadrature_writer;
        if (output.write_moments || output.write_quadrature)
        {
            std::filesystem::create_directories(output.directory);
        }
        if (output.write_moments)
        {
            moment_writer.emplace(qmomkit::MomentWriter::for_qmom(output.directory / ("moment_history_" + run_name + ".txt"), state, output));
        }
        if (output.write_quadrature)
        {
            // The nodes removed at the boundary leave fewer nodes, so the writer
            // is sized for the most nodes the state can hold.
            quadrature_writer.emplace(
                qmomkit::QuadratureWriter::for_qmom(output.directory / ("quadrature_history_" + run_name + ".txt"), state.maximum_node_count()));
        }
        const auto write_output = [&](const double time)
        {
            if (moment_writer)
            {
                moment_writer->write(time, state, state.quadrature());
            }
            if (quadrature_writer)
            {
                quadrature_writer->write(time, state.quadrature());
            }
        };
        write_output(0.0);

        // Write every output interval of [output], and at the end without one.
        const int steps_per_output = output.interval ? static_cast<int>(std::lround(*output.interval / time_step)) : step_count;
        double evaporated = 0.0;
        for (int step = 1; step <= step_count; ++step)
        {
            // One Strang step: half a step of evaporation, the injection over the
            // whole step, and a second half step of evaporation. After each half
            // step, QMOMKit removes the nodes at or below the lower bound S = 0,
            // the droplets that evaporated completely, and reports their number
            // density.
            const double time = (step - 1) * time_step;
            qmomkit::QmomPhaseSpaceEvolutionResult result = qmomkit::advance_qmom_phase_space(state, time, time_step, velocity, source);
            if (!result.ok())
            {
                std::cerr << "QMOM phase-space evolution failed: " << result.message << '\n';
                return 1;
            }
            evaporated += result.diagnostics.removed_number_density;
            state = std::move(result.state);

            if (step % steps_per_output == 0 || step == step_count)
            {
                write_output(step * time_step);
            }
        }

        gqmom_1d_droplet_evaporation_with_mc::print_moments(std::cout, "QMOMKit run, " + run_name, initial_moments, state.moment_values());
        std::cout << "Droplets evaporated per cm^3: " << evaporated << '\n';
        if (moment_writer || quadrature_writer)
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
