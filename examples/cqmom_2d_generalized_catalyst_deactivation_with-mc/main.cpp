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

int main(int argc, char* argv[])
{
    // The driver runs once with each of generalized.qmom, generalized_first.qmom
    // and classical.qmom. generalized_first.qmom differs from generalized.qmom in
    // the conditioning order, and classical.qmom in the family of the coked
    // fraction and in the coked-fraction moments that family reads.
    if (argc != 2)
    {
        std::cerr << "Usage: " << argv[0] << " <path-to-configuration.qmom>\n";
        return 1;
    }
    const std::filesystem::path configuration_file = argv[1];
    const std::string run_name = configuration_file.stem().string();
    const int step_count = 100;
    const double time_step = 0.1;

    // The case and the output options come from the same file. A faulty file is
    // reported as a message naming the key and line.
    auto configured_case = qmomkit::config::load_cqmom_prepared(configuration_file);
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
    const qmomkit::OutputOptions output = std::move(configured_output).value();

    // Starting from the moments of the sample rather than from the configured
    // analytical moments makes the runs comparable, since all four begin from
    // the same finite population. The case keeps its hierarchy and settings.
    const std::optional<qmomkit::monte_carlo::TensorSampledInitialization> sampled =
        cqmom_2d_generalized_catalyst_deactivation_with_mc::sample_initial_distribution(configuration_file);
    if (!sampled)
    {
        return 1;
    }
    auto sampled_case = qmomkit::config::with_initial_moments(configured_case.value(), sampled->moments.moments);
    if (!sampled_case)
    {
        std::cerr << sampled_case.error() << '\n';
        return 1;
    }
    const qmomkit::CqmomPreparedCase cqmom_case = std::move(sampled_case).value();

    // The model, defined in physics.cpp, is the coking velocity, which moves the
    // nodes, and the removal source, which is evaluated on the nodes of the
    // quadrature.
    const qmomkit::PhaseSpaceVelocity velocity = cqmom_2d_generalized_catalyst_deactivation_with_mc::coking_velocity();
    const qmomkit::CqmomMomentSource source = cqmom_2d_generalized_catalyst_deactivation_with_mc::removal_source();
    const qmomkit::RawMomentRequest printed_moments = cqmom_2d_generalized_catalyst_deactivation_with_mc::printed_moments();

    try
    {
        // initial_state() throws when the sampled moments admit no quadrature, and
        // the writers throw when a file cannot be written.
        qmomkit::CqmomState state = cqmom_case.initial_state();
        const qmomkit::SelectedRawMomentResult initial_moments = qmomkit::reconstruct_raw_moments(state.quadrature(), printed_moments);
        if (!initial_moments.ok())
        {
            std::cerr << "Initial moment reconstruction failed: " << initial_moments.message << '\n';
            return 1;
        }

        std::optional<qmomkit::MomentWriter> moment_writer;
        std::optional<qmomkit::QuadratureWriter> quadrature_writer;
        if (output.write_moments || output.write_quadrature)
        {
            std::filesystem::create_directories(output.directory);
        }
        if (output.write_moments)
        {
            moment_writer.emplace(qmomkit::MomentWriter::for_cqmom(output.directory / ("moment_history_" + run_name + ".txt"), state, output));
        }
        if (output.write_quadrature)
        {
            quadrature_writer.emplace(qmomkit::QuadratureWriter::for_cqmom(output.directory / ("quadrature_history_" + run_name + ".txt"),
                                                                           state.hierarchy().number_of_dimensions()));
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
        for (int step = 1; step <= step_count; ++step)
        {
            // One Strang-split step: coking over half the step, removal over the
            // step, and coking over the other half.
            const double time = (step - 1) * time_step;
            qmomkit::CqmomPhaseSpaceEvolutionResult result = qmomkit::advance_cqmom_phase_space(state, time, time_step, velocity, source);
            if (!result.ok())
            {
                std::cerr << "CQMOM phase-space evolution failed: " << result.message << '\n';
                return 1;
            }
            state = std::move(result.state);

            if (step % steps_per_output == 0 || step == step_count)
            {
                write_output(step * time_step);
            }
        }

        const qmomkit::SelectedRawMomentResult final_moments = qmomkit::reconstruct_raw_moments(state.quadrature(), printed_moments);
        if (!final_moments.ok())
        {
            std::cerr << "Final moment reconstruction failed: " << final_moments.message << '\n';
            return 1;
        }
        cqmom_2d_generalized_catalyst_deactivation_with_mc::print_moments(std::cout, "QMOMKit run, " + run_name, initial_moments.values,
                                                                          final_moments.values);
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
