#include "qmomkit/moment_reconstruction.hpp"
#include "qmomkit/qmom.hpp"
#include "qmomkit/quadrature.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

constexpr long double reference_tolerance = 2.0e-12L;
constexpr double tolerance = 2.0e-8;

enum class Family
{
    legendre,
    laguerre,
    normal
};

struct ReferenceQuadrature
{
    std::vector<long double> nodes;
    std::vector<long double> weights;
};

struct ErrorMetrics
{
    double scaled_node = 0.0;
    double scaled_weight = 0.0;
    double scaled_moment = 0.0;
};

struct RunResult
{
    std::string family;
    std::size_t node_count = 0;
    std::string status;
    std::size_t active_node_count = 0;
    ErrorMetrics errors;
    double seconds_per_reconstruction = 0.0;
    bool passed = false;
};

const char* family_name(const Family family)
{
    switch (family)
    {
    case Family::legendre:
        return "legendre_unit_weight_minus1_to_1";
    case Family::laguerre:
        return "laguerre_alpha0_exp_minus_x";
    case Family::normal:
        return "hermite_probabilists_normalized_standard_normal";
    }
    return "unknown";
}

const char* status_name(const qmomkit::QmomStatus status)
{
    switch (status)
    {
    case qmomkit::QmomStatus::success:
        return "success";
    case qmomkit::QmomStatus::invalid_input:
        return "invalid_input";
    case qmomkit::QmomStatus::not_realizable:
        return "not_realizable";
    }
    return "unknown";
}

long double integer_power(const long double base, const std::size_t exponent)
{
    long double value = 1.0L;
    for (std::size_t power = 0; power < exponent; ++power)
    {
        value *= base;
    }
    return value;
}

std::vector<long double> analytical_moments(const Family family, const std::size_t moment_count)
{
    std::vector<long double> moments(moment_count, 0.0L);
    for (std::size_t order = 0; order < moment_count; ++order)
    {
        if (family == Family::legendre)
        {
            moments[order] = order % 2 == 0 ? 2.0L / static_cast<long double>(order + 1) : 0.0L;
        }
        else if (family == Family::laguerre)
        {
            long double factorial = 1.0L;
            for (std::size_t factor = 2; factor <= order; ++factor)
            {
                factorial *= static_cast<long double>(factor);
            }
            moments[order] = factorial;
        }
        else if (order % 2 == 0)
        {
            long double double_factorial = 1.0L;
            for (std::size_t factor = 1; factor < order; factor += 2)
            {
                double_factorial *= static_cast<long double>(factor);
            }
            moments[order] = double_factorial;
        }
    }
    return moments;
}

ReferenceQuadrature golub_welsch_reference(const Family family, const std::size_t node_count)
{
    // This case-local Golub--Welsch construction is the independent classical
    // reference; QMOMKit is used only after the input moments are formed.
    std::vector<std::vector<long double>> matrix(node_count, std::vector<long double>(node_count, 0.0L));
    long double mass = 1.0L;

    for (std::size_t row = 0; row < node_count; ++row)
    {
        if (family == Family::laguerre)
        {
            matrix[row][row] = 2.0L * static_cast<long double>(row) + 1.0L;
        }
    }
    if (family == Family::legendre)
    {
        mass = 2.0L;
    }

    for (std::size_t index = 1; index < node_count; ++index)
    {
        const long double i = static_cast<long double>(index);
        long double off_diagonal = 0.0L;
        if (family == Family::legendre)
        {
            off_diagonal = i / std::sqrt(4.0L * i * i - 1.0L);
        }
        else if (family == Family::laguerre)
        {
            off_diagonal = i;
        }
        else
        {
            off_diagonal = std::sqrt(i);
        }
        matrix[index - 1][index] = off_diagonal;
        matrix[index][index - 1] = off_diagonal;
    }

    std::vector<std::vector<long double>> eigenvectors(node_count, std::vector<long double>(node_count, 0.0L));
    for (std::size_t index = 0; index < node_count; ++index)
    {
        eigenvectors[index][index] = 1.0L;
    }

    const std::size_t maximum_iterations = 1000 * node_count * node_count;
    for (std::size_t iteration = 0; iteration < maximum_iterations; ++iteration)
    {
        std::size_t pivot_row = 0;
        std::size_t pivot_column = 0;
        long double maximum_off_diagonal = 0.0L;
        for (std::size_t row = 0; row < node_count; ++row)
        {
            for (std::size_t column = row + 1; column < node_count; ++column)
            {
                const long double candidate = std::abs(matrix[row][column]);
                if (candidate > maximum_off_diagonal)
                {
                    maximum_off_diagonal = candidate;
                    pivot_row = row;
                    pivot_column = column;
                }
            }
        }
        if (maximum_off_diagonal <= 1.0e-28L)
        {
            break;
        }
        if (iteration + 1 == maximum_iterations)
        {
            throw std::runtime_error("The case-local Golub--Welsch Jacobi eigensolver did not converge.");
        }

        const long double app = matrix[pivot_row][pivot_row];
        const long double aqq = matrix[pivot_column][pivot_column];
        const long double apq = matrix[pivot_row][pivot_column];
        const long double angle = 0.5L * std::atan2(2.0L * apq, aqq - app);
        const long double cosine = std::cos(angle);
        const long double sine = std::sin(angle);

        for (std::size_t row = 0; row < node_count; ++row)
        {
            if (row == pivot_row || row == pivot_column)
            {
                continue;
            }
            const long double arp = matrix[row][pivot_row];
            const long double arq = matrix[row][pivot_column];
            matrix[row][pivot_row] = cosine * arp - sine * arq;
            matrix[pivot_row][row] = matrix[row][pivot_row];
            matrix[row][pivot_column] = sine * arp + cosine * arq;
            matrix[pivot_column][row] = matrix[row][pivot_column];
        }
        matrix[pivot_row][pivot_row] = cosine * cosine * app - 2.0L * sine * cosine * apq + sine * sine * aqq;
        matrix[pivot_column][pivot_column] = sine * sine * app + 2.0L * sine * cosine * apq + cosine * cosine * aqq;
        matrix[pivot_row][pivot_column] = 0.0L;
        matrix[pivot_column][pivot_row] = 0.0L;

        for (std::size_t row = 0; row < node_count; ++row)
        {
            const long double vrp = eigenvectors[row][pivot_row];
            const long double vrq = eigenvectors[row][pivot_column];
            eigenvectors[row][pivot_row] = cosine * vrp - sine * vrq;
            eigenvectors[row][pivot_column] = sine * vrp + cosine * vrq;
        }
    }

    std::vector<std::pair<long double, long double>> rule;
    rule.reserve(node_count);
    for (std::size_t node = 0; node < node_count; ++node)
    {
        rule.emplace_back(matrix[node][node], mass * eigenvectors[0][node] * eigenvectors[0][node]);
    }
    std::sort(rule.begin(), rule.end(), [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });

    ReferenceQuadrature reference;
    reference.nodes.reserve(node_count);
    reference.weights.reserve(node_count);
    for (const auto& [node, weight] : rule)
    {
        reference.nodes.push_back(node);
        reference.weights.push_back(weight);
    }
    return reference;
}

std::vector<long double> moments_from_reference(const ReferenceQuadrature& reference, const std::size_t moment_count)
{
    std::vector<long double> moments(moment_count, 0.0L);
    for (std::size_t order = 0; order < moment_count; ++order)
    {
        for (std::size_t node = 0; node < reference.nodes.size(); ++node)
        {
            moments[order] += reference.weights[node] * integer_power(reference.nodes[node], order);
        }
    }
    return moments;
}

// The sum of the absolute terms w_i |x_i|^k of the reference rule. It is the
// magnitude a moment of order k is formed from, and its natural error scale: a
// relative perturbation of the nodes and weights changes the moment by a
// multiple of this sum, even where cancellation makes the moment itself small,
// as for the odd moments of a symmetric rule, which are zero.
long double absolute_moment_sum(const ReferenceQuadrature& reference, const std::size_t order)
{
    long double sum = 0.0L;
    for (std::size_t node = 0; node < reference.nodes.size(); ++node)
    {
        sum += std::abs(reference.weights[node] * integer_power(reference.nodes[node], order));
    }
    return sum;
}

void verify_reference(const Family family, const ReferenceQuadrature& reference, const std::vector<long double>& actual)
{
    // Exact family moments validate the independently constructed rule before
    // it supplies the raw moments to the reconstruction under study.
    const std::size_t moment_count = actual.size();
    const std::vector<long double> expected = analytical_moments(family, moment_count);
    for (std::size_t order = 0; order < moment_count; ++order)
    {
        // This check validates the long-double reference rule, not QMOMKit. The
        // floor of 1 only keeps the scale away from zero for the one-node rules
        // and is harmless here; the errors reported below use no floor.
        const long double scale = std::max({1.0L, std::abs(expected[order]), absolute_moment_sum(reference, order)});
        const long double scaled_error = std::abs(actual[order] - expected[order]) / scale;
        if (!std::isfinite(static_cast<double>(actual[order])) || scaled_error > reference_tolerance)
        {
            std::ostringstream message;
            message << "The case-local classical reference quadrature failed its analytical moment check for " << family_name(family) << " at order "
                    << order << ", scaled error " << std::scientific << std::setprecision(17) << static_cast<double>(scaled_error) << '.';
            throw std::runtime_error(message.str());
        }
    }
}

// Each error is scaled by the size of the reference rule it belongs to, so the
// metric does not change when the coordinate or the number density is rescaled.
// A zero scale, the single node at 0 of a one-node symmetric rule and its higher
// moments, leaves the absolute error.
void update_scaled_error(double& maximum_scaled, const double actual, const double expected, const long double scale)
{
    const double absolute = std::abs(actual - expected);
    maximum_scaled = std::max(maximum_scaled, scale > 0.0L ? absolute / static_cast<double>(scale) : absolute);
}

// Wall time of calls repeated in one run. The call returns whether the
// reconstruction succeeded.
template <typename Call> double seconds_for_calls(const Call& call, const std::size_t calls)
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    for (std::size_t repetition = 0; repetition < calls; ++repetition)
    {
        if (!call())
        {
            throw std::runtime_error("A timed reconstruction failed.");
        }
    }
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// Mean wall time of one call over ten runs. Each run repeats the call; the
// number of calls per run is doubled until a run takes at least 0.05 s, so that
// the resolution of the clock does not matter for fast calls.
template <typename Call> double mean_seconds_per_call(const Call& call)
{
    constexpr std::size_t run_count = 10;
    constexpr double minimum_run_seconds = 0.05;
    std::size_t calls = 1;
    while (seconds_for_calls(call, calls) < minimum_run_seconds)
    {
        calls *= 2;
    }
    double total_seconds = 0.0;
    for (std::size_t run = 0; run < run_count; ++run)
    {
        total_seconds += seconds_for_calls(call, calls);
    }
    return total_seconds / static_cast<double>(run_count * calls);
}

RunResult run_case(const Family family, const std::size_t node_count)
{
    const std::size_t moment_count = 2 * node_count;
    const ReferenceQuadrature reference = golub_welsch_reference(family, node_count);
    const std::vector<long double> reference_moments = moments_from_reference(reference, moment_count);
    verify_reference(family, reference, reference_moments);

    std::vector<double> input_moments;
    input_moments.reserve(moment_count);
    for (const long double moment : reference_moments)
    {
        input_moments.push_back(static_cast<double>(moment));
    }

    // Native QMOMKit inversion and raw-moment reconstruction begin here. The
    // inversion is fixed-count: the study compares every requested node.
    qmomkit::QmomOptions options;
    options.adaptive = false;
    const qmomkit::QmomResult reconstructed = qmomkit::compute_qmom(qmomkit::MomentSet{input_moments}, node_count, options);
    RunResult result;
    result.family = family_name(family);
    result.node_count = node_count;
    result.status = status_name(reconstructed.status);
    result.active_node_count = reconstructed.weights.size();
    if (!reconstructed.ok())
    {
        return result;
    }
    // Wall time of the same reconstruction, for the cost given in the paper.
    const qmomkit::MomentSet moment_set{input_moments};
    result.seconds_per_reconstruction = mean_seconds_per_call([&]() { return qmomkit::compute_qmom(moment_set, node_count, options).ok(); });

    std::vector<std::pair<double, double>> recovered_rule;
    recovered_rule.reserve(node_count);
    for (std::size_t node = 0; node < node_count; ++node)
    {
        recovered_rule.emplace_back(reconstructed.abscissas[node], reconstructed.weights[node]);
    }
    std::sort(recovered_rule.begin(), recovered_rule.end(), [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });

    // Nodes are scaled by the extent max_i |x_i| of the reference rule, weights
    // by its total weight m_0, and moments by sum_i w_i |x_i|^k.
    long double extent = 0.0L;
    long double total_weight = 0.0L;
    for (std::size_t node = 0; node < node_count; ++node)
    {
        extent = std::max(extent, std::abs(reference.nodes[node]));
        total_weight += reference.weights[node];
    }
    for (std::size_t node = 0; node < node_count; ++node)
    {
        update_scaled_error(result.errors.scaled_node, recovered_rule[node].first, static_cast<double>(reference.nodes[node]), extent);
        update_scaled_error(result.errors.scaled_weight, recovered_rule[node].second, static_cast<double>(reference.weights[node]), total_weight);
    }

    const qmomkit::Quadrature1D quadrature{reconstructed.abscissas, reconstructed.weights, qmomkit::QuadratureStatus::success, ""};
    const std::vector<double> reconstructed_moments = qmomkit::reconstruct_raw_moments(quadrature, moment_count);
    for (std::size_t order = 0; order < moment_count; ++order)
    {
        update_scaled_error(result.errors.scaled_moment, reconstructed_moments[order], static_cast<double>(reference_moments[order]),
                            absolute_moment_sum(reference, order));
    }

    result.passed = result.errors.scaled_node <= tolerance && result.errors.scaled_weight <= tolerance && result.errors.scaled_moment <= tolerance;
    return result;
}

void write_csv(const std::vector<RunResult>& results)
{
    std::ofstream output("quadrature_1d.csv");
    if (!output)
    {
        throw std::runtime_error("Could not open quadrature_1d.csv for writing.");
    }
    output << "family,node_count,status,active_node_count,max_scaled_node_error,max_scaled_weight_error,max_scaled_moment_error\n";
    output << std::scientific << std::setprecision(17);
    for (const RunResult& result : results)
    {
        output << result.family << ',' << result.node_count << ',' << result.status << ',' << result.active_node_count << ','
               << result.errors.scaled_node << ',' << result.errors.scaled_weight << ',' << result.errors.scaled_moment << '\n';
    }
}

void write_timing_csv(const std::vector<RunResult>& results)
{
    std::ofstream output("quadrature_1d_timing.csv");
    if (!output)
    {
        throw std::runtime_error("Could not open quadrature_1d_timing.csv for writing.");
    }
    output << "family,node_count,seconds_per_reconstruction\n";
    output << std::scientific << std::setprecision(3);
    for (const RunResult& result : results)
    {
        output << result.family << ',' << result.node_count << ',' << result.seconds_per_reconstruction << '\n';
    }
}

} // namespace

int main()
{
    try
    {
        std::vector<RunResult> results;
        for (const Family family : {Family::legendre, Family::laguerre, Family::normal})
        {
            for (std::size_t node_count = 1; node_count <= 10; ++node_count)
            {
                results.push_back(run_case(family, node_count));
            }
        }
        write_csv(results);
        write_timing_csv(results);

        const bool passed = std::all_of(results.begin(), results.end(), [](const RunResult& result) { return result.passed; });
        if (!passed)
        {
            std::cerr << "One or more classical quadrature reconstructions did not meet the verification criteria.\n";
            return 1;
        }
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
