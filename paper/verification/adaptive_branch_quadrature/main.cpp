#include "qmomkit/qmomkit.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

constexpr double initial_time = 0.0;
constexpr double final_time = 12.0;
constexpr double time_step = 0.002;
constexpr std::size_t size_dimension = 0;
constexpr std::size_t velocity_dimension = 1;
// Velocities relax toward the equilibrium velocity at the rate
// relaxation_rate * (reference_size / d)^2, so that the relaxation time grows
// with d^2, as for Stokes drag. A node at d = reference_size relaxes at
// relaxation_rate.
constexpr double relaxation_rate = 5.0;
constexpr double reference_size = 2.0;
constexpr double equilibrium_velocity = 0.5;
constexpr double pulse_start = 4.0;
constexpr double pulse_end = 4.05;
constexpr double source_rate = 20.0;
constexpr double velocity_displacement = 0.10;
// The initial velocity distribution N(1, 1) of the configuration files, from
// which the exact velocity moments of every size branch are computed.
constexpr double initial_velocity_mean = 1.0;
constexpr double initial_velocity_standard_deviation = 1.0;
// The source and the reduction of the velocity node count both preserve number
// density and mean velocity exactly, so their errors come only from the node
// advection, whose relative tolerance is 1e-12, and from round-off.
constexpr double number_density_tolerance = 1.0e-11;
constexpr double mean_tolerance = 1.0e-11;

struct Sample
{
    double time = 0.0;
    double number_density = 0.0;
    double mean_velocity = 0.0;
    std::size_t terminal_node_count = 0;
};

// The velocity branch of one size node: its size, number density, active
// velocity node count, and the velocity moments of its nodes divided by its
// number density (conditional moments), together with the magnitudes of the
// terms that form them.
struct Branch
{
    double size = 0.0;
    long double number_density = 0.0L;
    std::size_t velocity_node_count = 0;
    std::vector<long double> moments;
    std::vector<long double> moment_magnitudes;
};

// The errors of one branch with respect to the exact solution.
struct BranchSample
{
    double time = 0.0;
    std::size_t branch = 0;
    double size = 0.0;
    std::size_t velocity_node_count = 0;
    double number_density_error = 0.0;
    double mean_error = 0.0;
    double variance_error = 0.0;
    double moment_error = 0.0;
};

// The number of the time step that starts at the given time, for a time on a
// step boundary.
std::size_t step_number_at(const double time)
{
    return static_cast<std::size_t>(std::lround((time - initial_time) / time_step));
}

// The source is switched on for the whole of every time step that starts in
// [pulse_start, pulse_end). Both ends are step boundaries, so the source acts
// over exactly this interval, and every stage of such a step sees it. The steps
// are counted, so that rounding errors of the accumulated time cannot shift the
// pulse by a step. Switching the source on by the stage time instead would
// leave out the first stage of the first pulse step and the last stage of the
// last pulse step, where SSP-RK3 evaluates the source at the boundaries of the
// pulse.
bool source_pulse_active(const std::size_t step_number)
{
    return step_number >= step_number_at(pulse_start) && step_number < step_number_at(pulse_end);
}

double binomial_coefficient(const std::size_t n, const std::size_t k)
{
    const std::size_t reduced = std::min(k, n - k);
    double coefficient = 1.0;
    for (std::size_t factor = 1; factor <= reduced; ++factor)
    {
        coefficient *= static_cast<double>(n + 1 - factor);
        coefficient /= static_cast<double>(factor);
    }
    return coefficient;
}

double size_relaxation_rate(const double size)
{
    const double ratio = reference_size / size;
    return relaxation_rate * ratio * ratio;
}

qmomkit::PhaseSpaceVelocity velocity()
{
    // Velocities relax toward the equilibrium velocity; sizes do not move.
    return qmomkit::make_phase_space_velocity(
        [](double, const std::vector<double>& coordinates)
        {
            return std::vector<double>{0.0,
                                       -size_relaxation_rate(coordinates[size_dimension]) * (coordinates[velocity_dimension] - equilibrium_velocity)};
        });
}

// During the pulse, each velocity distribution is replaced at rate source_rate
// by the average of two copies of itself shifted by -velocity_displacement and
// +velocity_displacement. This injects velocity variance without changing the
// number density or the mean, so a collapsed velocity branch can regrow. The
// time loop sets pulse_active before every step.
qmomkit::CqmomMomentSource variance_injection_source(const bool& pulse_active)
{
    return [&pulse_active](double, const qmomkit::CqmomSourceContext& context)
    {
        std::vector<double> derivative(context.size(), 0.0);
        if (!pulse_active)
        {
            return qmomkit::CqmomMomentRate{std::move(derivative)};
        }

        for (std::size_t entry = 0; entry < context.size(); ++entry)
        {
            const qmomkit::MultiIndexView index = context.index(entry);
            double redistribution_change = 0.0;
            for (std::size_t displacement_order = 2; displacement_order <= index[velocity_dimension]; displacement_order += 2)
            {
                qmomkit::MultiIndex lower = index.to_multi_index();
                lower[velocity_dimension] -= displacement_order;
                redistribution_change += binomial_coefficient(index[velocity_dimension], displacement_order) *
                                         std::pow(velocity_displacement, static_cast<double>(displacement_order)) * context.moment(lower);
            }
            derivative[entry] = source_rate * redistribution_change;
        }
        return qmomkit::CqmomMomentRate{std::move(derivative)};
    };
}

// Exact moments E[(u - u_eq)^q], q = 0, ..., highest_order, of the velocity
// distribution of a branch with relaxation rate k, per unit number density.
// The size nodes do not move and the source acts on each velocity branch
// separately, so every branch evolves on its own. These central moments obey
//   d mu_q / dt = -q k mu_q + s(t) lambda sum_{r even >= 2} C(q, r) du^r mu_{q-r},
// with s(t) = 1 during the pulse and 0 otherwise. Without the source, mu_q
// decays as exp(-q k t). During the pulse, mu_q(t) is a sum of
// c_{q,j} exp(-j k (t - pulse_start)) over j = 0, ..., q, whose coefficients
// follow by matching the terms of each exponential.
class ExactBranchMoments
{
public:
    ExactBranchMoments(const double rate, const std::size_t highest_order) : rate_(rate), highest_order_(highest_order) {}

    [[nodiscard]] std::vector<long double> central_moments(const double time) const
    {
        std::vector<long double> moments = initial_moments();
        if (time <= pulse_start)
        {
            return relaxed(moments, time);
        }
        moments = relaxed(moments, pulse_start);
        if (time <= pulse_end)
        {
            return during_pulse(moments, time - pulse_start);
        }
        moments = during_pulse(moments, pulse_end - pulse_start);
        return relaxed(moments, time - pulse_end);
    }

private:
    [[nodiscard]] static long double binomial(const std::size_t n, const std::size_t k)
    {
        return static_cast<long double>(binomial_coefficient(n, k));
    }

    // Moments of u - u_eq ~ N(initial_velocity_mean - u_eq, sd^2).
    [[nodiscard]] std::vector<long double> initial_moments() const
    {
        const long double mean = static_cast<long double>(initial_velocity_mean) - static_cast<long double>(equilibrium_velocity);
        const long double deviation = initial_velocity_standard_deviation;
        std::vector<long double> moments(highest_order_ + 1, 0.0L);
        for (std::size_t q = 0; q <= highest_order_; ++q)
        {
            long double double_factorial = 1.0L; // (j - 1)!! for even j
            for (std::size_t j = 0; j <= q; j += 2)
            {
                if (j > 0)
                {
                    double_factorial *= static_cast<long double>(j - 1);
                }
                moments[q] += binomial(q, j) * std::pow(mean, static_cast<long double>(q - j)) * std::pow(deviation, static_cast<long double>(j)) *
                              double_factorial;
            }
        }
        return moments;
    }

    [[nodiscard]] std::vector<long double> relaxed(std::vector<long double> moments, const double duration) const
    {
        for (std::size_t q = 0; q <= highest_order_; ++q)
        {
            moments[q] *= std::exp(-static_cast<long double>(q) * rate_ * static_cast<long double>(duration));
        }
        return moments;
    }

    [[nodiscard]] std::vector<long double> during_pulse(const std::vector<long double>& start, const double duration) const
    {
        const long double lambda = source_rate;
        const long double displacement = velocity_displacement;
        std::vector<std::vector<long double>> coefficients(highest_order_ + 1, std::vector<long double>(highest_order_ + 1, 0.0L));
        for (std::size_t q = 0; q <= highest_order_; ++q)
        {
            long double transient = 0.0L;
            for (std::size_t j = 0; j < q; ++j)
            {
                long double forcing = 0.0L;
                for (std::size_t r = 2; r <= q - j; r += 2)
                {
                    forcing += binomial(q, r) * std::pow(displacement, static_cast<long double>(r)) * coefficients[q - r][j];
                }
                coefficients[q][j] = lambda * forcing / (static_cast<long double>(q - j) * rate_);
                transient += coefficients[q][j];
            }
            coefficients[q][q] = start[q] - transient;
        }

        std::vector<long double> moments(highest_order_ + 1, 0.0L);
        for (std::size_t q = 0; q <= highest_order_; ++q)
        {
            for (std::size_t j = 0; j <= q; ++j)
            {
                moments[q] += coefficients[q][j] * std::exp(-static_cast<long double>(j) * rate_ * static_cast<long double>(duration));
            }
        }
        return moments;
    }

    long double rate_ = 0.0L;
    std::size_t highest_order_ = 0;
};

// The total number density and mean velocity of the state, from its
// quadrature, written to the first CSV file; the number density is checked
// against its exact, constant value below. The terminal nodes are the active
// velocity nodes of all size branches.
Sample make_sample(const double time, const qmomkit::CqmomState& state)
{
    const qmomkit::RawMomentRequest request{{{0, 0}, {0, 1}}};
    const qmomkit::SelectedRawMomentResult moments = qmomkit::reconstruct_raw_moments(state.quadrature(), request);
    if (!moments.ok())
    {
        throw std::runtime_error("The velocity moment reconstruction failed: " + moments.message);
    }
    return Sample{time, moments.values[0], moments.values[1] / moments.values[0], state.quadrature().total_nodes()};
}

// The velocity branches of the state, ordered by size. The terminal nodes of a
// branch share the size abscissa of their size node.
std::vector<Branch> make_branches(const qmomkit::CqmomQuadrature& quadrature, const std::size_t highest_order)
{
    std::vector<Branch> branches;
    for (std::size_t node = 0; node < quadrature.total_nodes(); ++node)
    {
        const double size = quadrature.abscissas()[size_dimension][node];
        auto branch = std::find_if(branches.begin(), branches.end(), [size](const Branch& candidate) { return candidate.size == size; });
        if (branch == branches.end())
        {
            branches.push_back(
                Branch{size, 0.0L, 0, std::vector<long double>(highest_order + 1, 0.0L), std::vector<long double>(highest_order + 1, 0.0L)});
            branch = std::prev(branches.end());
        }
        const long double weight = quadrature.weights()[node];
        const long double velocity = quadrature.abscissas()[velocity_dimension][node];
        branch->number_density += weight;
        ++branch->velocity_node_count;
        long double power = 1.0L;
        for (std::size_t q = 0; q <= highest_order; ++q)
        {
            branch->moments[q] += weight * power;
            branch->moment_magnitudes[q] += weight * std::abs(power);
            power *= velocity;
        }
    }
    for (Branch& branch : branches)
    {
        for (std::size_t q = 0; q <= highest_order; ++q)
        {
            branch.moments[q] /= branch.number_density;
            branch.moment_magnitudes[q] /= branch.number_density;
        }
    }
    std::sort(branches.begin(), branches.end(), [](const Branch& left, const Branch& right) { return left.size < right.size; });
    return branches;
}

// Errors of the branches of the state against the exact solution: the number
// density of each branch against that of the initial quadrature, and the mean,
// the variance and the conditional velocity moments of orders 2 to
// highest_order against the exact moments of the branch. The moment errors are
// scaled by the magnitudes of the terms that form the moments.
std::vector<BranchSample> make_branch_samples(const double time, const std::vector<Branch>& branches, const std::vector<Branch>& initial_branches,
                                              const std::vector<ExactBranchMoments>& exact, const std::size_t highest_order)
{
    if (branches.size() != initial_branches.size())
    {
        throw std::runtime_error("The number of size branches changed.");
    }
    const long double equilibrium = equilibrium_velocity;
    std::vector<BranchSample> samples;
    for (std::size_t index = 0; index < branches.size(); ++index)
    {
        const Branch& branch = branches[index];
        const std::vector<long double> central = exact[index].central_moments(time);
        std::vector<long double> moments(highest_order + 1, 0.0L);
        for (std::size_t q = 0; q <= highest_order; ++q)
        {
            for (std::size_t s = 0; s <= q; ++s)
            {
                moments[q] +=
                    static_cast<long double>(binomial_coefficient(q, s)) * std::pow(equilibrium, static_cast<long double>(q - s)) * central[s];
            }
        }
        const long double exact_variance = central[2] - (central[1] * central[1]);
        const long double variance = branch.moments[2] - (branch.moments[1] * branch.moments[1]);

        long double moment_error = 0.0L;
        for (std::size_t q = 2; q <= highest_order; ++q)
        {
            moment_error = std::max(moment_error, std::abs(branch.moments[q] - moments[q]) / branch.moment_magnitudes[q]);
        }
        samples.push_back(BranchSample{time, index, branch.size, branch.velocity_node_count,
                                       static_cast<double>(std::abs(branch.number_density - initial_branches[index].number_density)),
                                       static_cast<double>(std::abs(branch.moments[1] - moments[1])),
                                       static_cast<double>(std::abs(variance - exact_variance)), static_cast<double>(moment_error)});
    }
    return samples;
}

void write_csv(const std::vector<Sample>& samples, const std::string& name)
{
    std::ofstream output(name + ".csv");
    if (!output)
    {
        throw std::runtime_error("Could not open " + name + ".csv for writing.");
    }
    output << "time,number_density,mean_velocity,terminal_nodes\n";
    output << std::scientific << std::setprecision(17);
    for (const Sample& sample : samples)
    {
        output << sample.time << ',' << sample.number_density << ',' << sample.mean_velocity << ',' << sample.terminal_node_count << '\n';
    }
}

void write_branch_csv(const std::vector<BranchSample>& samples, const std::string& name)
{
    std::ofstream output(name + "_branches.csv");
    if (!output)
    {
        throw std::runtime_error("Could not open " + name + "_branches.csv for writing.");
    }
    output << "time,branch,size,active_velocity_nodes,number_density_error,mean_velocity_error,variance_error,moment_error\n";
    output << std::scientific << std::setprecision(17);
    for (const BranchSample& sample : samples)
    {
        output << sample.time << ',' << sample.branch << ',' << sample.size << ',' << sample.velocity_node_count << ',' << sample.number_density_error
               << ',' << sample.mean_error << ',' << sample.variance_error << ',' << sample.moment_error << '\n';
    }
}

} // namespace

// Usage: qmomkit_paper_adaptive_branch_quadrature [configuration [output name]]
// Defaults: configuration.qmom and adaptive_branch_quadrature, which writes
// adaptive_branch_quadrature.csv and adaptive_branch_quadrature_branches.csv.
int main(int argc, char* argv[])
{
    try
    {
        const std::filesystem::path configuration_file = argc > 1 ? argv[1] : "configuration.qmom";
        const std::string output_name = argc > 2 ? argv[2] : "adaptive_branch_quadrature";
        auto configured_case = qmomkit::config::load_cqmom_prepared(configuration_file);
        if (!configured_case)
        {
            std::cerr << configured_case.error() << '\n';
            return 1;
        }
        auto configured_options = qmomkit::config::load_cqmom_phase_space_evolution_options(configuration_file);
        if (!configured_options)
        {
            std::cerr << configured_options.error() << '\n';
            return 1;
        }
        auto configured_output = qmomkit::config::load_output_options(configuration_file);
        if (!configured_output)
        {
            std::cerr << configured_output.error() << '\n';
            return 1;
        }
        const qmomkit::CqmomPreparedCase cqmom_case = std::move(configured_case).value();
        const qmomkit::CqmomPhaseSpaceEvolutionOptions options = std::move(configured_options).value();
        const qmomkit::OutputOptions output = std::move(configured_output).value();

        qmomkit::CqmomState state = cqmom_case.initial_state();
        // The velocity moments of orders 0 to 2N - 1 for the maximum velocity
        // node count N, which the CQMOM moment set contains.
        const std::size_t highest_order = (2 * state.hierarchy().maximum_node_counts()[velocity_dimension]) - 1;

        // The exact solution starts from the size nodes and weights of the
        // initial quadrature, which do not change.
        const std::vector<Branch> initial_branches = make_branches(state.quadrature(), highest_order);
        std::vector<ExactBranchMoments> exact;
        for (const Branch& branch : initial_branches)
        {
            exact.emplace_back(size_relaxation_rate(branch.size), highest_order);
        }

        const Sample initial_sample = make_sample(initial_time, state);
        std::vector<Sample> output_samples{initial_sample};
        std::vector<BranchSample> output_branch_samples = make_branch_samples(initial_time, initial_branches, initial_branches, exact, highest_order);
        const std::size_t branch_count = initial_branches.size();
        std::vector<std::size_t> initial_node_counts(branch_count);
        for (std::size_t index = 0; index < branch_count; ++index)
        {
            initial_node_counts[index] = initial_branches[index].velocity_node_count;
        }
        std::vector<std::size_t> minimum_node_counts = initial_node_counts;
        std::vector<std::size_t> maximum_node_counts_after_injection(branch_count, 0);
        double maximum_number_density_error = 0.0;
        double maximum_mean_error = 0.0;

        const qmomkit::PhaseSpaceVelocity advection_velocity = velocity();
        bool pulse_active = false;
        const qmomkit::CqmomMomentSource injection_source = variance_injection_source(pulse_active);
        const double output_interval = output.interval.value_or(final_time - initial_time);
        double time = initial_time;
        double next_output_time = initial_time + output_interval;
        for (std::size_t step_number = 0; time < final_time - 1.0e-12; ++step_number)
        {
            const double step = std::min(time_step, final_time - time);
            pulse_active = source_pulse_active(step_number);
            qmomkit::CqmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_cqmom_phase_space(state, time, step, advection_velocity, injection_source, options);
            if (!result.ok())
            {
                std::cerr << "CQMOM phase-space evolution failed in the step from t = " << time << ": " << result.message << '\n';
                return 1;
            }
            state = std::move(result.state);
            time = result.final_time;

            const Sample current = make_sample(time, state);
            const std::vector<BranchSample> current_branches =
                make_branch_samples(time, make_branches(state.quadrature(), highest_order), initial_branches, exact, highest_order);
            for (const BranchSample& branch : current_branches)
            {
                minimum_node_counts[branch.branch] = std::min(minimum_node_counts[branch.branch], branch.velocity_node_count);
                if (step_number >= step_number_at(pulse_start))
                {
                    maximum_node_counts_after_injection[branch.branch] =
                        std::max(maximum_node_counts_after_injection[branch.branch], branch.velocity_node_count);
                }
                maximum_mean_error = std::max(maximum_mean_error, branch.mean_error);
            }
            maximum_number_density_error = std::max(maximum_number_density_error, std::abs(current.number_density - initial_sample.number_density));

            if (time + 1.0e-12 >= next_output_time || time >= final_time - 1.0e-12)
            {
                output_samples.push_back(current);
                output_branch_samples.insert(output_branch_samples.end(), current_branches.begin(), current_branches.end());
                while (next_output_time <= time + 1.0e-12)
                {
                    next_output_time += output_interval;
                }
            }
        }

        write_csv(output_samples, output_name);
        write_branch_csv(output_branch_samples, output_name);

        // Every velocity branch must lose nodes as relaxation collapses it,
        // and regrow after the variance injection; the total number density
        // and the mean velocity of every branch must follow their exact values.
        bool lifecycle = true;
        for (std::size_t index = 0; index < branch_count; ++index)
        {
            const bool collapsed = minimum_node_counts[index] < initial_node_counts[index];
            const bool regrew = maximum_node_counts_after_injection[index] > minimum_node_counts[index];
            lifecycle = lifecycle && collapsed && regrew;
        }
        if (!lifecycle || maximum_number_density_error > number_density_tolerance || maximum_mean_error > mean_tolerance)
        {
            std::cerr << "The adaptive branch-specific lifecycle verification failed.\n";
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
