#include "../verification/verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

using qmomkit::QmomFamily;

const std::vector<std::size_t> u_first{0, 1};
const std::vector<std::size_t> v_first{1, 0};

// The chyqmom coordinates u, phase-space dimension 0, and v, dimension 1.
qmomkit::PhaseSpaceHierarchy block_hierarchy(const std::vector<std::size_t>& order)
{
    qmomkit::HierarchyFamilies families;
    families.coordinates = {{QmomFamily::chyqmom}, {QmomFamily::chyqmom}};
    return {{2, 2}, order, families};
}

struct WeightedPoints
{
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
};

// Points whose child statistics take neither the limiter nor the projection,
// and points whose child statistics take the projection.
const WeightedPoints neither_branch{{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}};
const WeightedPoints projection{{0.125, 0.125, 0.125, 0.625}, {-1.0, -1.75, 3.0, 2.25}, {2.0, 3.0, 0.25, -0.75}};

// The raw moments of the points over the moment extents of the block, 5 in
// each coordinate.
qmomkit::RawMomentTensor moments_of(const WeightedPoints& points)
{
    const std::vector<std::size_t> extents{5, 5};
    std::vector<double> values(25, 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (std::size_t point = 0; point < points.weights.size(); ++point)
        {
            values[flat] +=
                points.weights[point] * std::pow(points.u[point], static_cast<int>(index[0])) * std::pow(points.v[point], static_cast<int>(index[1]));
        }
    }
    return {extents, values};
}

qmomkit::CqmomCase case_of(const std::vector<std::size_t>& order, const qmomkit::RawMomentTensor& moments, const bool adaptive = true)
{
    qmomkit::CqmomCase cqmom_case{qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(block_hierarchy(order)))};
    cqmom_case.qmom_options.adaptive = adaptive;
    return cqmom_case;
}

// The case of the given ten moments, in the order of the layout.
qmomkit::CqmomCase case_of_moments(const std::vector<std::size_t>& order, std::vector<double> values)
{
    return qmomkit::CqmomCase{qmomkit::CqmomMomentData{qmomkit::create_cqmom_moment_layout(block_hierarchy(order)), std::move(values)}};
}

// The constant rate that carries the moments of the state onto the target
// over a source step of 1.
qmomkit::CqmomMomentSource source_from_to(const qmomkit::CqmomState& state, const qmomkit::RawMomentTensor& target)
{
    return [state, target](double, const qmomkit::CqmomSourceContext& context)
    {
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            const qmomkit::MultiIndexView index = context.index(i);
            rate[i] = target.values[qmomkit::flatten_multi_index(index, target.extents)] - state.moment(index).value();
        }
        return qmomkit::CqmomMomentRate{rate};
    };
}

// Isotropic diffusion in velocity with coefficient D, d f / d t = D (d^2 f /
// d u^2 + d^2 f / d v^2), whose moments change as
// d M_{i,j} / d t = D (i (i - 1) M_{i-2,j} + j (j - 1) M_{i,j-2}).
qmomkit::CqmomMomentSource velocity_diffusion(const double diffusivity)
{
    return [diffusivity](double, const qmomkit::CqmomSourceContext& context)
    {
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            const qmomkit::MultiIndexView index = context.index(i);
            const std::size_t order_u = index[0];
            const std::size_t order_v = index[1];
            if (order_u >= 2)
            {
                rate[i] += diffusivity * static_cast<double>(order_u * (order_u - 1)) * context.moment(qmomkit::MultiIndex{order_u - 2, order_v});
            }
            if (order_v >= 2)
            {
                rate[i] += diffusivity * static_cast<double>(order_v * (order_v - 1)) * context.moment(qmomkit::MultiIndex{order_u, order_v - 2});
            }
        }
        return qmomkit::CqmomMomentRate{rate};
    };
}

// The ten moments of the block after diffusion with coefficient D over the
// time step, from the exact solution of their rates: M_{2,0} gains 2 D t M_{0,0},
// M_{3,0} gains 6 D t M_{1,0} and M_{4,0} gains 12 D t M_{2,0} + 12 D^2 t^2
// M_{0,0}, the same holds for v, and the other moments keep their values.
std::vector<double> diffused_moments(const qmomkit::MultiIndexTable& indices, const std::vector<double>& values, const double diffusivity,
                                     const double time_step)
{
    const auto value = [&indices, &values](const std::size_t order_u, const std::size_t order_v)
    {
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            if (indices[i] == qmomkit::MultiIndex{order_u, order_v})
            {
                return values[i];
            }
        }
        QMOMKIT_VERIFY_CHECK(false);
        return 0.0;
    };
    const double d = diffusivity * time_step;
    std::vector<double> diffused = values;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        const qmomkit::MultiIndexView index = indices[i];
        for (std::size_t axis = 0; axis < 2; ++axis)
        {
            const auto lower = [&](const std::size_t steps)
            { return axis == 0 ? value(index[0] - steps, index[1]) : value(index[0], index[1] - steps); };
            switch (index[axis])
            {
            case 2:
                diffused[i] += 2.0 * d * lower(2);
                break;
            case 3:
                diffused[i] += 6.0 * d * lower(2);
                break;
            case 4:
                diffused[i] += (12.0 * d * lower(2)) + (12.0 * d * d * lower(4));
                break;
            default:
                break;
            }
        }
    }
    return diffused;
}

// M_{i,j} of a quadrature.
double raw_moment(const std::vector<double>& weights, const std::vector<std::vector<double>>& abscissas, const std::size_t order_u,
                  const std::size_t order_v)
{
    double sum = 0.0;
    for (std::size_t node = 0; node < weights.size(); ++node)
    {
        sum += weights[node] * std::pow(abscissas[0][node], static_cast<int>(order_u)) * std::pow(abscissas[1][node], static_cast<int>(order_v));
    }
    return sum;
}

void check_identical(const qmomkit::CqmomResult& actual, const qmomkit::CqmomResult& expected)
{
    QMOMKIT_VERIFY_CHECK(actual.status == expected.status);
    QMOMKIT_VERIFY_CHECK(actual.message == expected.message);
    QMOMKIT_VERIFY_CHECK(actual.quadrature.weights() == expected.quadrature.weights());
    QMOMKIT_VERIFY_CHECK(actual.quadrature.abscissas() == expected.quadrature.abscissas());
    QMOMKIT_VERIFY_CHECK(actual.quadrature.terminal_paths() == expected.quadrature.terminal_paths());
}

void check_same_counts(const qmomkit::CqmomState& actual, const qmomkit::CqmomState& expected)
{
    QMOMKIT_VERIFY_CHECK(actual.active_branch_counts().size() == expected.active_branch_counts().size());
    for (std::size_t branch = 0; branch < expected.active_branch_counts().size(); ++branch)
    {
        const qmomkit::CqmomActiveBranchCount& lhs = actual.active_branch_counts()[branch];
        const qmomkit::CqmomActiveBranchCount& rhs = expected.active_branch_counts()[branch];
        QMOMKIT_VERIFY_CHECK(lhs.conditioning_level == rhs.conditioning_level && lhs.parent_path == rhs.parent_path &&
                             lhs.configured_node_count == rhs.configured_node_count && lhs.active_node_count == rhs.active_node_count &&
                             lhs.base_node_count == rhs.base_node_count);
    }
}

void check_identical(const qmomkit::CqmomState& actual, const qmomkit::CqmomState& expected)
{
    QMOMKIT_VERIFY_CHECK(actual.moment_values() == expected.moment_values());
    QMOMKIT_VERIFY_CHECK(actual.quadrature().weights() == expected.quadrature().weights());
    QMOMKIT_VERIFY_CHECK(actual.quadrature().abscissas() == expected.quadrature().abscissas());
    check_same_counts(actual, expected);
}

void test_first_level_failure_propagates_as_qmom_failed()
{
    // Moments of points with negative weights have M_{0,0} < 0, so the
    // three-node rule of the first coordinate fails. The failure reaches
    // compute_cqmom, state_candidate and the post-source reconstruction of a
    // source step as qmom_failed in the first coordinate in conditioning order.
    WeightedPoints negative = neither_branch;
    for (double& weight : negative.weights)
    {
        weight = -weight;
    }
    const qmomkit::RawMomentTensor failing = moments_of(negative);
    for (const std::vector<std::size_t>& order : {u_first, v_first})
    {
        const qmomkit::CqmomResult failed = qmomkit::compute_cqmom(case_of(order, failing));
        QMOMKIT_VERIFY_CHECK(failed.status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(failed.failed_phase_space_dimension == order[0]);
        QMOMKIT_VERIFY_CHECK(!failed.message.empty());

        const qmomkit::CqmomPreparedCase prepared_case{case_of(order, moments_of(neither_branch))};
        const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(case_of(order, failing).moments);
        QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::reconstruction_failed);
        QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(candidate.message == failed.message);

        const qmomkit::CqmomState state = prepared_case.initial_state();
        const qmomkit::CqmomPhaseSpaceEvolutionResult evolved = qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, source_from_to(state, failing));
        QMOMKIT_VERIFY_CHECK(evolved.status == qmomkit::PhaseSpaceEvolutionStatus::inversion_failed);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.failed_stage == qmomkit::PhaseSpaceEvolutionStage::post_source_inversion);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.post_source_cqmom_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(evolved.state.moment_values() == state.moment_values());
    }
}

void test_fixed_mode_is_refused_by_every_workflow()
{
    // A branch of a chyqmom coordinate holds one to three nodes, so fixed node
    // counts are invalid input for compute_cqmom and state_candidate, and
    // initial_state throws with the same message.
    const std::string message = "The chyqmom family requires adaptive node counts.";
    const qmomkit::CqmomCase fixed_case = case_of(u_first, moments_of(neither_branch), false);
    const qmomkit::CqmomResult open_result = qmomkit::compute_cqmom(fixed_case);
    QMOMKIT_VERIFY_CHECK(open_result.status == qmomkit::CqmomStatus::invalid_input && open_result.message == message);

    const qmomkit::CqmomPreparedCase prepared_case{fixed_case};
    const qmomkit::CqmomResult prepared_result = qmomkit::compute_cqmom(prepared_case);
    QMOMKIT_VERIFY_CHECK(prepared_result.status == qmomkit::CqmomStatus::invalid_input && prepared_result.message == message);

    const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(fixed_case.moments);
    QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::invalid_input);
    QMOMKIT_VERIFY_CHECK(candidate.message == message);

    for (const auto& initial_state :
         {std::function<void()>([&] { (void)fixed_case.initial_state(); }), std::function<void()>([&] { (void)prepared_case.initial_state(); })})
    {
        bool threw = false;
        try
        {
            initial_state();
        }
        catch (const std::runtime_error& error)
        {
            threw = true;
            QMOMKIT_VERIFY_CHECK(std::string(error.what()) == "CQMOM initial state quadrature reconstruction failed: " + message);
        }
        QMOMKIT_VERIFY_CHECK(threw);
    }
}

void test_strang_step_matches_the_split_step_built_by_hand()
{
    // Drag toward the carrier velocity (U, V) with relaxation time tau moves
    // a node as u(t) = U + (u(0) - U) exp(-t / tau), and v likewise. A Strang
    // step advects the nodes over half the time step, advances the ten moments
    // of the advected nodes with the diffusion source over the time step,
    // reconstructs the block from them and advects its nodes over the other
    // half. The same step built by hand from the exact drag and the exact
    // change of the moments must agree to 1e-10, which covers the relative
    // tolerance 1e-12 of the node integrator after the reconstruction, with
    // the largest error observed 9e-13. SSP-RK3 integrates the source exactly,
    // since the moments are at most quadratic in time. The case records at
    // diagnostic level basic, so that the record of the first level of the
    // post-source reconstruction reports whether the projection acted, as it
    // does for the projection points.
    const double carrier_u = 0.25;
    const double carrier_v = -0.5;
    const double relaxation_time = 0.5;
    const double diffusivity = 0.05;
    const double time_step = 0.1;
    const auto drag = [&](const double coordinate, const double carrier, const double duration)
    { return carrier + ((coordinate - carrier) * std::exp(-duration / relaxation_time)); };
    const qmomkit::PhaseSpaceVelocity velocity =
        [&](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t entry = 0; entry < coordinates.size(); ++entry)
        {
            const double carrier = entry % dimensions == 0 ? carrier_u : carrier_v;
            velocities[entry] = (carrier - coordinates[entry]) / relaxation_time;
        }
    };
    qmomkit::CqmomPhaseSpaceEvolutionOptions options;
    options.node_options.adaptive_options.relative_tolerance = 1.0e-12;
    options.node_options.adaptive_options.absolute_tolerance = 1.0e-14;
    constexpr double tolerance = 1.0e-10;

    for (const WeightedPoints* points : {&neither_branch, &projection})
    {
        for (const std::vector<std::size_t>& order : {u_first, v_first})
        {
            qmomkit::CqmomCase cqmom_case = case_of(order, moments_of(*points));
            cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
            const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
            const qmomkit::CqmomState state = prepared_case.initial_state();
            const qmomkit::CqmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_cqmom_phase_space(state, 0.0, time_step, velocity, velocity_diffusion(diffusivity), options);
            QMOMKIT_VERIFY_CHECK(result.ok());

            // The first half of the drag and the moments of the moved nodes.
            const qmomkit::CqmomQuadrature& initial = state.quadrature();
            std::vector<std::vector<double>> moved = initial.abscissas();
            for (std::size_t node = 0; node < initial.weights().size(); ++node)
            {
                moved[0][node] = drag(moved[0][node], carrier_u, 0.5 * time_step);
                moved[1][node] = drag(moved[1][node], carrier_v, 0.5 * time_step);
            }
            const qmomkit::MultiIndexTable indices = qmomkit::create_cqmom_moment_layout(block_hierarchy(order)).required_indices;
            std::vector<double> advected(indices.size(), 0.0);
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                advected[i] = raw_moment(initial.weights(), moved, indices[i][0], indices[i][1]);
            }

            // The source over the time step and the reconstruction of the block.
            const qmomkit::CqmomCase post_source_case = case_of_moments(order, diffused_moments(indices, advected, diffusivity, time_step));
            const qmomkit::CqmomResult post_source = qmomkit::compute_cqmom(post_source_case);
            QMOMKIT_VERIFY_CHECK(post_source.ok());
            const std::vector<qmomkit::CqmomDiagnostics>& records = result.diagnostics.post_source_cqmom_diagnostics;
            QMOMKIT_VERIFY_CHECK(!records.empty() && records.front().conditioning_level == 0);
            QMOMKIT_VERIFY_CHECK(records.front().chyqmom_projected == (points == &projection));

            // The second half of the drag.
            const qmomkit::CqmomQuadrature& actual = result.state.quadrature();
            const std::vector<double>& weights = post_source.quadrature.weights();
            QMOMKIT_VERIFY_CHECK(actual.weights().size() == weights.size());
            QMOMKIT_VERIFY_CHECK(actual.terminal_paths() == post_source.quadrature.terminal_paths());
            std::vector<std::vector<double>> expected = post_source.quadrature.abscissas();
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                expected[0][node] = drag(expected[0][node], carrier_u, 0.5 * time_step);
                expected[1][node] = drag(expected[1][node], carrier_v, 0.5 * time_step);
                QMOMKIT_VERIFY_NEAR(actual.weights()[node], weights[node], tolerance);
                QMOMKIT_VERIFY_NEAR(actual.abscissas()[0][node], expected[0][node], tolerance);
                QMOMKIT_VERIFY_NEAR(actual.abscissas()[1][node], expected[1][node], tolerance);
            }
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                const double moment = raw_moment(weights, expected, indices[i][0], indices[i][1]);
                QMOMKIT_VERIFY_NEAR(result.state.moment_values()[i], moment, tolerance * (1.0 + std::abs(moment)));
            }
            check_same_counts(result.state, qmomkit::CqmomPreparedCase{post_source_case}.initial_state());
        }
    }
}

void test_block_node_counts_are_not_limited_by_growth()
{
    // A state of two weighted points holds two nodes at the root and one at
    // each child. Within one source step, diffusion with D t = 1 makes the
    // moments interior and keeps the child statistics off eta = 1 + q^2, which
    // the projection still puts them on for D t up to about 0.46 with u first
    // and 0.40 with v first. The block then holds three nodes at the root and
    // at each child, as the reconstruction of the post-source moments does, so
    // each child grows from one node to three. A classical branch would grow by
    // at most one node per source step.
    const WeightedPoints two_points{{0.375, 0.625}, {-1.0, 1.5}, {2.0, -0.75}};
    const double diffusivity = 1.0;
    const double time_step = 1.0;
    for (const std::vector<std::size_t>& order : {u_first, v_first})
    {
        const qmomkit::CqmomPreparedCase prepared_case{case_of(order, moments_of(two_points))};
        const qmomkit::CqmomState state = prepared_case.initial_state();
        const std::vector<qmomkit::CqmomActiveBranchCount>& before = state.active_branch_counts();
        QMOMKIT_VERIFY_CHECK(before.size() == 3);
        QMOMKIT_VERIFY_CHECK(before[0].active_node_count == 2 && before[1].active_node_count == 1 && before[2].active_node_count == 1);

        const qmomkit::CqmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_cqmom_moment_source(state, 0.0, time_step, velocity_diffusion(diffusivity));
        QMOMKIT_VERIFY_CHECK(result.ok());
        const std::vector<qmomkit::CqmomActiveBranchCount>& after = result.state.active_branch_counts();
        QMOMKIT_VERIFY_CHECK(after.size() == 4);
        QMOMKIT_VERIFY_CHECK(
            std::all_of(after.begin(), after.end(), [](const qmomkit::CqmomActiveBranchCount& count) { return count.active_node_count == 3; }));

        const qmomkit::CqmomCase post_source_case =
            case_of_moments(order, diffused_moments(qmomkit::create_cqmom_moment_layout(block_hierarchy(order)).required_indices,
                                                    state.moment_values(), diffusivity, time_step));
        check_same_counts(result.state, qmomkit::CqmomPreparedCase{post_source_case}.initial_state());
    }
}

void test_open_and_prepared_cases_agree_for_chyqmom_coordinates()
{
    for (const std::vector<std::size_t>& order : {u_first, v_first})
    {
        const qmomkit::CqmomCase cqmom_case = case_of(order, moments_of(neither_branch));
        const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
        const qmomkit::CqmomResult open = qmomkit::compute_cqmom(cqmom_case);
        QMOMKIT_VERIFY_CHECK(open.ok() && open.quadrature.total_nodes() == 9);
        check_identical(qmomkit::compute_cqmom(prepared_case), open);
        check_identical(prepared_case.initial_state(), cqmom_case.initial_state());
    }
}

// The chyqmom coordinates u, v and w, phase-space dimensions 0, 1 and 2.
qmomkit::PhaseSpaceHierarchy three_coordinate_hierarchy(const std::vector<std::size_t>& order)
{
    qmomkit::HierarchyFamilies families;
    families.coordinates = {{QmomFamily::chyqmom}, {QmomFamily::chyqmom}, {QmomFamily::chyqmom}};
    return {{2, 2, 2}, order, families};
}

struct ThreeCoordinatePoints
{
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
    std::vector<double> w;
};

// Points of the verification case chyqmom_pair_statistics whose statistics take
// no branch in the conditioning order u, v, w, and points whose statistics of
// v are projected in that order.
const ThreeCoordinatePoints three_coordinates_without_branch{
    {0.625, 1.0, 0.375, 0.875, 1.0}, {-1.75, 2.25, 3.0, -2.0, -2.25}, {3.0, 1.0, -0.75, 0.5, -2.25}, {3.0, -3.0, 0.5, -0.75, -1.0}};
const ThreeCoordinatePoints three_coordinates_with_projection{{0.625, 1.0, 0.125, 1.0, 1.0, 0.5},
                                                              {2.5, -1.25, 0.5, -1.5, -1.25, 2.75},
                                                              {-2.25, 0.5, -0.5, -2.0, 0.0, -1.5},
                                                              {1.75, 2.75, -1.0, 1.0, -3.0, 1.75}};

// The raw moments of the points over the moment extents of three chyqmom
// coordinates, 5 in each coordinate.
qmomkit::RawMomentTensor moments_of(const ThreeCoordinatePoints& points)
{
    const std::vector<std::size_t> extents{5, 5, 5};
    std::vector<double> values(125, 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (std::size_t point = 0; point < points.weights.size(); ++point)
        {
            values[flat] += points.weights[point] * std::pow(points.u[point], static_cast<int>(index[0])) *
                            std::pow(points.v[point], static_cast<int>(index[1])) * std::pow(points.w[point], static_cast<int>(index[2]));
        }
    }
    return {extents, values};
}

qmomkit::CqmomCase three_coordinate_case(const std::vector<std::size_t>& order, const qmomkit::RawMomentTensor& moments, const bool adaptive = true)
{
    qmomkit::CqmomCase cqmom_case{qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(three_coordinate_hierarchy(order)))};
    cqmom_case.qmom_options.adaptive = adaptive;
    return cqmom_case;
}

// The case of the given sixteen moments, in the order of the layout.
qmomkit::CqmomCase three_coordinate_case_of_moments(const std::vector<std::size_t>& order, std::vector<double> values)
{
    return qmomkit::CqmomCase{qmomkit::CqmomMomentData{qmomkit::create_cqmom_moment_layout(three_coordinate_hierarchy(order)), std::move(values)}};
}

// Isotropic diffusion in velocity with coefficient D in three coordinates,
// whose moments change as d M_e / d t = D sum_d e_d (e_d - 1) M_{e - 2 e_d}.
qmomkit::CqmomMomentSource three_coordinate_velocity_diffusion(const double diffusivity)
{
    return [diffusivity](double, const qmomkit::CqmomSourceContext& context)
    {
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            const qmomkit::MultiIndexView index = context.index(i);
            for (std::size_t axis = 0; axis < 3; ++axis)
            {
                if (index[axis] >= 2)
                {
                    qmomkit::MultiIndex lower{index[0], index[1], index[2]};
                    lower[axis] -= 2;
                    rate[i] += diffusivity * static_cast<double>(index[axis] * (index[axis] - 1)) * context.moment(lower);
                }
            }
        }
        return qmomkit::CqmomMomentRate{rate};
    };
}

// The sixteen moments after diffusion with coefficient D over the time step,
// from the exact solution of their rates, as diffused_moments gives them for
// two coordinates. The cross moments keep their values.
std::vector<double> three_coordinate_diffused_moments(const qmomkit::MultiIndexTable& indices, const std::vector<double>& values,
                                                      const double diffusivity, const double time_step)
{
    const auto value = [&indices, &values](const qmomkit::MultiIndex& index)
    {
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            if (indices[i] == index)
            {
                return values[i];
            }
        }
        QMOMKIT_VERIFY_CHECK(false);
        return 0.0;
    };
    const double d = diffusivity * time_step;
    std::vector<double> diffused = values;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        const qmomkit::MultiIndexView index = indices[i];
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            const auto lower = [&](const std::size_t steps)
            {
                qmomkit::MultiIndex lowered{index[0], index[1], index[2]};
                lowered[axis] -= steps;
                return value(lowered);
            };
            switch (index[axis])
            {
            case 2:
                diffused[i] += 2.0 * d * lower(2);
                break;
            case 3:
                diffused[i] += 6.0 * d * lower(2);
                break;
            case 4:
                diffused[i] += (12.0 * d * lower(2)) + (12.0 * d * d * lower(4));
                break;
            default:
                break;
            }
        }
    }
    return diffused;
}

// M_{i,j,k} of a quadrature.
double raw_moment(const std::vector<double>& weights, const std::vector<std::vector<double>>& abscissas, const qmomkit::MultiIndexView index)
{
    double sum = 0.0;
    for (std::size_t node = 0; node < weights.size(); ++node)
    {
        double contribution = weights[node];
        for (std::size_t axis = 0; axis < abscissas.size(); ++axis)
        {
            contribution *= std::pow(abscissas[axis][node], static_cast<int>(index[axis]));
        }
        sum += contribution;
    }
    return sum;
}

void test_three_coordinate_first_level_failure_propagates_as_qmom_failed()
{
    // Moments of points with negative weights have M_{0,0,0} < 0, so the
    // three-node rule of the first coordinate fails. In every conditioning
    // order, the failure reaches compute_cqmom, state_candidate and the
    // post-source reconstruction of a source step as qmom_failed in the first
    // coordinate.
    ThreeCoordinatePoints negative = three_coordinates_without_branch;
    for (double& weight : negative.weights)
    {
        weight = -weight;
    }
    const qmomkit::RawMomentTensor failing = moments_of(negative);
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::CqmomResult failed = qmomkit::compute_cqmom(three_coordinate_case(order, failing));
        QMOMKIT_VERIFY_CHECK(failed.status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(failed.failed_phase_space_dimension == order[0]);
        QMOMKIT_VERIFY_CHECK(!failed.message.empty());

        const qmomkit::CqmomPreparedCase prepared_case{three_coordinate_case(order, moments_of(three_coordinates_without_branch))};
        const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(three_coordinate_case(order, failing).moments);
        QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::reconstruction_failed);
        QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(candidate.message == failed.message);

        const qmomkit::CqmomState state = prepared_case.initial_state();
        const qmomkit::CqmomPhaseSpaceEvolutionResult evolved = qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, source_from_to(state, failing));
        QMOMKIT_VERIFY_CHECK(evolved.status == qmomkit::PhaseSpaceEvolutionStatus::inversion_failed);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.failed_stage == qmomkit::PhaseSpaceEvolutionStage::post_source_inversion);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.post_source_cqmom_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(evolved.state.moment_values() == state.moment_values());
    } while (std::next_permutation(order.begin(), order.end()));
}

void test_fixed_mode_of_three_coordinates_is_refused_by_every_workflow()
{
    // As for two chyqmom coordinates, fixed node counts are invalid input for
    // compute_cqmom and state_candidate, and initial_state throws with the same
    // message.
    const std::string message = "The chyqmom family requires adaptive node counts.";
    const qmomkit::CqmomCase fixed_case = three_coordinate_case({0, 1, 2}, moments_of(three_coordinates_without_branch), false);
    const qmomkit::CqmomResult open_result = qmomkit::compute_cqmom(fixed_case);
    QMOMKIT_VERIFY_CHECK(open_result.status == qmomkit::CqmomStatus::invalid_input && open_result.message == message);

    const qmomkit::CqmomPreparedCase prepared_case{fixed_case};
    const qmomkit::CqmomResult prepared_result = qmomkit::compute_cqmom(prepared_case);
    QMOMKIT_VERIFY_CHECK(prepared_result.status == qmomkit::CqmomStatus::invalid_input && prepared_result.message == message);

    const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(fixed_case.moments);
    QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::invalid_input);
    QMOMKIT_VERIFY_CHECK(candidate.message == message);

    for (const auto& initial_state :
         {std::function<void()>([&] { (void)fixed_case.initial_state(); }), std::function<void()>([&] { (void)prepared_case.initial_state(); })})
    {
        bool threw = false;
        try
        {
            initial_state();
        }
        catch (const std::runtime_error& error)
        {
            threw = true;
            QMOMKIT_VERIFY_CHECK(std::string(error.what()) == "CQMOM initial state quadrature reconstruction failed: " + message);
        }
        QMOMKIT_VERIFY_CHECK(threw);
    }
}

void test_strang_step_of_three_coordinates_matches_the_split_step_built_by_hand()
{
    // Drag toward the carrier velocity (U, V, W) with relaxation time tau moves
    // a node as u(t) = U + (u(0) - U) exp(-t / tau), and v and w likewise. A
    // Strang step advects the nodes over half the time step, advances the
    // sixteen moments of the advected nodes with the diffusion source over the
    // time step, reconstructs from them and advects the nodes over the other
    // half. The same step built by hand from the exact drag and the exact
    // change of the moments must agree to 1e-10 in every conditioning order,
    // as for two chyqmom coordinates, with the largest error observed 2e-12.
    // The records of the post-source reconstruction report the flags of the
    // reconstruction built by hand. Two of the twelve combinations of points
    // and orders take a projection there, so that the flags are not all false.
    // The diffusion moves the statistics off the projection in the other
    // combinations, including those in which the points project before the
    // step.
    const std::vector<double> carriers{0.25, -0.5, 0.75};
    const double relaxation_time = 0.5;
    const double diffusivity = 0.05;
    const double time_step = 0.1;
    const auto drag = [&](const double coordinate, const double carrier, const double duration)
    { return carrier + ((coordinate - carrier) * std::exp(-duration / relaxation_time)); };
    const qmomkit::PhaseSpaceVelocity velocity =
        [&](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t entry = 0; entry < coordinates.size(); ++entry)
        {
            velocities[entry] = (carriers[entry % dimensions] - coordinates[entry]) / relaxation_time;
        }
    };
    qmomkit::CqmomPhaseSpaceEvolutionOptions options;
    options.node_options.adaptive_options.relative_tolerance = 1.0e-12;
    options.node_options.adaptive_options.absolute_tolerance = 1.0e-14;
    constexpr double tolerance = 1.0e-10;

    std::size_t projected = 0;
    for (const ThreeCoordinatePoints* points : {&three_coordinates_without_branch, &three_coordinates_with_projection})
    {
        std::vector<std::size_t> order{0, 1, 2};
        do
        {
            qmomkit::CqmomCase cqmom_case = three_coordinate_case(order, moments_of(*points));
            cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
            const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
            const qmomkit::CqmomState state = prepared_case.initial_state();
            const qmomkit::CqmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_cqmom_phase_space(state, 0.0, time_step, velocity, three_coordinate_velocity_diffusion(diffusivity), options);
            QMOMKIT_VERIFY_CHECK(result.ok());

            // The first half of the drag and the moments of the moved nodes.
            const qmomkit::CqmomQuadrature& initial = state.quadrature();
            std::vector<std::vector<double>> moved = initial.abscissas();
            for (std::size_t node = 0; node < initial.weights().size(); ++node)
            {
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    moved[axis][node] = drag(moved[axis][node], carriers[axis], 0.5 * time_step);
                }
            }
            const qmomkit::MultiIndexTable indices = qmomkit::create_cqmom_moment_layout(three_coordinate_hierarchy(order)).required_indices;
            std::vector<double> advected(indices.size(), 0.0);
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                advected[i] = raw_moment(initial.weights(), moved, indices[i]);
            }

            // The source over the time step and the reconstruction.
            qmomkit::CqmomCase post_source_case =
                three_coordinate_case_of_moments(order, three_coordinate_diffused_moments(indices, advected, diffusivity, time_step));
            post_source_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
            const qmomkit::CqmomResult post_source = qmomkit::compute_cqmom(post_source_case);
            QMOMKIT_VERIFY_CHECK(post_source.ok());
            const std::vector<qmomkit::CqmomDiagnostics>& records = result.diagnostics.post_source_cqmom_diagnostics;
            QMOMKIT_VERIFY_CHECK(records.size() == post_source.diagnostics.size());
            for (std::size_t record = 0; record < records.size(); ++record)
            {
                const qmomkit::CqmomDiagnostics& actual = records[record];
                const qmomkit::CqmomDiagnostics& expected = post_source.diagnostics[record];
                QMOMKIT_VERIFY_CHECK(actual.conditioning_level == expected.conditioning_level);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_limited == expected.chyqmom_limited && actual.chyqmom_projected == expected.chyqmom_projected);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_third_limited == expected.chyqmom_third_limited &&
                                     actual.chyqmom_third_projected == expected.chyqmom_third_projected);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_correlation_limited == expected.chyqmom_correlation_limited);
            }
            projected += (records.front().chyqmom_projected || records.front().chyqmom_third_projected) ? 1 : 0;

            // The second half of the drag.
            const qmomkit::CqmomQuadrature& actual = result.state.quadrature();
            const std::vector<double>& weights = post_source.quadrature.weights();
            QMOMKIT_VERIFY_CHECK(actual.weights().size() == weights.size());
            QMOMKIT_VERIFY_CHECK(actual.terminal_paths() == post_source.quadrature.terminal_paths());
            std::vector<std::vector<double>> expected = post_source.quadrature.abscissas();
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                QMOMKIT_VERIFY_NEAR(actual.weights()[node], weights[node], tolerance);
                for (std::size_t axis = 0; axis < 3; ++axis)
                {
                    expected[axis][node] = drag(expected[axis][node], carriers[axis], 0.5 * time_step);
                    QMOMKIT_VERIFY_NEAR(actual.abscissas()[axis][node], expected[axis][node], tolerance);
                }
            }
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                const double moment = raw_moment(weights, expected, indices[i]);
                QMOMKIT_VERIFY_NEAR(result.state.moment_values()[i], moment, tolerance * (1.0 + std::abs(moment)));
            }
            check_same_counts(result.state, qmomkit::CqmomPreparedCase{post_source_case}.initial_state());
        } while (std::next_permutation(order.begin(), order.end()));
    }
    QMOMKIT_VERIFY_CHECK(projected == 2);
}

void test_node_counts_of_three_coordinates_are_not_limited_by_growth()
{
    // A state of two weighted points holds two nodes at the root and one in
    // every branch of v and of w. Within one source step, diffusion with D t = 1
    // makes the moments interior and keeps the statistics off eta = 1 + q^2,
    // which the projection still puts them on in some conditioning orders for
    // D t = 0.5. Every branch then holds three nodes, as the reconstruction of
    // the post-source moments does, in every conditioning order, so each
    // branch of v and of w grows from one node to three.
    const ThreeCoordinatePoints two_points{{0.375, 0.625}, {-1.0, 1.5}, {2.0, -0.75}, {0.5, -1.25}};
    const double diffusivity = 1.0;
    const double time_step = 1.0;
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::CqmomPreparedCase prepared_case{three_coordinate_case(order, moments_of(two_points))};
        const qmomkit::CqmomState state = prepared_case.initial_state();
        const std::vector<qmomkit::CqmomActiveBranchCount>& before = state.active_branch_counts();
        QMOMKIT_VERIFY_CHECK(before.size() == 5);
        for (const qmomkit::CqmomActiveBranchCount& count : before)
        {
            QMOMKIT_VERIFY_CHECK(count.active_node_count == (count.conditioning_level == 0 ? 2 : 1));
        }

        const qmomkit::CqmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_cqmom_moment_source(state, 0.0, time_step, three_coordinate_velocity_diffusion(diffusivity));
        QMOMKIT_VERIFY_CHECK(result.ok());
        const std::vector<qmomkit::CqmomActiveBranchCount>& after = result.state.active_branch_counts();
        QMOMKIT_VERIFY_CHECK(after.size() == 13);
        QMOMKIT_VERIFY_CHECK(
            std::all_of(after.begin(), after.end(), [](const qmomkit::CqmomActiveBranchCount& count) { return count.active_node_count == 3; }));

        const qmomkit::CqmomCase post_source_case = three_coordinate_case_of_moments(
            order, three_coordinate_diffused_moments(qmomkit::create_cqmom_moment_layout(three_coordinate_hierarchy(order)).required_indices,
                                                     state.moment_values(), diffusivity, time_step));
        check_same_counts(result.state, qmomkit::CqmomPreparedCase{post_source_case}.initial_state());
    } while (std::next_permutation(order.begin(), order.end()));
}

void test_open_and_prepared_cases_agree_for_three_chyqmom_coordinates()
{
    // In every conditioning order, the open and the prepared case give the
    // same quadrature and the same initial state, with 27 nodes in the order
    // u, v, w, in which the points take no branch.
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::CqmomCase cqmom_case = three_coordinate_case(order, moments_of(three_coordinates_without_branch));
        const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
        const qmomkit::CqmomResult open = qmomkit::compute_cqmom(cqmom_case);
        QMOMKIT_VERIFY_CHECK(open.ok() && (order != std::vector<std::size_t>{0, 1, 2} || open.quadrature.total_nodes() == 27));
        check_identical(qmomkit::compute_cqmom(prepared_case), open);
        check_identical(prepared_case.initial_state(), cqmom_case.initial_state());
    } while (std::next_permutation(order.begin(), order.end()));
}

// A classical coordinate x, phase-space dimension 0, of the given node count
// before two or three chyqmom coordinates, in the given conditioning order.
qmomkit::PhaseSpaceHierarchy hierarchy_under_a_parent(const std::size_t parent_node_count, const std::vector<std::size_t>& order)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(order.size())};
    for (qmomkit::CoordinateFamily& coordinate : families.coordinates)
    {
        coordinate.family = QmomFamily::chyqmom;
    }
    families.coordinates[0].family = QmomFamily::classical;
    std::vector<std::size_t> node_counts(order.size(), 2);
    node_counts[0] = parent_node_count;
    return {node_counts, order, families};
}

// The identity conditioning order of x before the given number of chyqmom
// coordinates.
std::vector<std::size_t> identity_order(const std::size_t chyqmom_count)
{
    std::vector<std::size_t> order(1 + chyqmom_count);
    std::iota(order.begin(), order.end(), 0);
    return order;
}

// A cluster of weighted points of the chyqmom coordinates at a value of x,
// the weights of the points multiplied by the weight of the cluster. With
// two chyqmom coordinates, w is not read.
struct Cluster
{
    double parent = 0.0;
    double weight = 0.0;
    ThreeCoordinatePoints points;
};

// The raw moments of the clusters over the extents 2N of x and 5 of each
// chyqmom coordinate.
qmomkit::RawMomentTensor moments_under_a_parent(const std::vector<Cluster>& clusters, const std::size_t parent_node_count,
                                                const std::size_t chyqmom_count)
{
    std::vector<std::size_t> extents(1 + chyqmom_count, 5);
    extents[0] = 2 * parent_node_count;
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (const Cluster& cluster : clusters)
        {
            const ThreeCoordinatePoints& points = cluster.points;
            for (std::size_t point = 0; point < points.weights.size(); ++point)
            {
                double contribution = cluster.weight * points.weights[point] * std::pow(cluster.parent, static_cast<int>(index[0])) *
                                      std::pow(points.u[point], static_cast<int>(index[1])) * std::pow(points.v[point], static_cast<int>(index[2]));
                if (chyqmom_count == 3)
                {
                    contribution *= std::pow(points.w[point], static_cast<int>(index[3]));
                }
                values[flat] += contribution;
            }
        }
    }
    return {extents, values};
}

qmomkit::CqmomCase case_under_a_parent(const std::size_t parent_node_count, const std::vector<std::size_t>& order,
                                       const qmomkit::RawMomentTensor& moments, const bool adaptive = true)
{
    qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hierarchy_under_a_parent(parent_node_count, order)))};
    cqmom_case.qmom_options.adaptive = adaptive;
    return cqmom_case;
}

// The case of the given moments, in the order of the layout.
qmomkit::CqmomCase case_under_a_parent_of_moments(const std::size_t parent_node_count, const std::vector<std::size_t>& order,
                                                  std::vector<double> values)
{
    return qmomkit::CqmomCase{
        qmomkit::CqmomMomentData{qmomkit::create_cqmom_moment_layout(hierarchy_under_a_parent(parent_node_count, order)), std::move(values)}};
}

// The clusters of the points without a branch at x = -1/2 and of the points
// whose statistics of the second coordinate are projected at x = 1.
std::vector<Cluster> two_clusters()
{
    return {{-0.5, 0.5, three_coordinates_without_branch}, {1.0, 0.25, three_coordinates_with_projection}};
}

// Isotropic diffusion in the chyqmom coordinates with coefficient D, which
// leaves x alone: d M_e / d t = D sum_d e_d (e_d - 1) M_{e - 2 e_d} over the
// chyqmom coordinates d.
qmomkit::CqmomMomentSource velocity_diffusion_under_a_parent(const double diffusivity)
{
    return [diffusivity](double, const qmomkit::CqmomSourceContext& context)
    {
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            const qmomkit::MultiIndexView index = context.index(i);
            for (std::size_t axis = 1; axis < index.size(); ++axis)
            {
                if (index[axis] >= 2)
                {
                    qmomkit::MultiIndex lower(index.begin(), index.end());
                    lower[axis] -= 2;
                    rate[i] += diffusivity * static_cast<double>(index[axis] * (index[axis] - 1)) * context.moment(lower);
                }
            }
        }
        return qmomkit::CqmomMomentRate{rate};
    };
}

// The moments of the layout after that diffusion over the time step, from
// the exact solution of their rates, as three_coordinate_diffused_moments
// gives them without a parent.
std::vector<double> diffused_moments_under_a_parent(const qmomkit::MultiIndexTable& indices, const std::vector<double>& values,
                                                    const double diffusivity, const double time_step)
{
    const auto value = [&indices, &values](const qmomkit::MultiIndex& index)
    {
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            if (indices[i] == index)
            {
                return values[i];
            }
        }
        QMOMKIT_VERIFY_CHECK(false);
        return 0.0;
    };
    const double d = diffusivity * time_step;
    std::vector<double> diffused = values;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        const qmomkit::MultiIndexView index = indices[i];
        for (std::size_t axis = 1; axis < index.size(); ++axis)
        {
            const auto lower = [&](const std::size_t steps)
            {
                qmomkit::MultiIndex lowered(index.begin(), index.end());
                lowered[axis] -= steps;
                return value(lowered);
            };
            switch (index[axis])
            {
            case 2:
                diffused[i] += 2.0 * d * lower(2);
                break;
            case 3:
                diffused[i] += 6.0 * d * lower(2);
                break;
            case 4:
                diffused[i] += (12.0 * d * lower(2)) + (12.0 * d * d * lower(4));
                break;
            default:
                break;
            }
        }
    }
    return diffused;
}

void test_failure_under_a_classical_parent_propagates_through_every_workflow()
{
    // Clusters with negative weights have M_{0,...} < 0, so the classical rule
    // of x fails at the root. The failure reaches compute_cqmom,
    // state_candidate and the post-source reconstruction of a source step as
    // qmom_failed in x. No valid input makes a rule of the first chyqmom level
    // fail below x, since the conditional solve gives each node of x the
    // zeroth moment 1.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const std::vector<std::size_t> order = identity_order(chyqmom_count);
        std::vector<Cluster> negative = two_clusters();
        for (Cluster& cluster : negative)
        {
            cluster.weight = -cluster.weight;
        }
        const qmomkit::RawMomentTensor failing = moments_under_a_parent(negative, 2, chyqmom_count);
        const qmomkit::CqmomResult failed = qmomkit::compute_cqmom(case_under_a_parent(2, order, failing));
        QMOMKIT_VERIFY_CHECK(failed.status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(failed.failed_phase_space_dimension == 0);
        QMOMKIT_VERIFY_CHECK(!failed.message.empty());

        const qmomkit::CqmomPreparedCase prepared_case{case_under_a_parent(2, order, moments_under_a_parent(two_clusters(), 2, chyqmom_count))};
        const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(case_under_a_parent(2, order, failing).moments);
        QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::reconstruction_failed);
        QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(candidate.message == failed.message);

        const qmomkit::CqmomState state = prepared_case.initial_state();
        const qmomkit::CqmomPhaseSpaceEvolutionResult evolved = qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, source_from_to(state, failing));
        QMOMKIT_VERIFY_CHECK(evolved.status == qmomkit::PhaseSpaceEvolutionStatus::inversion_failed);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.failed_stage == qmomkit::PhaseSpaceEvolutionStage::post_source_inversion);
        QMOMKIT_VERIFY_CHECK(evolved.diagnostics.post_source_cqmom_status == qmomkit::CqmomStatus::qmom_failed);
        QMOMKIT_VERIFY_CHECK(evolved.state.moment_values() == state.moment_values());
    }
}

void test_fixed_mode_under_a_classical_parent_is_refused_by_every_workflow()
{
    // As without a parent, fixed node counts are invalid input for
    // compute_cqmom and state_candidate, and initial_state throws with the same
    // message.
    const std::string message = "The chyqmom family requires adaptive node counts.";
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const qmomkit::CqmomCase fixed_case =
            case_under_a_parent(2, identity_order(chyqmom_count), moments_under_a_parent(two_clusters(), 2, chyqmom_count), false);
        const qmomkit::CqmomResult open_result = qmomkit::compute_cqmom(fixed_case);
        QMOMKIT_VERIFY_CHECK(open_result.status == qmomkit::CqmomStatus::invalid_input && open_result.message == message);

        const qmomkit::CqmomPreparedCase prepared_case{fixed_case};
        const qmomkit::CqmomResult prepared_result = qmomkit::compute_cqmom(prepared_case);
        QMOMKIT_VERIFY_CHECK(prepared_result.status == qmomkit::CqmomStatus::invalid_input && prepared_result.message == message);

        const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(fixed_case.moments);
        QMOMKIT_VERIFY_CHECK(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
        QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::invalid_input);
        QMOMKIT_VERIFY_CHECK(candidate.message == message);

        for (const auto& initial_state :
             {std::function<void()>([&] { (void)fixed_case.initial_state(); }), std::function<void()>([&] { (void)prepared_case.initial_state(); })})
        {
            bool threw = false;
            try
            {
                initial_state();
            }
            catch (const std::runtime_error& error)
            {
                threw = true;
                QMOMKIT_VERIFY_CHECK(std::string(error.what()) == "CQMOM initial state quadrature reconstruction failed: " + message);
            }
            QMOMKIT_VERIFY_CHECK(threw);
        }
    }
}

void test_strang_step_under_a_classical_parent_matches_the_split_step_built_by_hand()
{
    // Drag of the chyqmom coordinates toward a carrier velocity with relaxation
    // time tau moves a node as u(t) = U + (u(0) - U) exp(-t / tau), and the
    // other chyqmom coordinates likewise, while x stays. A Strang step advects
    // the nodes over half the time step, advances the moments of the layout of
    // the advected nodes with the diffusion source over the time step,
    // reconstructs from them and advects the nodes over the other half. The
    // same step built by hand from the exact drag and the exact change of the
    // moments must agree to 1e-10, as without a parent, in every order of the
    // chyqmom coordinates, and the records of the post-source reconstruction
    // report the flags of the reconstruction built by hand.
    const std::vector<double> carriers{0.0, 0.25, -0.5, 0.75};
    const double relaxation_time = 0.5;
    const double diffusivity = 0.05;
    const double time_step = 0.1;
    const auto drag = [&](const double coordinate, const double carrier, const double duration)
    { return carrier + ((coordinate - carrier) * std::exp(-duration / relaxation_time)); };
    const qmomkit::PhaseSpaceVelocity velocity =
        [&](double, const std::vector<double>& coordinates, std::vector<double>& velocities, const std::size_t dimensions)
    {
        for (std::size_t entry = 0; entry < coordinates.size(); ++entry)
        {
            const std::size_t dimension = entry % dimensions;
            velocities[entry] = dimension == 0 ? 0.0 : (carriers[dimension] - coordinates[entry]) / relaxation_time;
        }
    };
    qmomkit::CqmomPhaseSpaceEvolutionOptions options;
    options.node_options.adaptive_options.relative_tolerance = 1.0e-12;
    options.node_options.adaptive_options.absolute_tolerance = 1.0e-14;
    constexpr double tolerance = 1.0e-10;

    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const std::size_t dimensions = 1 + chyqmom_count;
        std::vector<std::size_t> order = identity_order(chyqmom_count);
        do
        {
            qmomkit::CqmomCase cqmom_case = case_under_a_parent(2, order, moments_under_a_parent(two_clusters(), 2, chyqmom_count));
            cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
            const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
            const qmomkit::CqmomState state = prepared_case.initial_state();
            const qmomkit::CqmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_cqmom_phase_space(state, 0.0, time_step, velocity, velocity_diffusion_under_a_parent(diffusivity), options);
            QMOMKIT_VERIFY_CHECK(result.ok());

            // The first half of the drag and the moments of the moved nodes.
            const qmomkit::CqmomQuadrature& initial = state.quadrature();
            std::vector<std::vector<double>> moved = initial.abscissas();
            for (std::size_t node = 0; node < initial.weights().size(); ++node)
            {
                for (std::size_t axis = 1; axis < dimensions; ++axis)
                {
                    moved[axis][node] = drag(moved[axis][node], carriers[axis], 0.5 * time_step);
                }
            }
            const qmomkit::MultiIndexTable indices = qmomkit::create_cqmom_moment_layout(hierarchy_under_a_parent(2, order)).required_indices;
            std::vector<double> advected(indices.size(), 0.0);
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                advected[i] = raw_moment(initial.weights(), moved, indices[i]);
            }

            // The source over the time step and the reconstruction.
            qmomkit::CqmomCase post_source_case =
                case_under_a_parent_of_moments(2, order, diffused_moments_under_a_parent(indices, advected, diffusivity, time_step));
            post_source_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
            const qmomkit::CqmomResult post_source = qmomkit::compute_cqmom(post_source_case);
            QMOMKIT_VERIFY_CHECK(post_source.ok());
            const std::vector<qmomkit::CqmomDiagnostics>& records = result.diagnostics.post_source_cqmom_diagnostics;
            QMOMKIT_VERIFY_CHECK(records.size() == post_source.diagnostics.size());
            for (std::size_t record = 0; record < records.size(); ++record)
            {
                const qmomkit::CqmomDiagnostics& actual = records[record];
                const qmomkit::CqmomDiagnostics& expected = post_source.diagnostics[record];
                QMOMKIT_VERIFY_CHECK(actual.conditioning_level == expected.conditioning_level && actual.parent_path == expected.parent_path);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_limited == expected.chyqmom_limited && actual.chyqmom_projected == expected.chyqmom_projected);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_third_limited == expected.chyqmom_third_limited &&
                                     actual.chyqmom_third_projected == expected.chyqmom_third_projected);
                QMOMKIT_VERIFY_CHECK(actual.chyqmom_correlation_limited == expected.chyqmom_correlation_limited);
            }

            // The second half of the drag.
            const qmomkit::CqmomQuadrature& actual = result.state.quadrature();
            const std::vector<double>& weights = post_source.quadrature.weights();
            QMOMKIT_VERIFY_CHECK(actual.weights().size() == weights.size());
            QMOMKIT_VERIFY_CHECK(actual.terminal_paths() == post_source.quadrature.terminal_paths());
            std::vector<std::vector<double>> expected = post_source.quadrature.abscissas();
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                QMOMKIT_VERIFY_NEAR(actual.weights()[node], weights[node], tolerance);
                QMOMKIT_VERIFY_NEAR(actual.abscissas()[0][node], expected[0][node], tolerance);
                for (std::size_t axis = 1; axis < dimensions; ++axis)
                {
                    expected[axis][node] = drag(expected[axis][node], carriers[axis], 0.5 * time_step);
                    QMOMKIT_VERIFY_NEAR(actual.abscissas()[axis][node], expected[axis][node], tolerance);
                }
            }
            for (std::size_t i = 0; i < indices.size(); ++i)
            {
                const double moment = raw_moment(weights, expected, indices[i]);
                QMOMKIT_VERIFY_NEAR(result.state.moment_values()[i], moment, tolerance * (1.0 + std::abs(moment)));
            }
            check_same_counts(result.state, qmomkit::CqmomPreparedCase{post_source_case}.initial_state());
        } while (std::next_permutation(order.begin() + 1, order.end()));
    }
}

void test_classical_parent_grows_by_one_node_while_chyqmom_branches_are_not_limited()
{
    // A state of one point at x = 1/4 holds one node of x and one node in
    // every branch of the chyqmom coordinates, under x of node count 3. Within
    // one source step, the moments become those of three clusters of points at
    // three values of x. x grows by one node, as the growth of a classical
    // coordinate allows, while every branch of the first chyqmom coordinate
    // holds three nodes, as many as its moments allow. A change in the count of
    // x discards the counts of the branches below it, so a second state, of one
    // point at each of two values of x under x of node count 2, keeps the count
    // of x within its source step, and every branch of the first chyqmom
    // coordinate still grows from one node to three, which the growth of a
    // classical coordinate would hold to two.
    const ThreeCoordinatePoints one_point{{1.0}, {0.5}, {-0.25}, {0.75}};
    const std::vector<Cluster> target_clusters{{-0.5, 0.5, three_coordinates_without_branch},
                                               {0.25, 0.75, three_coordinates_without_branch},
                                               {1.0, 0.25, three_coordinates_with_projection}};
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const std::vector<std::size_t> order = identity_order(chyqmom_count);
        const qmomkit::CqmomPreparedCase prepared_case{
            case_under_a_parent(3, order, moments_under_a_parent({{0.25, 1.0, one_point}}, 3, chyqmom_count))};
        const qmomkit::CqmomState state = prepared_case.initial_state();
        QMOMKIT_VERIFY_CHECK(std::all_of(state.active_branch_counts().begin(), state.active_branch_counts().end(),
                                         [](const qmomkit::CqmomActiveBranchCount& count) { return count.active_node_count == 1; }));

        const qmomkit::CqmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, source_from_to(state, moments_under_a_parent(target_clusters, 3, chyqmom_count)));
        QMOMKIT_VERIFY_CHECK(result.ok());
        std::size_t first_level_branches = 0;
        for (const qmomkit::CqmomActiveBranchCount& count : result.state.active_branch_counts())
        {
            if (count.conditioning_level == 0)
            {
                QMOMKIT_VERIFY_CHECK(count.configured_node_count == 3 && count.active_node_count == 2);
            }
            else if (count.conditioning_level == 1)
            {
                QMOMKIT_VERIFY_CHECK(count.active_node_count == 3);
                ++first_level_branches;
            }
        }
        QMOMKIT_VERIFY_CHECK(first_level_branches == 2);

        const ThreeCoordinatePoints other_point{{1.0}, {-1.0}, {0.5}, {0.25}};
        const qmomkit::CqmomPreparedCase two_point_case{
            case_under_a_parent(2, order, moments_under_a_parent({{-0.5, 0.5, one_point}, {1.0, 0.25, other_point}}, 2, chyqmom_count))};
        const qmomkit::CqmomState two_point_state = two_point_case.initial_state();
        for (const qmomkit::CqmomActiveBranchCount& count : two_point_state.active_branch_counts())
        {
            QMOMKIT_VERIFY_CHECK(count.active_node_count == (count.conditioning_level == 0 ? 2 : 1));
        }
        const qmomkit::CqmomPhaseSpaceEvolutionResult grown = qmomkit::advance_cqmom_moment_source(
            two_point_state, 0.0, 1.0, source_from_to(two_point_state, moments_under_a_parent(two_clusters(), 2, chyqmom_count)));
        QMOMKIT_VERIFY_CHECK(grown.ok());
        first_level_branches = 0;
        for (const qmomkit::CqmomActiveBranchCount& count : grown.state.active_branch_counts())
        {
            if (count.conditioning_level == 0)
            {
                QMOMKIT_VERIFY_CHECK(count.active_node_count == 2);
            }
            else if (count.conditioning_level == 1)
            {
                QMOMKIT_VERIFY_CHECK(count.active_node_count == 3);
                ++first_level_branches;
            }
        }
        QMOMKIT_VERIFY_CHECK(first_level_branches == 2);
    }
}

void test_open_and_prepared_cases_agree_under_a_classical_parent()
{
    // In every order of the chyqmom coordinates, the open and the prepared case
    // give the same quadrature and the same initial state.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        std::vector<std::size_t> order = identity_order(chyqmom_count);
        do
        {
            const qmomkit::CqmomCase cqmom_case = case_under_a_parent(2, order, moments_under_a_parent(two_clusters(), 2, chyqmom_count));
            const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
            const qmomkit::CqmomResult open = qmomkit::compute_cqmom(cqmom_case);
            QMOMKIT_VERIFY_CHECK(open.ok());
            check_identical(qmomkit::compute_cqmom(prepared_case), open);
            check_identical(prepared_case.initial_state(), cqmom_case.initial_state());
        } while (std::next_permutation(order.begin() + 1, order.end()));
    }
}

void test_state_candidate_under_a_classical_parent_is_the_initial_state_of_its_moments()
{
    // A prepared case under a classical parent creates the state of other
    // moments, those of its clusters with their weights exchanged, as the
    // initial state of a case of those moments, bit for bit, in every order of
    // the chyqmom coordinates.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        std::vector<Cluster> exchanged = two_clusters();
        std::swap(exchanged[0].weight, exchanged[1].weight);
        std::vector<std::size_t> order = identity_order(chyqmom_count);
        do
        {
            const qmomkit::CqmomPreparedCase prepared_case{case_under_a_parent(2, order, moments_under_a_parent(two_clusters(), 2, chyqmom_count))};
            const qmomkit::CqmomCase other = case_under_a_parent(2, order, moments_under_a_parent(exchanged, 2, chyqmom_count));
            const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(other.moments);
            QMOMKIT_VERIFY_CHECK(candidate.ok());
            QMOMKIT_VERIFY_CHECK(candidate.reconstruction_status == qmomkit::CqmomStatus::success);
            QMOMKIT_VERIFY_CHECK(!candidate.realizability.has_value());
            QMOMKIT_VERIFY_CHECK(candidate.state->moment_values() != prepared_case.initial_state().moment_values());
            check_identical(*candidate.state, other.initial_state());
        } while (std::next_permutation(order.begin() + 1, order.end()));
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"first_level_failure_propagates_as_qmom_failed", test_first_level_failure_propagates_as_qmom_failed},
            {"fixed_mode_is_refused_by_every_workflow", test_fixed_mode_is_refused_by_every_workflow},
            {"strang_step_matches_the_split_step_built_by_hand", test_strang_step_matches_the_split_step_built_by_hand},
            {"block_node_counts_are_not_limited_by_growth", test_block_node_counts_are_not_limited_by_growth},
            {"open_and_prepared_cases_agree_for_chyqmom_coordinates", test_open_and_prepared_cases_agree_for_chyqmom_coordinates},
            {"three_coordinate_first_level_failure_propagates_as_qmom_failed", test_three_coordinate_first_level_failure_propagates_as_qmom_failed},
            {"fixed_mode_of_three_coordinates_is_refused_by_every_workflow", test_fixed_mode_of_three_coordinates_is_refused_by_every_workflow},
            {"strang_step_of_three_coordinates_matches_the_split_step_built_by_hand",
             test_strang_step_of_three_coordinates_matches_the_split_step_built_by_hand},
            {"node_counts_of_three_coordinates_are_not_limited_by_growth", test_node_counts_of_three_coordinates_are_not_limited_by_growth},
            {"open_and_prepared_cases_agree_for_three_chyqmom_coordinates", test_open_and_prepared_cases_agree_for_three_chyqmom_coordinates},
            {"failure_under_a_classical_parent_propagates_through_every_workflow",
             test_failure_under_a_classical_parent_propagates_through_every_workflow},
            {"fixed_mode_under_a_classical_parent_is_refused_by_every_workflow",
             test_fixed_mode_under_a_classical_parent_is_refused_by_every_workflow},
            {"strang_step_under_a_classical_parent_matches_the_split_step_built_by_hand",
             test_strang_step_under_a_classical_parent_matches_the_split_step_built_by_hand},
            {"classical_parent_grows_by_one_node_while_chyqmom_branches_are_not_limited",
             test_classical_parent_grows_by_one_node_while_chyqmom_branches_are_not_limited},
            {"open_and_prepared_cases_agree_under_a_classical_parent", test_open_and_prepared_cases_agree_under_a_classical_parent},
            {"state_candidate_under_a_classical_parent_is_the_initial_state_of_its_moments",
             test_state_candidate_under_a_classical_parent_is_the_initial_state_of_its_moments},
        });
}
