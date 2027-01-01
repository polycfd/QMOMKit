#include "internal/cqmom_case.hpp"
#include "internal/generalized_quadrature.hpp"
#include "internal/hyperbolic_quadrature.hpp"
#include "internal/performance.hpp"
#include "internal/qmom_family.hpp"
#include "internal/qmom_state_access.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{

void assert_near(const double actual, const double expected, const double tolerance)
{
    assert(std::abs(actual - expected) <= tolerance);
}

void assert_relative_near(const double actual, const double expected, const double tolerance)
{
    assert(std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected)));
}

bool contains_index(const qmomkit::MultiIndexTable& indices, const qmomkit::MultiIndexView index)
{
    return std::find(indices.begin(), indices.end(), index) != indices.end();
}

void append_unique(std::vector<qmomkit::MultiIndex>& indices, qmomkit::MultiIndex index)
{
    if (std::find(indices.begin(), indices.end(), index) == indices.end())
    {
        indices.push_back(std::move(index));
    }
}

void assert_indices_equal(const qmomkit::MultiIndexTable& actual, const std::vector<qmomkit::MultiIndex>& expected)
{
    assert(actual.to_multi_indices() == expected);
}

void assert_unique_indices(const qmomkit::MultiIndexTable& indices)
{
    for (std::size_t i = 0; i < indices.size(); ++i)
    {
        for (std::size_t j = i + 1; j < indices.size(); ++j)
        {
            assert(indices[i] != indices[j]);
        }
    }
}

template <typename Function> void assert_throws_out_of_range(Function function)
{
    bool threw = false;
    try
    {
        function();
    }
    catch (const std::out_of_range&)
    {
        threw = true;
    }
    assert(threw);
}

template <typename Function> void assert_throws_invalid_argument(Function function)
{
    bool threw = false;
    try
    {
        function();
    }
    catch (const std::invalid_argument&)
    {
        threw = true;
    }
    assert(threw);
}

std::vector<double> raw_moments_1d(const std::vector<double>& abscissas, const std::vector<double>& weights, const std::size_t moment_count)
{
    std::vector<double> moments(moment_count, 0.0);
    for (std::size_t order = 0; order < moment_count; ++order)
    {
        for (std::size_t node = 0; node < abscissas.size(); ++node)
        {
            moments[order] += weights[node] * std::pow(abscissas[node], static_cast<int>(order));
        }
    }
    return moments;
}

void test_moment_set_public_container_behavior()
{
    const qmomkit::MomentSet empty;
    assert(empty.empty());
    assert(empty.size() == 0);
    assert(empty.values().empty());

    const qmomkit::MomentSet moments{1.0, -2.5, 4.25};
    assert(!moments.empty());
    assert(moments.size() == 3);
    assert(moments.values() == std::vector<double>({1.0, -2.5, 4.25}));
    assert_near(moments[0], 1.0, 0.0);
    assert_near(moments[2], 4.25, 0.0);
    assert_throws_out_of_range([&moments]() { (void)moments[3]; });
}

std::vector<double> indexed_values(const std::vector<std::size_t>& extents)
{
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        values[flat] = 10.0 + static_cast<double>(flat);
    }
    return values;
}

std::vector<double> indexed_count_values(const std::size_t count)
{
    std::vector<double> values(count, 0.0);
    for (std::size_t index = 0; index < values.size(); ++index)
    {
        values[index] = 10.0 + static_cast<double>(index);
    }
    return values;
}

std::vector<double> raw_moments_from_grid(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<std::size_t>& extents,
                                          const std::vector<double>& weights, const std::vector<std::vector<double>>& abscissas)
{
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat_moment = 0; flat_moment < moments.size(); ++flat_moment)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_moment, extents);
        double value = 0.0;
        for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
        {
            const std::size_t flat_node = hierarchy.flatten_node_index(node_index);
            double contribution = weights[flat_node];
            for (std::size_t dimension = 0; dimension < hierarchy.number_of_dimensions(); ++dimension)
            {
                contribution *= std::pow(abscissas[dimension][flat_node], static_cast<int>(moment_index[dimension]));
            }
            value += contribution;
        }
        moments[flat_moment] = value;
    }
    return moments;
}

std::vector<double> raw_moments_from_terminals(const std::vector<std::size_t>& extents, const std::vector<double>& weights,
                                               const std::vector<std::vector<double>>& abscissas)
{
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat_moment = 0; flat_moment < moments.size(); ++flat_moment)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_moment, extents);
        for (std::size_t node = 0; node < weights.size(); ++node)
        {
            double contribution = weights[node];
            for (std::size_t dimension = 0; dimension < abscissas.size(); ++dimension)
            {
                contribution *= std::pow(abscissas[dimension][node], static_cast<int>(moment_index[dimension]));
            }
            moments[flat_moment] += contribution;
        }
    }
    return moments;
}

// Build a case from a raw moment tensor by selecting the moments its hierarchy
// reconstructs from. The tests below state their moments as tensors because
// that is how their analytical references are computed; the parameters mirror
// the case fields so that each call reads as the case it builds. Unlike the
// case, the helper is fixed unless the QMOM options ask for adaptive
// reconstruction.
qmomkit::CqmomCase cqmom_case_from_tensor(const qmomkit::PhaseSpaceHierarchy& hierarchy, const qmomkit::RawMomentTensor& moments,
                                          const qmomkit::ConditionalMomentOptions& conditional_options = {},
                                          const qmomkit::QmomOptions& qmom_options = qmomkit::QmomOptions{false},
                                          const qmomkit::CqmomDiagnosticLevel diagnostic_level = qmomkit::CqmomDiagnosticLevel::none,
                                          const qmomkit::VandermondeSolver vandermonde_solver = qmomkit::VandermondeSolver::automatic,
                                          qmomkit::CqmomAbscissaBounds coordinate_support = {})
{
    return {qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hierarchy)),
            conditional_options,
            qmom_options,
            diagnostic_level,
            vandermonde_solver,
            std::move(coordinate_support)};
}

void assert_same_quadrature(const qmomkit::CqmomQuadrature& lhs, const qmomkit::CqmomQuadrature& rhs, const double tolerance)
{
    assert(lhs.number_of_dimensions() == rhs.number_of_dimensions());
    assert(lhs.total_nodes() == rhs.total_nodes());
    assert(lhs.adaptive_branch_counts_enabled() == rhs.adaptive_branch_counts_enabled());
    assert(lhs.has_rectangular_storage() == rhs.has_rectangular_storage());
    assert(lhs.terminal_paths() == rhs.terminal_paths());
    for (std::size_t node = 0; node < lhs.weights().size(); ++node)
    {
        assert_near(lhs.weights()[node], rhs.weights()[node], tolerance);
    }
    for (std::size_t dimension = 0; dimension < lhs.number_of_dimensions(); ++dimension)
    {
        for (std::size_t node = 0; node < lhs.total_nodes(); ++node)
        {
            assert_near(lhs.abscissas()[dimension][node], rhs.abscissas()[dimension][node], tolerance);
        }
    }
}

qmomkit::CqmomMomentData moment_data_from_tensor(const qmomkit::PhaseSpaceHierarchy& hierarchy, const qmomkit::RawMomentTensor& moment_tensor)
{
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    return qmomkit::extract_cqmom_moments(moment_tensor, layout);
}

qmomkit::RawMomentTensor public_cqmom_promotion_moments()
{
    return {{4, 4},
            {
                1.0,
                0.44,
                0.424,
                0.5552,
                0.55,
                0.242,
                0.2332,
                0.30536,
                1.2125,
                0.5335,
                0.5141,
                0.67318,
                1.121875,
                0.493625,
                0.475675,
                0.622865,
            }};
}

// Assigning through a reference keeps the self-assignment cases out of reach of
// -Wself-assign while still calling the same operator the caller would.
template <class T> void assign_from(T& target, const T& source)
{
    target = source;
}

qmomkit::RawMomentTensor scaled_moments(qmomkit::RawMomentTensor moments, const double factor)
{
    // Scaling every raw moment by the same factor scales the quadrature weights
    // and leaves the abscissas alone, so the result stays realizable.
    for (double& value : moments.values)
    {
        value *= factor;
    }
    return moments;
}

// CqmomPreparedCase and CqmomState are pimpl types whose copy operations are written by
// hand: the payload variant has to be deep-copied while the prepared metadata is
// deliberately shared. Copy assignment is also how every CQMOM example advances
// its loop (`state = result.state`), and none of the four assignment operators
// had a caller anywhere in the library, the tests or the examples.
void test_cqmom_prepared_case_and_state_assignment_preserve_independent_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::RawMomentTensor first_moments = public_cqmom_promotion_moments();
    const qmomkit::RawMomentTensor second_moments = scaled_moments(first_moments, 2.0);
    assert(first_moments.values != second_moments.values);

    const qmomkit::CqmomPreparedCase first_cqmom_prepared_case{cqmom_case_from_tensor(hierarchy, first_moments)};
    const qmomkit::CqmomPreparedCase second_cqmom_prepared_case{cqmom_case_from_tensor(hierarchy, second_moments)};

    // `initial_state()` stores the canonical moments derived from the accepted
    // quadrature rather than echoing the input tensor, so compare states to states.
    const std::vector<double> first_values = first_cqmom_prepared_case.initial_state().moment_values();
    const std::vector<double> second_values = second_cqmom_prepared_case.initial_state().moment_values();
    assert(first_values != second_values);

    // Copy assignment replaces the target's payload, leaves the source alone, and
    // keeps sharing the source's immutable prepared metadata.
    qmomkit::CqmomPreparedCase assigned_cqmom_prepared_case = first_cqmom_prepared_case;
    assert(assigned_cqmom_prepared_case.initial_state().moment_values() == first_values);
    assigned_cqmom_prepared_case = second_cqmom_prepared_case;
    assert(assigned_cqmom_prepared_case.initial_state().moment_values() == second_values);
    assert(second_cqmom_prepared_case.initial_state().moment_values() == second_values);
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(assigned_cqmom_prepared_case).get() ==
           qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(second_cqmom_prepared_case).get());

    // The self-assignment guard: without it the payload is released before it is
    // read back, so the case has to survive this and stay usable afterwards.
    assign_from(assigned_cqmom_prepared_case, assigned_cqmom_prepared_case);
    assert(assigned_cqmom_prepared_case.initial_state().moment_values() == second_values);
    const qmomkit::CqmomResult after_self_assignment = qmomkit::compute_cqmom(assigned_cqmom_prepared_case);
    assert(after_self_assignment.ok());

    qmomkit::CqmomPreparedCase movable_cqmom_prepared_case = first_cqmom_prepared_case;
    qmomkit::CqmomPreparedCase move_assigned_cqmom_prepared_case = second_cqmom_prepared_case;
    move_assigned_cqmom_prepared_case = std::move(movable_cqmom_prepared_case);
    assert(move_assigned_cqmom_prepared_case.initial_state().moment_values() == first_values);

    // A copy is independent of later edits to the original, which is what
    // `config::with_initial_moments` returning a new case relies on.
    const qmomkit::CqmomPreparedCase copied_cqmom_prepared_case = first_cqmom_prepared_case;
    const auto replaced = qmomkit::config::with_initial_moments(first_cqmom_prepared_case, second_moments);
    assert(replaced.ok());
    assert(replaced.value().initial_state().moment_values() == second_values);
    assert(copied_cqmom_prepared_case.initial_state().moment_values() == first_values);
    assert(first_cqmom_prepared_case.initial_state().moment_values() == first_values);

    // The evolution-loop pattern every CQMOM example uses: snapshot the state,
    // advance, then assign the result back over the live state.
    // The buffer is packed over every terminal node, so fill all of it: a
    // partially filled buffer is a contract violation, not a small drift.
    const qmomkit::PhaseSpaceVelocity velocity = [](const double, const std::vector<double>&, std::vector<double>& velocities, const std::size_t)
    { std::fill(velocities.begin(), velocities.end(), 0.5); };

    qmomkit::CqmomState state = first_cqmom_prepared_case.initial_state();
    const std::vector<double> initial_values = state.moment_values();
    const qmomkit::CqmomState snapshot = state;

    const qmomkit::CqmomPhaseSpaceEvolutionResult advanced = qmomkit::advance_cqmom_advection(state, 0.0, 0.1, velocity);
    assert(advanced.ok());
    state = advanced.state;
    assert(state.moment_values() != initial_values);
    assert(advanced.state.moment_values() == state.moment_values());
    // The snapshot is the rollback target, so it must not follow the live state.
    assert(snapshot.moment_values() == initial_values);
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(snapshot).get() ==
           qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(state).get());

    const qmomkit::CqmomPhaseSpaceEvolutionResult second_step = qmomkit::advance_cqmom_advection(state, 0.1, 0.1, velocity);
    assert(second_step.ok());
    const std::vector<double> after_first_step = state.moment_values();
    state = second_step.state;
    assert(state.moment_values() != after_first_step);
    assert(snapshot.moment_values() == initial_values);

    const std::vector<double> before_self_assignment = state.moment_values();
    assign_from(state, state);
    assert(state.moment_values() == before_self_assignment);
    const qmomkit::CqmomPhaseSpaceEvolutionResult after_self_step = qmomkit::advance_cqmom_advection(state, 0.2, 0.1, velocity);
    assert(after_self_step.ok());

    qmomkit::CqmomState movable_state = first_cqmom_prepared_case.initial_state();
    qmomkit::CqmomState move_assigned_state = state;
    move_assigned_state = std::move(movable_state);
    assert(move_assigned_state.moment_values() == initial_values);
    assert(state.moment_values() == before_self_assignment);
}

void test_cqmom_case_promotes_to_state_and_exposes_quadrature()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::RawMomentTensor moment_tensor = public_cqmom_promotion_moments();
    qmomkit::CqmomCase cqmom_case{moment_data_from_tensor(hierarchy, moment_tensor)};
    const qmomkit::CqmomResult expected = qmomkit::compute_cqmom(cqmom_case);
    assert(expected.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case{std::move(cqmom_case)};
    const qmomkit::CqmomState state = cqmom_prepared_case.initial_state();

    assert(state.hierarchy().node_counts() == hierarchy.node_counts());
    assert(state.moment_indices() == qmomkit::create_cqmom_moment_layout(hierarchy).required_indices.to_multi_indices());
    assert(state.moment_values().size() == state.moment_indices().size());
    assert_same_quadrature(state.quadrature(), expected.quadrature, 1.0e-10);
}

// Moment data of four weighted points on a two-by-two CQMOM hierarchy.
qmomkit::CqmomMomentData grid_moment_data(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<double>& weights,
                                          const std::vector<std::vector<double>>& abscissas)
{
    const std::vector<std::size_t> extents{4, 4};
    return moment_data_from_tensor(hierarchy, {extents, raw_moments_from_grid(hierarchy, extents, weights, abscissas)});
}

// Counts the CQMOM reconstructions of a call in instrumented builds; elsewhere
// the count is not checked.
template <typename Function> void assert_cqmom_reconstructions(const std::size_t expected, Function function)
{
    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        function();
    }
    if (qmomkit::internal::performance::enabled())
    {
        assert(session.snapshot().reconstruction.cqmom_reconstructions == expected);
    }
}

// The state of moment data on a prepared case: the quadrature compute_cqmom
// reconstructs from the data, and the moments of that quadrature.
void assert_cqmom_state_of(const qmomkit::CqmomState& state, const qmomkit::CqmomPreparedCase& prepared_case, const qmomkit::CqmomMomentData& data)
{
    const qmomkit::CqmomResult expected = qmomkit::compute_cqmom(qmomkit::config::with_initial_moments(prepared_case, data).value());
    assert(expected.ok());
    assert_same_quadrature(state.quadrature(), expected.quadrature, 0.0);
    const std::vector<qmomkit::MultiIndex> indices = data.layout.required_indices.to_multi_indices();
    const qmomkit::SelectedRawMomentResult moments = qmomkit::reconstruct_raw_moments(expected.quadrature, qmomkit::RawMomentRequest{indices});
    assert(moments.ok());
    assert(state.moment_indices() == indices);
    assert(state.moment_values() == moments.values);
}

void test_cqmom_state_candidate_matches_initial_state()
{
    // A state from other moments is the quadrature of those moments with the
    // settings of the case, and the moments of that quadrature; it shares the
    // branch structure of the prepared case. The moments of the case give the
    // state of initial_state().
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    for (const bool adaptive : {false, true})
    {
        qmomkit::CqmomCase cqmom_case{grid_moment_data(hierarchy, {0.2, 0.3, 0.1, 0.4}, {{-1.0, -1.0, 1.5, 1.5}, {0.25, 2.0, 0.25, 2.0}})};
        cqmom_case.qmom_options.adaptive = adaptive;
        const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
        const auto& prepared_metadata = qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(prepared_case);

        const qmomkit::CqmomMomentData other = grid_moment_data(hierarchy, {0.3, 0.2, 0.4, 0.1}, {{0.5, 0.5, 1.5, 1.5}, {-0.5, 2.0, 0.5, 1.0}});
        qmomkit::CqmomStateCandidate from_other;
        assert_cqmom_reconstructions(1, [&] { from_other = prepared_case.state_candidate(other); });
        assert(from_other.ok());
        assert(!from_other.realizability.has_value());
        assert(!from_other.rejected_coordinate.has_value());
        assert(from_other.reconstruction_status == qmomkit::CqmomStatus::success);
        assert(from_other.message.empty());
        assert_cqmom_state_of(*from_other.state, prepared_case, other);
        assert(from_other.state->qmom_options().adaptive == adaptive);
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(*from_other.state).get() == prepared_metadata.get());

        const qmomkit::CqmomStateCandidate own = prepared_case.state_candidate(cqmom_case.moments);
        const qmomkit::CqmomState initial = prepared_case.initial_state();
        assert(own.state->moment_values() == initial.moment_values());
        assert_same_quadrature(own.state->quadrature(), initial.quadrature(), 0.0);
    }
}

void test_cqmom_state_candidate_applies_coordinate_policies()
{
    // The second coordinate takes the value -0.5 at one point, so only a
    // nonnegative check of that coordinate rejects the moments, before any
    // reconstruction; a policy that is not applied, or one for the first
    // coordinate, accepts them, and no verdict is kept on success.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomPreparedCase prepared_case{
        qmomkit::CqmomCase{grid_moment_data(hierarchy, {0.2, 0.3, 0.1, 0.4}, {{-1.0, -1.0, 1.5, 1.5}, {0.25, 2.0, 0.25, 2.0}})}};
    const qmomkit::CqmomMomentData moments = grid_moment_data(hierarchy, {0.3, 0.2, 0.4, 0.1}, {{0.5, 0.5, 1.5, 1.5}, {-0.5, 2.0, 0.5, 1.0}});
    qmomkit::RealizabilityPolicy nonnegative;
    nonnegative.support = qmomkit::MomentSupport::nonnegative;
    assert(prepared_case.state_candidate(moments, {std::nullopt, nonnegative}).ok());
    nonnegative.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    const qmomkit::CqmomStateCandidate first_only = prepared_case.state_candidate(moments, {nonnegative});
    assert(first_only.ok());
    assert(!first_only.realizability.has_value());
    assert(!first_only.rejected_coordinate.has_value());

    for (const qmomkit::RealizabilityCheckMode mode : {qmomkit::RealizabilityCheckMode::FinalOnly, qmomkit::RealizabilityCheckMode::EveryStage})
    {
        nonnegative.check_mode = mode;
        qmomkit::CqmomStateCandidate rejected;
        assert_cqmom_reconstructions(0, [&] { rejected = prepared_case.state_candidate(moments, {std::nullopt, nonnegative}); });
        assert(rejected.status == qmomkit::StateCandidateStatus::realizability_rejected);
        assert(!rejected.state.has_value());
        assert(rejected.rejected_coordinate == std::size_t{1});
        assert(rejected.realizability->status == qmomkit::RealizabilityStatus::not_realizable);
        assert(!rejected.reconstruction_status.has_value());
        assert(rejected.message == "Coordinate 1: " + rejected.realizability->message);
    }

    // With the first coordinate at 0 for two points, its marginal is on the
    // boundary of the nonnegative support: accepted unless boundary moments
    // are excluded. An interval is read only for a bounded-interval support.
    const qmomkit::CqmomMomentData at_origin = grid_moment_data(hierarchy, {0.3, 0.2, 0.4, 0.1}, {{0.0, 0.0, 1.5, 1.5}, {0.5, 2.0, 0.5, 1.0}});
    nonnegative.interval = qmomkit::BoundedInterval{0.0, 1.0};
    assert(prepared_case.state_candidate(at_origin, {nonnegative, nonnegative}).ok());
    nonnegative.accept_boundary = false;
    const qmomkit::CqmomStateCandidate strict_only = prepared_case.state_candidate(at_origin, {nonnegative});
    assert(strict_only.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(strict_only.rejected_coordinate == std::size_t{0});
    assert(strict_only.realizability->status == qmomkit::RealizabilityStatus::boundary);

    // A bounded interval is checked against its bounds, and is invalid input
    // without them; the tolerance of a policy applies.
    qmomkit::RealizabilityPolicy interval;
    interval.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    interval.support = qmomkit::MomentSupport::bounded_interval;
    const qmomkit::CqmomStateCandidate no_bounds = prepared_case.state_candidate(at_origin, {std::nullopt, interval});
    assert(no_bounds.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(no_bounds.message == "CQMOM coordinate 1 realizability policy: A bounded-interval realizability policy requires an interval.");
    assert(!no_bounds.rejected_coordinate.has_value());
    assert(!no_bounds.realizability.has_value());
    interval.interval = qmomkit::BoundedInterval{0.0, 1.5};
    assert(prepared_case.state_candidate(at_origin, {std::nullopt, interval}).status == qmomkit::StateCandidateStatus::realizability_rejected);
    interval.interval = qmomkit::BoundedInterval{0.0, 2.5};
    assert(prepared_case.state_candidate(at_origin, {std::nullopt, interval}).ok());
    qmomkit::RealizabilityPolicy coarse;
    coarse.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    assert(prepared_case.state_candidate(moments, {coarse}).ok());
    coarse.options.tolerance = 0.9;
    const qmomkit::CqmomStateCandidate indeterminate = prepared_case.state_candidate(moments, {coarse});
    assert(indeterminate.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(indeterminate.realizability->status == qmomkit::RealizabilityStatus::numerically_indeterminate);
    coarse.accept_indeterminate = true;
    assert(prepared_case.state_candidate(moments, {coarse}).ok());

    // A policy beyond the hierarchy is invalid input, whatever its mode and
    // before any coordinate is checked, as in the moment-source update.
    const std::string beyond_message = "CQMOM coordinate realizability policy index is outside the phase-space dimension.";
    for (const qmomkit::RealizabilityCheckMode mode : {qmomkit::RealizabilityCheckMode::None, qmomkit::RealizabilityCheckMode::FinalOnly})
    {
        qmomkit::RealizabilityPolicy beyond;
        beyond.check_mode = mode;
        const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(moments, {std::nullopt, nonnegative, beyond});
        assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
        assert(candidate.message == beyond_message);
    }

    // An invalid policy is invalid input before any coordinate is checked,
    // even when an earlier coordinate would reject its moments.
    qmomkit::RealizabilityPolicy unknown_mode;
    unknown_mode.check_mode = static_cast<qmomkit::RealizabilityCheckMode>(7);
    nonnegative.accept_boundary = false;
    assert(prepared_case.state_candidate(at_origin, {nonnegative}).status == qmomkit::StateCandidateStatus::realizability_rejected);
    const qmomkit::CqmomStateCandidate unknown = prepared_case.state_candidate(at_origin, {nonnegative, unknown_mode});
    assert(unknown.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(unknown.message == "CQMOM coordinate 1 realizability policy: Unknown realizability check mode.");
}

void test_cqmom_state_candidate_reports_failures_without_throwing()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    qmomkit::CqmomCase cqmom_case{grid_moment_data(hierarchy, {0.2, 0.3, 0.1, 0.4}, {{-1.0, -1.0, 1.5, 1.5}, {0.25, 2.0, 0.25, 2.0}})};
    cqmom_case.qmom_options.adaptive = false;
    const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
    const qmomkit::CqmomMomentData moments = grid_moment_data(hierarchy, {0.3, 0.2, 0.4, 0.1}, {{0.5, 0.5, 1.5, 1.5}, {-0.5, 2.0, 0.5, 1.0}});
    const auto assert_failed = [](const qmomkit::CqmomStateCandidate& candidate, const qmomkit::StateCandidateStatus status,
                                  const std::optional<qmomkit::CqmomStatus> reconstruction_status)
    {
        assert(candidate.status == status);
        assert(!candidate.ok());
        assert(!candidate.state.has_value());
        assert(candidate.reconstruction_status == reconstruction_status);
        assert(!candidate.message.empty());
    };

    // Moment data that does not fit the hierarchy is reported before the
    // reconstruction, which trusts its input.
    const auto assert_invalid = [&](const qmomkit::CqmomMomentData& candidate_moments, const std::string& message)
    {
        qmomkit::CqmomStateCandidate candidate;
        assert_cqmom_reconstructions(0, [&] { candidate = prepared_case.state_candidate(candidate_moments); });
        assert_failed(candidate, qmomkit::StateCandidateStatus::invalid_input, std::nullopt);
        assert(candidate.message == message);
    };
    qmomkit::CqmomMomentData short_data = moments;
    short_data.values.pop_back();
    assert_invalid(short_data, "CQMOM moment data value count does not match its required CQMOM moment layout.");
    qmomkit::CqmomMomentData nonfinite = moments;
    nonfinite.values[3] = std::numeric_limits<double>::quiet_NaN();
    assert_invalid(nonfinite, "CQMOM moment data values must be finite.");
    const qmomkit::PhaseSpaceHierarchy reordered({2, 2}, {1, 0});
    assert_invalid(grid_moment_data(reordered, {0.3, 0.2, 0.4, 0.1}, {{0.5, 0.5, 1.5, 1.5}, {-0.5, 2.0, 0.5, 1.0}}),
                   "CQMOM moment data layout must match the required CQMOM moment layout of the base hierarchy.");

    // Moment data without number density, as in an empty cell, is empty, also
    // when a check rejects boundary moments: its marginals are the zero measure.
    const qmomkit::CqmomMomentData zero_data{moments.layout, std::vector<double>(moments.values.size(), 0.0)};
    qmomkit::RealizabilityPolicy strict;
    strict.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    strict.accept_boundary = false;
    assert_failed(prepared_case.state_candidate(zero_data), qmomkit::StateCandidateStatus::empty, qmomkit::CqmomStatus::qmom_failed);
    assert_failed(prepared_case.state_candidate(zero_data, {strict, strict}), qmomkit::StateCandidateStatus::empty,
                  qmomkit::CqmomStatus::qmom_failed);

    // It is empty whatever the verdict on its marginals, also when they are
    // not realizable.
    const std::vector<qmomkit::MultiIndex> zero_indices = zero_data.layout.required_indices.to_multi_indices();
    qmomkit::CqmomMomentData unrealizable_zero_data = zero_data;
    unrealizable_zero_data
        .values[static_cast<std::size_t>(std::find(zero_indices.begin(), zero_indices.end(), qmomkit::MultiIndex{1, 0}) - zero_indices.begin())] =
        1.0;
    const qmomkit::CqmomStateCandidate emptied = prepared_case.state_candidate(unrealizable_zero_data, {strict, strict});
    assert_failed(emptied, qmomkit::StateCandidateStatus::empty, qmomkit::CqmomStatus::qmom_failed);
    assert(!emptied.realizability.has_value());

    // A negative variance of the first coordinate fails the fixed
    // reconstruction.
    const std::vector<qmomkit::MultiIndex> indices = moments.layout.required_indices.to_multi_indices();
    const auto position = [&indices](const qmomkit::MultiIndex& index)
    { return static_cast<std::size_t>(std::find(indices.begin(), indices.end(), index) - indices.begin()); };
    qmomkit::CqmomMomentData negative_variance = moments;
    negative_variance.values[position({2, 0})] = 0.1;
    const qmomkit::CqmomStateCandidate failed = prepared_case.state_candidate(negative_variance);
    assert_failed(failed, qmomkit::StateCandidateStatus::reconstruction_failed, qmomkit::CqmomStatus::qmom_failed);

    // The moments of the accepted quadrature can overflow although the given
    // ones do not: the first coordinate reduces to one node at 1e200, whose
    // second moment is 1e400.
    qmomkit::CqmomMomentData overflowing{moments.layout, std::vector<double>(moments.values.size(), 0.0)};
    overflowing.values[position({0, 0})] = 1.0;
    overflowing.values[position({1, 0})] = 1.0e200;
    const qmomkit::CqmomPreparedCase adaptive_case{qmomkit::CqmomCase{overflowing}};
    assert_failed(adaptive_case.state_candidate(overflowing), qmomkit::StateCandidateStatus::reconstruction_failed, qmomkit::CqmomStatus::success);

    // initial_state() is the throwing form of the same operation.
    bool threw = false;
    try
    {
        static_cast<void>(qmomkit::config::with_initial_moments(prepared_case, negative_variance).value().initial_state());
    }
    catch (const std::runtime_error& error)
    {
        threw = std::string(error.what()) == "CQMOM initial state quadrature reconstruction failed: " + failed.message;
    }
    assert(threw);
}

// A hierarchy whose first coordinate is classical and whose second coordinate
// is hyperbolic, both with node count 2, and the moments of six weighted
// points, three at each of two values of the first coordinate.
qmomkit::PhaseSpaceHierarchy classical_then_hyperbolic_hierarchy()
{
    qmomkit::HierarchyFamilies families;
    families.coordinates = {{qmomkit::QmomFamily::classical}, {qmomkit::QmomFamily::hyperbolic}};
    return qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families);
}

qmomkit::RawMomentTensor six_point_moments(const qmomkit::PhaseSpaceHierarchy& hierarchy)
{
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    return {extents, raw_moments_from_terminals(extents, {0.125, 0.25, 0.125, 0.25, 0.125, 0.125},
                                                {{-1.0, -1.0, -1.0, 1.5, 1.5, 1.5}, {-0.5, 0.25, 1.0, -1.0, 0.0, 2.0}})};
}

void test_cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds()
{
    // As for QMOM, bounds on a hyperbolic coordinate are invalid input before
    // any reconstruction, while bounds on a classical coordinate of the same
    // hierarchy are accepted.
    const std::string message = "The hyperbolic QMOM family takes no abscissa bounds.";
    const qmomkit::PhaseSpaceHierarchy hierarchy = classical_then_hyperbolic_hierarchy();
    const qmomkit::RawMomentTensor moments = six_point_moments(hierarchy);
    const auto bounded_case = [&](qmomkit::CqmomAbscissaBounds bounds)
    {
        return cqmom_case_from_tensor(hierarchy, moments, {}, qmomkit::QmomOptions{false}, qmomkit::CqmomDiagnosticLevel::none,
                                      qmomkit::VandermondeSolver::automatic, std::move(bounds));
    };
    assert(qmomkit::compute_cqmom(bounded_case({qmomkit::AbscissaBounds{-2.0, 2.0}, std::nullopt})).ok());

    const qmomkit::CqmomCase bounded_hyperbolic_case = bounded_case({std::nullopt, qmomkit::AbscissaBounds{-2.0, 3.0}});
    const qmomkit::CqmomPreparedCase prepared_case{bounded_hyperbolic_case};
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(prepared_case);
    assert(result.status == qmomkit::CqmomStatus::invalid_input);
    assert(result.message == message);

    const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(bounded_hyperbolic_case.moments);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(candidate.reconstruction_status == qmomkit::CqmomStatus::invalid_input);
    assert(candidate.message == message);
}

void test_cqmom_candidate_layouts_must_match_the_coordinate_families()
{
    // Moment data whose hierarchy differs from the base hierarchy only in the
    // family of one coordinate does not fit the case, although its required
    // indices are those of the base layout.
    const qmomkit::PhaseSpaceHierarchy hierarchy = classical_then_hyperbolic_hierarchy();
    const qmomkit::CqmomCase cqmom_case = cqmom_case_from_tensor(hierarchy, six_point_moments(hierarchy));
    const qmomkit::CqmomPreparedCase prepared_case{cqmom_case};
    const qmomkit::CqmomMomentData& moments = cqmom_case.moments;
    assert(prepared_case.state_candidate(moments).ok());
    assert(qmomkit::config::with_initial_moments(prepared_case, moments).ok());

    qmomkit::CqmomMomentData relabeled = moments;
    relabeled.layout.hierarchy = qmomkit::PhaseSpaceHierarchy({2, 2});
    const std::string message = "CQMOM moment data layout must match the required CQMOM moment layout of the base hierarchy.";
    const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(relabeled);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(!candidate.reconstruction_status.has_value());
    assert(candidate.message == message);

    const auto replaced = qmomkit::config::with_initial_moments(prepared_case, relabeled);
    assert(!replaced.ok());
    assert(replaced.error() == "Unable to replace CQMOM initial moments: " + message);
}

void test_cqmom_coordinate_policy_reads_the_moments_of_a_hyperbolic_coordinate()
{
    // The marginal of a hyperbolic coordinate with node count 2 holds its
    // moments up to order 4. With m_4 = 0 and m_2 > 0, m_0 m_4 < m_2^2, so those
    // five moments are not realizable, while the first four are the moments of
    // three points. A policy on the hyperbolic coordinate rejects the moments
    // before any reconstruction; as a classical coordinate, whose layout ends at
    // m_3, the same tensor passes the same policy.
    const qmomkit::PhaseSpaceHierarchy hyperbolic = classical_then_hyperbolic_hierarchy();
    const qmomkit::PhaseSpaceHierarchy classical({2, 2});
    qmomkit::RawMomentTensor moments = six_point_moments(hyperbolic);
    moments.values[qmomkit::flatten_multi_index({0, 4}, moments.extents)] = 0.0;
    qmomkit::RealizabilityPolicy policy;
    policy.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;

    const qmomkit::CqmomPreparedCase hyperbolic_case{cqmom_case_from_tensor(hyperbolic, six_point_moments(hyperbolic))};
    const qmomkit::CqmomStateCandidate rejected = hyperbolic_case.state_candidate(
        qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hyperbolic)), {std::nullopt, policy});
    assert(rejected.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(rejected.rejected_coordinate == std::optional<std::size_t>(1));
    assert(!rejected.reconstruction_status.has_value());

    const qmomkit::CqmomPreparedCase classical_case{cqmom_case_from_tensor(classical, six_point_moments(hyperbolic))};
    assert(classical_case
               .state_candidate(qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(classical)), {std::nullopt, policy})
               .ok());
}

void test_cqmom_diagnostics_carry_the_chyqmom_flags()
{
    // The child statistics of the first weighted points take the limiter only,
    // and those of the second the projection only. The public record of the
    // first chyqmom coordinate in conditioning order reports each flag.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::chyqmom;
    families.coordinates[1].family = qmomkit::QmomFamily::chyqmom;
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families);
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    struct FlagCase
    {
        std::vector<double> weights;
        std::vector<std::vector<double>> abscissas;
        bool limited = false;
        bool projected = false;
    };
    const std::vector<FlagCase> cases{
        {{0.125, 0.5, 0.125, 0.25}, {{0.75, -2.5, -1.5, 3.0}, {-0.75, 1.5, 2.75, -2.0}}, true, false},
        {{0.125, 0.125, 0.125, 0.625}, {{-1.0, -1.75, 3.0, 2.25}, {2.0, 3.0, 0.25, -0.75}}, false, true},
    };
    for (const FlagCase& flag_case : cases)
    {
        const qmomkit::RawMomentTensor moments{extents, raw_moments_from_terminals(extents, flag_case.weights, flag_case.abscissas)};
        const qmomkit::CqmomResult detailed = qmomkit::compute_cqmom(
            cqmom_case_from_tensor(hierarchy, moments, {}, qmomkit::QmomOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed));
        assert(detailed.ok() && detailed.diagnostics.size() > 1);
        assert(detailed.diagnostics.front().conditioning_level == 0);
        assert(detailed.diagnostics.front().chyqmom_limited == flag_case.limited);
        assert(detailed.diagnostics.front().chyqmom_projected == flag_case.projected);
    }
}

void test_cqmom_diagnostics_carry_the_flags_of_three_chyqmom_coordinates()
{
    // With three chyqmom coordinates, the public record of the first in
    // conditioning order reports the limiter of the statistics of the third
    // coordinate, for the weighted points whose third coordinate takes it in
    // the order 0, 1, 2, the projection of those statistics, for the points
    // whose second coordinate takes it in the order 0, 1, 2 and that are taken
    // in the order 0, 2, 1, and a conditional correlation set to +1 or -1, for
    // points on the plane w = 1/4 - u/2 + 2 v.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(3)};
    for (qmomkit::CoordinateFamily& coordinate : families.coordinates)
    {
        coordinate.family = qmomkit::QmomFamily::chyqmom;
    }
    struct FlagCase
    {
        std::vector<std::size_t> order;
        std::vector<double> weights;
        std::vector<std::vector<double>> abscissas;
        bool third_limited = false;
        bool third_projected = false;
        bool correlation_limited = false;
    };
    const std::vector<FlagCase> cases{
        {{0, 1, 2},
         {0.5, 0.875, 0.25, 0.125, 1.0, 1.0},
         {{-1.0, -0.25, 0.5, -2.0, 1.0, -1.5}, {-2.5, 0.75, 2.0, -1.5, -2.0, 0.25}, {-1.75, -1.5, -2.25, 2.75, -1.25, -0.25}},
         true,
         false,
         false},
        {{0, 2, 1},
         {0.625, 1.0, 0.125, 1.0, 1.0, 0.5},
         {{2.5, -1.25, 0.5, -1.5, -1.25, 2.75}, {-2.25, 0.5, -0.5, -2.0, 0.0, -1.5}, {1.75, 2.75, -1.0, 1.0, -3.0, 1.75}},
         false,
         true,
         false},
        {{0, 1, 2},
         {0.625, 0.125, 0.125, 0.125},
         {{-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.875, -2.0, -0.75, -6.875}},
         false,
         false,
         true},
    };
    for (const FlagCase& flag_case : cases)
    {
        const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, flag_case.order, families);
        const std::vector<std::size_t> extents = hierarchy.moment_extents();
        const qmomkit::RawMomentTensor moments{extents, raw_moments_from_terminals(extents, flag_case.weights, flag_case.abscissas)};
        const qmomkit::CqmomResult detailed = qmomkit::compute_cqmom(
            cqmom_case_from_tensor(hierarchy, moments, {}, qmomkit::QmomOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed));
        assert(detailed.ok() && detailed.diagnostics.size() > 1);
        const qmomkit::CqmomDiagnostics& record = detailed.diagnostics.front();
        assert(record.conditioning_level == 0);
        assert(record.chyqmom_third_limited == flag_case.third_limited);
        assert(record.chyqmom_third_projected == flag_case.third_projected);
        assert(record.chyqmom_correlation_limited == flag_case.correlation_limited);
    }
}

void test_cqmom_diagnostics_carry_the_chyqmom_flags_of_every_parent_node()
{
    // Under a classical parent of node count 2, the public record of each
    // branch of the first chyqmom coordinate, found by its parent path, carries
    // the flags of its own parent node. In two coordinates, the weighted points
    // at the parent value 1 take the limiter and those at -1/2 do not. In
    // three, the points at 1 lie on the plane w = 1/4 - u/2 + 2 v, which sets
    // the conditional correlation to +1 or -1, and those at -1/2 do not.
    using qmomkit::QmomFamily;
    const auto families_of = [](const std::vector<QmomFamily>& families)
    {
        qmomkit::HierarchyFamilies result{std::vector<qmomkit::CoordinateFamily>(families.size())};
        for (std::size_t dimension = 0; dimension < families.size(); ++dimension)
        {
            result.coordinates[dimension].family = families[dimension];
        }
        return result;
    };
    const std::vector<double> parent{-0.5, -0.5, -0.5, -0.5, 1.0, 1.0, 1.0, 1.0};
    const std::vector<double> u{-0.75, 0.5, 1.0, 2.25, 0.75, -2.5, -1.5, 3.0};
    const std::vector<double> v{-1.75, -1.0, -0.25, -3.0, -0.75, 1.5, 2.75, -2.0};
    const std::vector<double> weights{0.3125, 0.0625, 0.0625, 0.0625, 0.03125, 0.125, 0.03125, 0.0625};
    const qmomkit::PhaseSpaceHierarchy hierarchy_2d({2, 2, 2}, {0, 1, 2},
                                                    families_of({QmomFamily::classical, QmomFamily::chyqmom, QmomFamily::chyqmom}));
    const std::vector<std::size_t> extents_2d = hierarchy_2d.moment_extents();
    const qmomkit::CqmomResult result_2d =
        qmomkit::compute_cqmom(cqmom_case_from_tensor(hierarchy_2d, {extents_2d, raw_moments_from_terminals(extents_2d, weights, {parent, u, v})}, {},
                                                      qmomkit::QmomOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed));
    assert(result_2d.ok());

    // The points at 1 are those at -1/2, on the plane w = 1/4 - u/2 + 2 v.
    const std::vector<double> u_3d{-0.75, 0.5, 1.0, 2.25, -0.75, 0.5, 1.0, 2.25};
    const std::vector<double> v_3d{-1.75, -1.0, -0.25, -3.0, -1.75, -1.0, -0.25, -3.0};
    const std::vector<double> w_3d{-2.75, -1.25, -3.0, -3.0, -2.875, -2.0, -0.75, -6.875};
    const std::vector<double> weights_3d{0.3125, 0.0625, 0.0625, 0.0625, 0.15625, 0.03125, 0.03125, 0.03125};
    const qmomkit::PhaseSpaceHierarchy hierarchy_3d(
        {2, 2, 2, 2}, {0, 1, 2, 3}, families_of({QmomFamily::classical, QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom}));
    const std::vector<std::size_t> extents_3d = hierarchy_3d.moment_extents();
    const qmomkit::CqmomResult result_3d = qmomkit::compute_cqmom(
        cqmom_case_from_tensor(hierarchy_3d, {extents_3d, raw_moments_from_terminals(extents_3d, weights_3d, {parent, u_3d, v_3d, w_3d})}, {},
                               qmomkit::QmomOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed));
    assert(result_3d.ok());

    for (const std::size_t node : {std::size_t{0}, std::size_t{1}})
    {
        const qmomkit::ConditioningPath path({node});
        const auto record_2d = std::find_if(result_2d.diagnostics.begin(), result_2d.diagnostics.end(),
                                            [&path](const qmomkit::CqmomDiagnostics& record) { return record.parent_path == path; });
        assert(record_2d != result_2d.diagnostics.end() && record_2d->conditioning_level == 1);
        assert(record_2d->chyqmom_limited == (node == 1));
        const auto record_3d = std::find_if(result_3d.diagnostics.begin(), result_3d.diagnostics.end(),
                                            [&path](const qmomkit::CqmomDiagnostics& record) { return record.parent_path == path; });
        assert(record_3d != result_3d.diagnostics.end() && record_3d->conditioning_level == 1);
        assert(record_3d->chyqmom_correlation_limited == (node == 1));
    }
}

void test_cqmom_moment_layout_two_dimensional_reduced_set()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);

    assert(layout.hierarchy.number_of_dimensions() == 2);
    assert(layout.hierarchy.node_counts() == std::vector<std::size_t>({2, 2}));
    assert(layout.hierarchy.conditioning_order() == std::vector<std::size_t>({0, 1}));
    assert_indices_equal(layout.required_indices,
                         std::vector<qmomkit::MultiIndex>({{0, 0}, {1, 0}, {2, 0}, {3, 0}, {0, 1}, {0, 2}, {0, 3}, {1, 1}, {1, 2}, {1, 3}}));
    assert_unique_indices(layout.required_indices);
}

void test_cqmom_moment_layout_three_dimensional_recursive_indices()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);

    std::vector<qmomkit::MultiIndex> expected;
    for (std::size_t i = 0; i < 4; ++i)
    {
        append_unique(expected, {i, 0, 0});
    }
    for (std::size_t i = 0; i < 2; ++i)
    {
        for (std::size_t j = 0; j < 4; ++j)
        {
            append_unique(expected, {i, j, 0});
        }
    }
    for (std::size_t i = 0; i < 2; ++i)
    {
        for (std::size_t j = 0; j < 2; ++j)
        {
            for (std::size_t k = 0; k < 4; ++k)
            {
                append_unique(expected, {i, j, k});
            }
        }
    }

    assert(expected.size() == 22);
    assert_indices_equal(layout.required_indices, expected);
    assert_unique_indices(layout.required_indices);
}

void test_cqmom_moment_layout_non_identity_conditioning_order()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);

    std::vector<qmomkit::MultiIndex> expected;
    for (std::size_t order_dim2 = 0; order_dim2 < 4; ++order_dim2)
    {
        append_unique(expected, {0, 0, order_dim2});
    }
    for (std::size_t order_dim2 = 0; order_dim2 < 2; ++order_dim2)
    {
        for (std::size_t order_dim0 = 0; order_dim0 < 4; ++order_dim0)
        {
            append_unique(expected, {order_dim0, 0, order_dim2});
        }
    }
    for (std::size_t order_dim2 = 0; order_dim2 < 2; ++order_dim2)
    {
        for (std::size_t order_dim0 = 0; order_dim0 < 2; ++order_dim0)
        {
            for (std::size_t order_dim1 = 0; order_dim1 < 4; ++order_dim1)
            {
                append_unique(expected, {order_dim0, order_dim1, order_dim2});
            }
        }
    }

    assert(layout.hierarchy.conditioning_order() == std::vector<std::size_t>({2, 0, 1}));
    assert(expected.size() == 22);
    assert_indices_equal(layout.required_indices, expected);
    assert_unique_indices(layout.required_indices);
}

void test_cqmom_moment_layout_unequal_node_counts()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 4});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);

    assert(layout.hierarchy.node_counts() == std::vector<std::size_t>({2, 3, 4}));
    assert(layout.required_indices.size() == 56);
    assert(contains_index(layout.required_indices, {3, 0, 0}));
    assert(!contains_index(layout.required_indices, {4, 0, 0}));
    assert(contains_index(layout.required_indices, {1, 5, 0}));
    assert(!contains_index(layout.required_indices, {2, 5, 0}));
    assert(contains_index(layout.required_indices, {1, 2, 7}));
    assert(!contains_index(layout.required_indices, {1, 3, 7}));
    assert_unique_indices(layout.required_indices);
}

void test_extract_cqmom_moments_takes_required_tensor_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> extents{4, 4};
    const qmomkit::RawMomentTensor moment_tensor{extents, indexed_values(extents)};

    const qmomkit::CqmomMomentData selected = qmomkit::extract_cqmom_moments(moment_tensor, layout);

    assert(selected.layout.required_indices == layout.required_indices);
    assert(selected.values.size() == layout.required_indices.size());
    for (std::size_t offset = 0; offset < layout.required_indices.size(); ++offset)
    {
        const qmomkit::MultiIndexView index = layout.required_indices[offset];
        const double expected = moment_tensor.values[qmomkit::flatten_multi_index(index, moment_tensor.extents)];
        assert(selected.values[offset] == expected);
        assert(selected.contains_required_index(index));
        assert(selected.moment(index) == expected);
    }
    assert(!selected.contains_required_index({2, 2}));
    assert_throws_out_of_range([&selected]() { (void)selected.moment({2, 2}); });
}

void test_cqmom_moment_data_lookup_reflects_public_value_updates()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> extents{4, 4};
    qmomkit::CqmomMomentData selected = qmomkit::extract_cqmom_moments({extents, indexed_values(extents)}, layout);

    assert(selected.moment({1, 0}) == 14.0);
    selected.values[1] = 1234.0;
    assert(selected.moment({1, 0}) == 1234.0);
    assert(!selected.contains_required_index({0}));
}

void test_extract_cqmom_moments_respects_non_identity_conditioning_order()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> extents{4, 4, 4};
    const qmomkit::RawMomentTensor moment_tensor{extents, indexed_values(extents)};

    const qmomkit::CqmomMomentData selected = qmomkit::extract_cqmom_moments(moment_tensor, layout);

    assert(selected.values.size() == 22);
    for (std::size_t offset = 0; offset < layout.required_indices.size(); ++offset)
    {
        const qmomkit::MultiIndexView index = layout.required_indices[offset];
        assert(selected.values[offset] == moment_tensor.values[qmomkit::flatten_multi_index(index, moment_tensor.extents)]);
    }
    assert(selected.moment({0, 0, 3}) == moment_tensor.values[qmomkit::flatten_multi_index({0, 0, 3}, moment_tensor.extents)]);
    assert(selected.moment({3, 0, 1}) == moment_tensor.values[qmomkit::flatten_multi_index({3, 0, 1}, moment_tensor.extents)]);
    assert(selected.moment({1, 3, 1}) == moment_tensor.values[qmomkit::flatten_multi_index({1, 3, 1}, moment_tensor.extents)]);
}

void test_extract_cqmom_moments_handles_unequal_node_counts()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 4});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> extents{4, 6, 8};
    const qmomkit::RawMomentTensor moment_tensor{extents, indexed_values(extents)};

    const qmomkit::CqmomMomentData selected = qmomkit::extract_cqmom_moments(moment_tensor, layout);

    assert(selected.values.size() == 56);
    assert(selected.moment({3, 0, 0}) == moment_tensor.values[qmomkit::flatten_multi_index({3, 0, 0}, moment_tensor.extents)]);
    assert(selected.moment({1, 5, 0}) == moment_tensor.values[qmomkit::flatten_multi_index({1, 5, 0}, moment_tensor.extents)]);
    assert(selected.moment({1, 2, 7}) == moment_tensor.values[qmomkit::flatten_multi_index({1, 2, 7}, moment_tensor.extents)]);
}

void test_extract_cqmom_moments_reports_missing_tensor_moment()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> extents{3, 4};
    const qmomkit::RawMomentTensor moment_tensor{extents, indexed_values(extents)};

    assert_throws_out_of_range([&moment_tensor, &layout]() { (void)qmomkit::extract_cqmom_moments(moment_tensor, layout); });
}

void test_create_cqmom_moment_data_converts_valid_selected_result()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::RawMomentRequest request{layout.required_indices.to_multi_indices()};
    const qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result(request, indexed_count_values(layout.required_indices.size()));

    const qmomkit::CqmomMomentData data = qmomkit::create_cqmom_moment_data(layout, selected);

    assert(data.layout.required_indices == layout.required_indices);
    assert(data.values == selected.values);
    assert(data.moment(layout.required_indices[0]) == selected.values.front());
}

void test_create_cqmom_moment_data_rejects_failed_selected_result()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result({layout.required_indices.to_multi_indices()}, indexed_count_values(layout.required_indices.size()));
    selected.status = qmomkit::RawMomentStatus::invalid_input;
    selected.message = "failed upstream";

    assert_throws_invalid_argument([&layout, &selected]() { (void)qmomkit::create_cqmom_moment_data(layout, selected); });
}

void test_create_cqmom_moment_data_rejects_index_order_mismatch()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::RawMomentRequest request{layout.required_indices.to_multi_indices()};
    std::swap(request.indices.front(), request.indices.back());
    const qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result(request, indexed_count_values(layout.required_indices.size()));

    assert_throws_invalid_argument([&layout, &selected]() { (void)qmomkit::create_cqmom_moment_data(layout, selected); });
}

void test_create_cqmom_moment_data_rejects_missing_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result({layout.required_indices.to_multi_indices()}, indexed_count_values(layout.required_indices.size()));
    selected.values.pop_back();

    assert_throws_invalid_argument([&layout, &selected]() { (void)qmomkit::create_cqmom_moment_data(layout, selected); });
}

void test_create_cqmom_moment_data_rejects_extra_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result({layout.required_indices.to_multi_indices()}, indexed_count_values(layout.required_indices.size()));
    selected.values.push_back(123.0);

    assert_throws_invalid_argument([&layout, &selected]() { (void)qmomkit::create_cqmom_moment_data(layout, selected); });
}

void test_create_cqmom_moment_data_rejects_non_finite_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::SelectedRawMomentResult selected =
        qmomkit::make_selected_raw_moment_result({layout.required_indices.to_multi_indices()}, indexed_count_values(layout.required_indices.size()));
    selected.values.front() = std::numeric_limits<double>::infinity();

    assert_throws_invalid_argument([&layout, &selected]() { (void)qmomkit::create_cqmom_moment_data(layout, selected); });
}

void test_create_cqmom_moment_data_from_independent_product_selected_moments()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::IndependentProductDistribution product{{qmomkit::GammaDistribution{1.5, 0.5}, qmomkit::BetaDistribution{2.0, 3.0}}, 2.0};

    const qmomkit::SelectedRawMomentResult selected =
        qmomkit::compute_raw_moments(product, qmomkit::RawMomentRequest{layout.required_indices.to_multi_indices()});
    const qmomkit::CqmomMomentData data = qmomkit::create_cqmom_moment_data(layout, selected);
    const qmomkit::TensorMomentResult tensor_result = qmomkit::compute_raw_moments(product, {3, 3});
    const qmomkit::CqmomMomentData required_moment_data = qmomkit::extract_cqmom_moments(tensor_result.moments, layout);

    assert(selected.ok());
    assert(tensor_result.ok());
    assert(data.layout.required_indices == layout.required_indices);
    assert(data.values.size() == required_moment_data.values.size());
    for (std::size_t index = 0; index < data.values.size(); ++index)
    {
        assert_near(data.values[index], required_moment_data.values[index], 1.0e-12);
    }
}

void test_cqmom_case_public_api_rejects_missing_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    qmomkit::CqmomMomentData moment_data = moment_data_from_tensor(hierarchy, {extents, indexed_values(extents)});
    moment_data.values.pop_back();

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomCase{moment_data});

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::invalid_input);
    assert(result.message == "CQMOM moment data values must match the layout size.");
}

void test_cqmom_case_public_api_rejects_non_finite_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    qmomkit::CqmomMomentData moment_data = moment_data_from_tensor(hierarchy, {extents, indexed_values(extents)});
    moment_data.values.front() = std::numeric_limits<double>::infinity();

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomCase{moment_data});

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::invalid_input);
    assert(result.message == "CQMOM moment data values must be finite.");
}

void test_cqmom_case_public_api_rejects_invalid_options()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const qmomkit::CqmomMomentData moment_data = moment_data_from_tensor(hierarchy, {extents, indexed_values(extents)});
    qmomkit::CqmomCase cqmom_case{moment_data};
    cqmom_case.conditional_options.singular_tolerance = 0.0;

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::invalid_input);
    assert(!result.message.empty());
}

void test_cqmom_case_public_api_rejects_incompatible_layout()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});
    const qmomkit::PhaseSpaceHierarchy incompatible_hierarchy({2, 2, 2}, {2, 0, 1});
    const qmomkit::CqmomMomentData moment_data = moment_data_from_tensor(incompatible_hierarchy, {{4, 4, 4}, indexed_values({4, 4, 4})});
    qmomkit::CqmomCase cqmom_case{moment_data};
    cqmom_case.moments.layout.hierarchy = hierarchy;

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::invalid_input);
    assert(result.message == "CQMOM moment data layout must match the recursive hierarchy.");
}

template <typename Case> void assert_cqmom_rejects_unrepresentable_required_moment_extent(const Case& cqmom_case)
{
    bool leaked_length_error = false;
    try
    {
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
        assert(!result.ok());
        assert(result.status == qmomkit::CqmomStatus::invalid_input);
        assert(result.message == "CQMOM node count is too large to derive the required moment extent.");
    }
    catch (const std::length_error&)
    {
        leaked_length_error = true;
    }
    assert(!leaked_length_error);
}

void test_cqmom_public_api_rejects_unrepresentable_required_moment_extent_before_storage()
{
    const std::size_t node_count = std::numeric_limits<std::size_t>::max() / 2 + 1;
    const qmomkit::PhaseSpaceHierarchy hierarchy({node_count});

    const qmomkit::CqmomMomentData moments{{hierarchy, {}}, {}};
    const qmomkit::CqmomCase cqmom_case{moments};
    assert_cqmom_rejects_unrepresentable_required_moment_extent(cqmom_case);
}

void test_qmom_public_api_matches_wheeler()
{
    // Public-wrapper consistency: the public result must preserve the underlying Wheeler result; analytical Wheeler correctness is verified
    // separately.
    const std::vector<double> moments = raw_moments_1d({-0.5, 1.75}, {0.25, 0.75}, 4);

    const qmomkit::QmomResult qmom = qmomkit::compute_qmom(qmomkit::MomentSet(moments), 2);
    const qmomkit::Quadrature1D wheeler = qmomkit::compute_quadrature(qmomkit::MomentSet(moments), 2);

    assert(qmom.ok());
    assert(wheeler.ok());
    assert(qmom.abscissas.size() == 2);
    for (std::size_t node = 0; node < qmom.abscissas.size(); ++node)
    {
        assert_near(qmom.abscissas[node], wheeler.abscissas[node], 1.0e-13);
        assert_near(qmom.weights[node], wheeler.weights[node], 1.0e-13);
    }
}

using ReconstructionCounters = qmomkit::internal::performance::ReconstructionCounters;

// Counts one kind of reconstruction work of a call, such as
// &ReconstructionCounters::qmom_reconstructions, in instrumented builds;
// elsewhere the count is not checked.
template <typename Function>
void assert_reconstruction_count(std::size_t ReconstructionCounters::* const counter, const std::size_t expected, Function function)
{
    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        function();
    }
    if (qmomkit::internal::performance::enabled())
    {
        assert(session.snapshot().reconstruction.*counter == expected);
    }
}

void test_qmom_state_candidate_matches_initial_state()
{
    // A state from other moments is the quadrature of those moments, with the
    // node count, options and bounds of the case, and the moments of that
    // quadrature, as many as were given. The moments of the case give the
    // state of initial_state().
    qmomkit::QmomOptions options;
    options.rmin = 1.0e-8;
    const qmomkit::AbscissaBounds bounds{-1.0, 4.0};
    const qmomkit::QmomCase qmom_case{qmomkit::MomentSet(raw_moments_1d({-0.5, 1.75}, {0.25, 0.75}, 4)), 2, options, bounds};
    const qmomkit::MomentSet other(raw_moments_1d({0.25, 3.0}, {0.6, 0.4}, 6));
    qmomkit::QmomStateCandidate from_other;
    assert_reconstruction_count(&ReconstructionCounters::qmom_reconstructions, 1, [&] { from_other = qmom_case.state_candidate(other); });
    assert(from_other.ok());
    assert(!from_other.realizability.has_value());
    assert(from_other.reconstruction_status == qmomkit::QmomStatus::success);
    assert(from_other.message.empty());

    const qmomkit::QmomResult quadrature = qmomkit::compute_qmom(other, 2, options, bounds);
    const qmomkit::QmomState& state = *from_other.state;
    assert(state.quadrature().abscissas == quadrature.abscissas);
    assert(state.quadrature().weights == quadrature.weights);
    assert(state.moment_values() ==
           qmomkit::reconstruct_raw_moments(qmomkit::Quadrature1D{quadrature.abscissas, quadrature.weights, qmomkit::QuadratureStatus::success, ""},
                                            other.size()));
    assert(state.moment_values().size() == 6);
    assert(state.maximum_node_count() == 2);
    assert(state.qmom_options().rmin == options.rmin);
    assert(state.abscissa_bounds()->lower == bounds.lower);
    assert(state.abscissa_bounds()->upper == bounds.upper);

    const qmomkit::QmomStateCandidate own = qmom_case.state_candidate(qmom_case.moments);
    const qmomkit::QmomState initial = qmom_case.initial_state();
    assert(own.state->moment_values() == initial.moment_values());
    assert(own.state->quadrature().abscissas == initial.quadrature().abscissas);
    assert(own.state->quadrature().weights == initial.quadrature().weights);

    // The bounds of the case apply to the reconstruction: two points at 5 and
    // 6 lie outside them, as does any rule for their moments.
    assert(qmom_case.state_candidate(qmomkit::MomentSet(raw_moments_1d({5.0, 6.0}, {0.5, 0.5}, 4))).status ==
           qmomkit::StateCandidateStatus::reconstruction_failed);
}

void test_qmom_state_candidate_applies_the_realizability_policy()
{
    // A point at -1 is realizable on the real line, so the reconstruction
    // accepts it; only a requested check on a nonnegative support rejects it,
    // before any reconstruction.
    const qmomkit::QmomCase qmom_case{qmomkit::MomentSet{1.0, 0.0}, 1};
    const qmomkit::MomentSet negative_point{2.0, -2.0};
    qmomkit::RealizabilityPolicy nonnegative;
    nonnegative.support = qmomkit::MomentSupport::nonnegative;
    assert(qmom_case.state_candidate(negative_point).ok());
    const qmomkit::QmomStateCandidate unchecked = qmom_case.state_candidate(negative_point, nonnegative);
    assert(unchecked.ok());
    assert(!unchecked.realizability.has_value());

    for (const qmomkit::RealizabilityCheckMode mode : {qmomkit::RealizabilityCheckMode::FinalOnly, qmomkit::RealizabilityCheckMode::EveryStage})
    {
        nonnegative.check_mode = mode;
        qmomkit::QmomStateCandidate rejected;
        assert_reconstruction_count(&ReconstructionCounters::qmom_reconstructions, 0,
                                    [&] { rejected = qmom_case.state_candidate(negative_point, nonnegative); });
        assert(rejected.status == qmomkit::StateCandidateStatus::realizability_rejected);
        assert(!rejected.state.has_value());
        assert(rejected.realizability->status == qmomkit::RealizabilityStatus::not_realizable);
        assert(!rejected.reconstruction_status.has_value());
        assert(rejected.message == rejected.realizability->message);
    }

    // An interval is read only for a bounded-interval support: a point at 2
    // is nonnegative whatever interval the policy also holds.
    nonnegative.interval = qmomkit::BoundedInterval{0.0, 1.0};
    const qmomkit::QmomStateCandidate accepted = qmom_case.state_candidate(qmomkit::MomentSet{1.0, 2.0}, nonnegative);
    assert(accepted.ok());
    assert(accepted.realizability->status == qmomkit::RealizabilityStatus::strictly_realizable);

    // A point at 0 is on the boundary of that support: accepted unless boundary
    // moments are excluded, and the verdict is kept either way.
    const qmomkit::MomentSet origin_point{2.0, 0.0};
    const qmomkit::QmomStateCandidate boundary = qmom_case.state_candidate(origin_point, nonnegative);
    assert(boundary.ok());
    assert(boundary.realizability->status == qmomkit::RealizabilityStatus::boundary);
    nonnegative.accept_boundary = false;
    const qmomkit::QmomStateCandidate strict_only = qmom_case.state_candidate(origin_point, nonnegative);
    assert(strict_only.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(strict_only.realizability->status == qmomkit::RealizabilityStatus::boundary);

    // A bounded interval is checked against its bounds, and a policy without
    // them is invalid input.
    qmomkit::RealizabilityPolicy unit_interval;
    unit_interval.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    unit_interval.support = qmomkit::MomentSupport::bounded_interval;
    const qmomkit::QmomStateCandidate no_bounds = qmom_case.state_candidate(qmomkit::MomentSet{1.0, 2.0}, unit_interval);
    assert(no_bounds.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(no_bounds.message == "QMOM realizability policy: A bounded-interval realizability policy requires an interval.");
    assert(!no_bounds.realizability.has_value());

    // An invalid policy is invalid input whatever the moments, also when they
    // are too few for the node count, and a check mode outside the enumeration
    // is invalid rather than applied.
    assert(qmom_case.state_candidate(qmomkit::MomentSet{1.0}, unit_interval).message == no_bounds.message);
    qmomkit::RealizabilityPolicy unknown_mode;
    unknown_mode.check_mode = static_cast<qmomkit::RealizabilityCheckMode>(7);
    const qmomkit::QmomStateCandidate unknown = qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.5}, unknown_mode);
    assert(unknown.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(unknown.message == "QMOM realizability policy: Unknown realizability check mode.");
    unit_interval.interval = qmomkit::BoundedInterval{0.0, 1.0};
    assert(qmom_case.state_candidate(qmomkit::MomentSet{1.0, 2.0}, unit_interval).status == qmomkit::StateCandidateStatus::realizability_rejected);
    const qmomkit::QmomStateCandidate inside = qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.5}, unit_interval);
    assert(inside.ok());
    assert(inside.realizability->status == qmomkit::RealizabilityStatus::strictly_realizable);

    // The tolerance of the policy applies: with 0.4, the middle eigenvalue of
    // the standardized H_2 of two points at -1 and 1 is indeterminate, which
    // is not accepted.
    const qmomkit::QmomCase two_node_case{qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0}, 2};
    qmomkit::RealizabilityPolicy coarse;
    coarse.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    const qmomkit::MomentSet two_points{1.0, 0.0, 1.0, 0.0, 1.0};
    assert(two_node_case.state_candidate(two_points, coarse).ok());
    coarse.options.tolerance = 0.4;
    const qmomkit::QmomStateCandidate indeterminate = two_node_case.state_candidate(two_points, coarse);
    assert(indeterminate.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(indeterminate.realizability->status == qmomkit::RealizabilityStatus::numerically_indeterminate);
    coarse.accept_indeterminate = true;
    assert(two_node_case.state_candidate(two_points, coarse).ok());

    // An adaptive reconstruction keeps the nodes the moments support, so a
    // negative variance gives a single node at the mean without a check; the
    // check rejects it.
    const qmomkit::MomentSet negative_variance{1.0, 0.0, -1.0, 0.0};
    assert(two_node_case.state_candidate(negative_variance).state->active_node_count() == 1);
    qmomkit::RealizabilityPolicy real_line;
    real_line.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    assert(two_node_case.state_candidate(negative_variance, real_line).status == qmomkit::StateCandidateStatus::realizability_rejected);
}

void test_qmom_state_candidate_accepts_indeterminate_moments_when_allowed()
{
    // A log-normal with sigma = 0.05 has 12 moments that six-node Wheeler
    // inverts to rounding, but too few digits for the realizability check to
    // decide at order 11: the verdict is indeterminate.
    const qmomkit::RawMomentResult narrow = qmomkit::compute_raw_moments(qmomkit::LogNormalDistribution{0.0, 0.05}, 11);
    assert(narrow.ok());
    const qmomkit::QmomCase six_node_case{narrow.moments, 6};

    qmomkit::RealizabilityPolicy policy;
    policy.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    policy.support = qmomkit::MomentSupport::nonnegative;
    const qmomkit::QmomStateCandidate rejected = six_node_case.state_candidate(narrow.moments, policy);
    assert(rejected.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(rejected.realizability->status == qmomkit::RealizabilityStatus::numerically_indeterminate);

    policy.accept_indeterminate = true;
    const qmomkit::QmomStateCandidate accepted = six_node_case.state_candidate(narrow.moments, policy);
    assert(accepted.ok());
    assert(accepted.state->active_node_count() == 6);
    for (std::size_t k = 0; k < narrow.moments.size(); ++k)
    {
        assert(std::abs(accepted.state->moment_values()[k] / narrow.moments[k] - 1.0) < 1.0e-13);
    }
}

void test_qmom_state_candidate_reports_failures_without_throwing()
{
    qmomkit::QmomOptions fixed;
    fixed.adaptive = false;
    const qmomkit::QmomCase qmom_case{qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0}, 2, fixed};
    qmomkit::RealizabilityPolicy real_line;
    real_line.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    const auto assert_failed = [](const qmomkit::QmomStateCandidate& candidate, const qmomkit::StateCandidateStatus status,
                                  const std::optional<qmomkit::QmomStatus> reconstruction_status)
    {
        assert(candidate.status == status);
        assert(!candidate.ok());
        assert(!candidate.state.has_value());
        assert(candidate.reconstruction_status == reconstruction_status);
        assert(!candidate.message.empty());
    };

    // Too few moments are invalid input, checked or not; non-finite moments
    // are, even above order 2n - 1, which the reconstruction does not read.
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.0, -1.0}), qmomkit::StateCandidateStatus::invalid_input,
                  qmomkit::QmomStatus::invalid_input);
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.0, -1.0}, real_line), qmomkit::StateCandidateStatus::invalid_input,
                  qmomkit::QmomStatus::invalid_input);
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, std::numeric_limits<double>::quiet_NaN()}),
                  qmomkit::StateCandidateStatus::invalid_input, std::nullopt);

    // Moments without number density, as in an empty cell, are empty rather
    // than failed, with or without a check, also when the check rejects
    // boundary moments: such moments are boundary-realizable.
    qmomkit::RealizabilityPolicy strict = real_line;
    strict.accept_boundary = false;
    for (const qmomkit::MomentSet& empty_moments : {qmomkit::MomentSet{0.0, 0.0, 0.0, 0.0}, qmomkit::MomentSet{1.0e-31, 0.0, 0.0, 0.0}})
    {
        assert_failed(qmom_case.state_candidate(empty_moments), qmomkit::StateCandidateStatus::empty, qmomkit::QmomStatus::not_realizable);
        assert_failed(qmom_case.state_candidate(empty_moments, real_line), qmomkit::StateCandidateStatus::empty, qmomkit::QmomStatus::not_realizable);
        const qmomkit::QmomStateCandidate strictly_checked = qmom_case.state_candidate(empty_moments, strict);
        assert_failed(strictly_checked, qmomkit::StateCandidateStatus::empty, qmomkit::QmomStatus::not_realizable);
        assert(strictly_checked.realizability->status == qmomkit::RealizabilityStatus::boundary);
    }
    // Without number density, moments are empty whatever the verdict, also
    // when they are not realizable, as rounding-level moments of a cell
    // emptied by transport can be. A negative m0 is no empty cell, a
    // non-finite moment stays invalid input, and with number density a strict
    // check still rejects boundary moments.
    for (const qmomkit::MomentSet& not_realizable : {qmomkit::MomentSet{0.0, 1.0, 0.0, 0.0}, qmomkit::MomentSet{1.0e-31, 0.0, -1.0e-31, 0.0}})
    {
        const qmomkit::QmomStateCandidate emptied = qmom_case.state_candidate(not_realizable, real_line);
        assert_failed(emptied, qmomkit::StateCandidateStatus::empty, qmomkit::QmomStatus::not_realizable);
        assert(emptied.realizability->status == qmomkit::RealizabilityStatus::not_realizable);
    }
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{-1.0e-31, 0.0, 1.0e-31, 0.0}, real_line),
                  qmomkit::StateCandidateStatus::realizability_rejected, std::nullopt);
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{1.0e-31, std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}, real_line),
                  qmomkit::StateCandidateStatus::invalid_input, std::nullopt);
    assert_failed(qmom_case.state_candidate(qmomkit::MomentSet{1.0e-20, 0.0, 0.0, 0.0}, strict),
                  qmomkit::StateCandidateStatus::realizability_rejected, std::nullopt);

    const qmomkit::QmomStateCandidate negative_variance = qmom_case.state_candidate(qmomkit::MomentSet{1.0, 0.0, -1.0, 0.0});
    assert_failed(negative_variance, qmomkit::StateCandidateStatus::reconstruction_failed, qmomkit::QmomStatus::not_realizable);

    // The moments of the accepted quadrature can overflow although the given
    // ones do not: a single node at 1e200 has a second moment of 1e400.
    const qmomkit::QmomCase adaptive_case{qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0}, 2};
    const qmomkit::QmomStateCandidate overflowing = adaptive_case.state_candidate(qmomkit::MomentSet{1.0, 1.0e200, 0.0, 0.0});
    assert_failed(overflowing, qmomkit::StateCandidateStatus::reconstruction_failed, qmomkit::QmomStatus::success);

    // initial_state() is the throwing form of the same operation.
    bool threw = false;
    try
    {
        static_cast<void>(qmomkit::QmomCase{qmomkit::MomentSet{1.0, 0.0, -1.0, 0.0}, 2, fixed}.initial_state());
    }
    catch (const std::runtime_error& error)
    {
        threw = std::string(error.what()) == "QMOM initial state reconstruction failed: " + negative_variance.message;
    }
    assert(threw);
}

// The message of the std::runtime_error that initial_state() throws, or an
// empty string when it creates a state.
std::string initial_state_error(const qmomkit::QmomCase& qmom_case)
{
    try
    {
        static_cast<void>(qmom_case.initial_state());
    }
    catch (const std::runtime_error& error)
    {
        return error.what();
    }
    return {};
}

void test_qmom_absorbing_lower_requires_abscissa_bounds()
{
    // The lower abscissa bound is the absorbing boundary, so a case with the
    // switch but without bounds creates no state, whatever its family. The
    // same cases without the switch create one.
    const qmomkit::MomentSet exponential{1.0, 1.0, 2.0, 6.0, 24.0};
    const qmomkit::QmomCase classical{exponential, 2};
    qmomkit::QmomCase gamma = classical;
    gamma.family = qmomkit::QmomFamily::generalized;
    gamma.generalized_options = {5, qmomkit::GeneralizedContinuation::gamma};
    qmomkit::QmomCase hyperbolic = classical;
    hyperbolic.family = qmomkit::QmomFamily::hyperbolic;
    const std::string message = "An absorbing lower boundary requires abscissa bounds.";
    for (qmomkit::QmomCase qmom_case : {classical, gamma, hyperbolic})
    {
        assert(qmom_case.state_candidate(exponential).ok());
        qmom_case.absorbing_lower = true;
        const qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(exponential);
        assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
        assert(!candidate.state.has_value());
        assert(!candidate.reconstruction_status.has_value());
        assert(candidate.message == message);
        assert(initial_state_error(qmom_case) == "QMOM initial state reconstruction failed: " + message);
    }
}

void test_qmom_absorbing_lower_requires_adaptive_node_counts()
{
    // Removing nodes lowers the node count, which fixed node counts forbid.
    qmomkit::QmomOptions fixed;
    fixed.adaptive = false;
    const qmomkit::MomentSet exponential{1.0, 1.0, 2.0, 6.0};
    qmomkit::QmomCase qmom_case{exponential, 2, fixed, qmomkit::AbscissaBounds{0.0, 10.0}};
    assert(qmom_case.state_candidate(exponential).ok());
    qmom_case.absorbing_lower = true;
    const std::string message = "An absorbing lower boundary requires adaptive node counts.";
    const qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(exponential);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(!candidate.state.has_value());
    assert(!candidate.reconstruction_status.has_value());
    assert(candidate.message == message);
    assert(initial_state_error(qmom_case) == "QMOM initial state reconstruction failed: " + message);
}

void test_qmom_absorbing_lower_accepts_bounded_adaptive_cases()
{
    // With abscissa bounds and adaptive node counts, the switch is accepted for
    // the classical family and for the bounded continuations of the
    // generalized family, and the state holds the quadrature and moments of
    // the same case without the switch.
    const qmomkit::MomentSet exponential{1.0, 1.0, 2.0, 6.0, 24.0};
    const qmomkit::MomentSet uniform{1.0, 1.0 / 2.0, 1.0 / 3.0, 1.0 / 4.0, 1.0 / 5.0};
    const qmomkit::QmomCase classical{exponential, 2, {}, qmomkit::AbscissaBounds{0.0, 10.0}};
    const qmomkit::QmomCase gamma{exponential,
                                  2,
                                  {},
                                  qmomkit::AbscissaBounds{0.0, std::numeric_limits<double>::max()},
                                  qmomkit::QmomFamily::generalized,
                                  {5, qmomkit::GeneralizedContinuation::gamma}};
    const qmomkit::QmomCase beta{
        uniform, 2, {}, qmomkit::AbscissaBounds{0.0, 1.0}, qmomkit::QmomFamily::generalized, {5, qmomkit::GeneralizedContinuation::beta}};
    for (qmomkit::QmomCase qmom_case : {classical, gamma, beta})
    {
        const qmomkit::QmomStateCandidate without_switch = qmom_case.state_candidate(qmom_case.moments);
        qmom_case.absorbing_lower = true;
        const qmomkit::QmomStateCandidate with_switch = qmom_case.state_candidate(qmom_case.moments);
        assert(without_switch.ok());
        assert(with_switch.ok());
        assert(with_switch.state->quadrature().abscissas == without_switch.state->quadrature().abscissas);
        assert(with_switch.state->quadrature().weights == without_switch.state->quadrature().weights);
        assert(with_switch.state->moment_values() == without_switch.state->moment_values());
    }
}

void test_qmom_state_carries_absorbing_lower()
{
    // A state carries the switch of its case from state_candidate(...) and
    // initial_state(), and a case without the switch gives a state without it.
    const qmomkit::MomentSet exponential{1.0, 1.0, 2.0, 6.0};
    qmomkit::QmomCase qmom_case{exponential, 2, {}, qmomkit::AbscissaBounds{0.0, 10.0}};
    for (const bool absorbing_lower : {false, true})
    {
        qmom_case.absorbing_lower = absorbing_lower;
        const qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(exponential);
        assert(candidate.ok());
        assert(candidate.state->absorbing_lower() == absorbing_lower);
        assert(qmom_case.initial_state().absorbing_lower() == absorbing_lower);
    }
}

// The family, its settings and the options of a case, which QmomCase holds as
// separate members.
struct FamilySettings
{
    qmomkit::QmomFamily family = qmomkit::QmomFamily::classical;
    qmomkit::GeneralizedOptions generalized_options{};
    qmomkit::QmomOptions qmom_options{};
};

qmomkit::QmomCase family_case(const qmomkit::MomentSet& moments, const std::size_t node_count, const FamilySettings& settings,
                              std::optional<qmomkit::AbscissaBounds> abscissa_bounds = {})
{
    return qmomkit::QmomCase{moments, node_count, settings.qmom_options, std::move(abscissa_bounds), settings.family, settings.generalized_options};
}

qmomkit::QmomState state_from_quadrature(qmomkit::QmomResult quadrature, const std::size_t moment_count, const std::size_t node_count,
                                         const FamilySettings& settings)
{
    return qmomkit::internal::QmomStateAccess::from_quadrature(std::move(quadrature), moment_count, node_count, settings.qmom_options, {},
                                                               settings.family, settings.generalized_options);
}

FamilySettings hyperbolic_options(const bool adaptive)
{
    FamilySettings settings{qmomkit::QmomFamily::hyperbolic};
    settings.qmom_options.adaptive = adaptive;
    return settings;
}

// The QMOM status of each quadrature status, by name.
qmomkit::QmomStatus qmom_status_of(const qmomkit::QuadratureStatus status)
{
    switch (status)
    {
    case qmomkit::QuadratureStatus::success:
        return qmomkit::QmomStatus::success;
    case qmomkit::QuadratureStatus::invalid_input:
        return qmomkit::QmomStatus::invalid_input;
    case qmomkit::QuadratureStatus::not_realizable:
        return qmomkit::QmomStatus::not_realizable;
    }
    return qmomkit::QmomStatus::invalid_input;
}

void assert_same_as_hyperbolic_quadrature(const qmomkit::QmomResult& result, const qmomkit::Quadrature1D& expected)
{
    assert(result.abscissas == expected.abscissas);
    assert(result.weights == expected.weights);
    assert(result.status == qmom_status_of(expected.status));
    assert(result.message == expected.message);
}

void test_qmom_hyperbolic_family_is_the_hyperbolic_reconstruction()
{
    // Three points are interior at n = 2 and give the J_3 rule; two put the
    // moments on the boundary, where adaptive mode returns the classical rule
    // and fixed mode refuses. compute_qmom(...) of the case returns what the
    // reconstruction returns, with one QMOM reconstruction per call.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::MomentSet boundary(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5));
    for (const qmomkit::MomentSet& moments : {interior, boundary})
    {
        for (const bool adaptive : {true, false})
        {
            const FamilySettings options = hyperbolic_options(adaptive);
            qmomkit::WheelerOptions wheeler;
            wheeler.adaptive = adaptive;
            const qmomkit::Quadrature1D expected = qmomkit::internal::compute_hyperbolic_quadrature(moments, 2, wheeler);
            qmomkit::QmomResult result;
            assert_reconstruction_count(&ReconstructionCounters::qmom_reconstructions, 1,
                                        [&] { result = qmomkit::compute_qmom(family_case(moments, 2, options)); });
            assert_same_as_hyperbolic_quadrature(result, expected);
        }
    }
    assert(qmomkit::compute_qmom(family_case(interior, 2, hyperbolic_options(true))).weights.size() == 3);
    assert(qmomkit::compute_qmom(family_case(boundary, 2, hyperbolic_options(true))).weights.size() == 2);
    assert(qmomkit::compute_qmom(family_case(boundary, 2, hyperbolic_options(false))).status == qmomkit::QmomStatus::not_realizable);
}

void test_qmom_hyperbolic_family_takes_no_abscissa_bounds()
{
    // HyQMOM is defined on the real line: bounds are invalid input before any
    // reconstruction. A state candidate reports a policy that rejects the
    // moments first, as for invalid bounds.
    const std::string message = "The hyperbolic QMOM family takes no abscissa bounds.";
    const qmomkit::AbscissaBounds bounds{-2.0, 3.0};
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomCase bounded_case = family_case(moments, 2, hyperbolic_options(true), bounds);
    const qmomkit::QmomResult result = qmomkit::compute_qmom(bounded_case);
    assert(result.status == qmomkit::QmomStatus::invalid_input);
    assert(result.message == message);
    assert(result.abscissas.empty() && result.weights.empty());

    const qmomkit::QmomStateCandidate candidate = bounded_case.state_candidate(moments);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(candidate.reconstruction_status == qmomkit::QmomStatus::invalid_input);
    assert(candidate.message == message);

    qmomkit::RealizabilityPolicy real_line;
    real_line.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;
    const qmomkit::QmomStateCandidate rejected = bounded_case.state_candidate(qmomkit::MomentSet{1.0, 0.0, -1.0, 0.0, 1.0}, real_line);
    assert(rejected.status == qmomkit::StateCandidateStatus::realizability_rejected);
    assert(!rejected.reconstruction_status.has_value());
}

void test_qmom_hyperbolic_state_holds_up_to_n_plus_one_nodes()
{
    // The maximum node count is n + 1 for the hyperbolic family and n for the
    // classical one, while the state keeps n. Interior moments give n + 1
    // active nodes, moments on the boundary the classical count.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::MomentSet boundary(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5));

    const qmomkit::QmomState hyperbolic = family_case(interior, 2, hyperbolic_options(true)).initial_state();
    assert(hyperbolic.maximum_node_count() == 3);
    assert(hyperbolic.active_node_count() == 3);
    assert(qmomkit::internal::QmomStateAccess::node_count(hyperbolic) == 2);
    assert(hyperbolic.moment_values().size() == 5);

    const qmomkit::QmomState on_boundary = family_case(boundary, 2, hyperbolic_options(true)).initial_state();
    assert(on_boundary.maximum_node_count() == 3);
    assert(on_boundary.active_node_count() == 2);

    const qmomkit::QmomState classical = qmomkit::QmomCase{interior, 2}.initial_state();
    assert(classical.maximum_node_count() == 2);
    assert(classical.active_node_count() == 2);
    assert(qmomkit::internal::QmomStateAccess::node_count(classical) == 2);
}

void test_qmom_hyperbolic_state_candidate_stores_the_moments_of_its_quadrature()
{
    // A hyperbolic state from given moments holds the quadrature of those
    // moments, n + 1 nodes in the interior and the classical quadrature on the
    // boundary, and the moments of that quadrature, as many as were given:
    // m_0, ..., m_{2n} (n + 1 nodes) or m_0, ..., m_{2k-1} (k classical nodes)
    // reproduce the given moments to rounding, and every higher one is that of
    // the quadrature.
    const FamilySettings options = hyperbolic_options(true);
    const qmomkit::QmomCase qmom_case = family_case(qmomkit::MomentSet(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5)), 2, options);
    const qmomkit::MomentSet interior(raw_moments_1d({-1.5, -0.25, 0.75, 2.5}, {0.125, 0.375, 0.25, 0.25}, 7));
    const qmomkit::MomentSet boundary(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 7));
    for (const auto& [moments, active_node_count, reproduced_count] :
         {std::tuple{interior, std::size_t{3}, std::size_t{5}}, std::tuple{boundary, std::size_t{2}, std::size_t{4}}})
    {
        const qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(moments);
        assert(candidate.ok());
        const qmomkit::QmomState& state = *candidate.state;
        assert(state.active_node_count() == active_node_count);
        assert(state.maximum_node_count() == 3);

        const qmomkit::QmomResult quadrature = qmomkit::compute_qmom(family_case(moments, 2, options));
        assert(state.quadrature().abscissas == quadrature.abscissas);
        assert(state.quadrature().weights == quadrature.weights);
        const std::vector<double> quadrature_moments = qmomkit::reconstruct_raw_moments(
            qmomkit::Quadrature1D{quadrature.abscissas, quadrature.weights, qmomkit::QuadratureStatus::success, ""}, moments.size());
        assert(state.moment_values() == quadrature_moments);
        for (std::size_t order = 0; order < reproduced_count; ++order)
        {
            assert_relative_near(state.moment_values()[order], moments[order], 1.0e-13);
        }
    }

    // Four points have more moments than three nodes reproduce: m_5 and m_6
    // of the state are those of the quadrature, not the given ones.
    const qmomkit::QmomStateCandidate replaced = qmom_case.state_candidate(interior);
    for (const std::size_t order : {std::size_t{5}, std::size_t{6}})
    {
        assert(std::abs(replaced.state->moment_values()[order] - interior[order]) > 1.0e-3 * std::abs(interior[order]));
    }
}

void test_qmom_classical_base_node_count_is_the_node_count()
{
    // The moments of four points are interior at n = 3, and rmin = 0.9 reduces
    // them to one node. With eabs = 0.3, four points of which two are 1/4 apart
    // reduce to two nodes, and two points put the moments on the boundary at
    // two nodes. In each case, and for bounded reconstructions in adaptive and
    // fixed mode, the base node count is the number of nodes.
    const qmomkit::MomentSet four_points(raw_moments_1d({0.5, 1.25, 2.0, 3.5}, {0.25, 0.375, 0.125, 0.25}, 6));
    qmomkit::QmomOptions relative_weight;
    relative_weight.rmin = 0.9;
    qmomkit::QmomOptions separation;
    separation.eabs = 0.3;
    separation.rmin = 0.0;
    const qmomkit::MomentSet close_points(raw_moments_1d({1.0, 1.25, 4.0, 5.0}, {0.25, 0.25, 0.25, 0.25}, 6));
    const qmomkit::MomentSet two_points(raw_moments_1d({0.5, 2.0}, {0.25, 0.75}, 6));
    const std::vector<std::pair<qmomkit::QmomResult, std::size_t>> cases{
        {qmomkit::compute_qmom(four_points, 3), 3},
        {qmomkit::compute_qmom(four_points, 3, relative_weight), 1},
        {qmomkit::compute_qmom(close_points, 3, separation), 2},
        {qmomkit::compute_qmom(two_points, 3), 2},
        {qmomkit::compute_qmom(four_points, 3, {}, qmomkit::AbscissaBounds{0.0, 4.0}), 3},
        {qmomkit::compute_qmom(four_points, 3, qmomkit::QmomOptions{false}, qmomkit::AbscissaBounds{0.0, 4.0}), 3}};
    for (const auto& [result, node_count] : cases)
    {
        assert(result.ok());
        assert(result.weights.size() == node_count);
        assert(result.base_node_count == node_count);
    }
}

void test_qmom_hyperbolic_base_node_count_is_n_for_its_n_plus_one_nodes()
{
    // At n = 2, the moments of three points are interior and give the three
    // nodes of J_3 in both modes, with base node count 2. In adaptive mode,
    // two points put the moments on the boundary at two nodes and one point at
    // one node. Two points with m_4 lowered by 1/2 put them below the boundary,
    // with sigma(2, 2) = -1/2. In these cases the result is a classical
    // quadrature, and its base node count is its number of nodes.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    for (const bool adaptive : {true, false})
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(interior, 2, hyperbolic_options(adaptive)));
        assert(result.ok());
        assert(result.weights.size() == 3);
        assert(result.base_node_count == 2);
    }

    std::vector<double> lowered = raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5);
    lowered[4] -= 0.5;
    const std::vector<std::pair<qmomkit::MomentSet, std::size_t>> classical_cases{
        {qmomkit::MomentSet(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5)), 2},
        {qmomkit::MomentSet(raw_moments_1d({0.5}, {2.0}, 5)), 1},
        {qmomkit::MomentSet(lowered), 2}};
    for (const auto& [moments, node_count] : classical_cases)
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 2, hyperbolic_options(true)));
        assert(result.ok());
        assert(result.weights.size() == node_count);
        assert(result.base_node_count == node_count);
    }
}

void test_qmom_failed_reconstructions_have_base_node_count_zero()
{
    // Failures with invalid_input and with not_realizable, in both families,
    // have base node count 0, also when the result carries diagnostic nodes.
    // Fixed mode is used for the negative variance, which adaptive mode would
    // reduce to one node.
    const qmomkit::MomentSet negative_variance{1.0, 0.0, -1.0, 0.0, 1.0};
    const qmomkit::MomentSet two_points(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 6));
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const std::vector<std::pair<qmomkit::QmomResult, qmomkit::QmomStatus>> failures{
        {qmomkit::compute_qmom(qmomkit::MomentSet{1.0}, 2), qmomkit::QmomStatus::invalid_input},
        {qmomkit::compute_qmom(negative_variance, 2, qmomkit::QmomOptions{false}), qmomkit::QmomStatus::not_realizable},
        {qmomkit::compute_qmom(two_points, 3, qmomkit::QmomOptions{false}), qmomkit::QmomStatus::not_realizable},
        {qmomkit::compute_qmom(two_points, 2, qmomkit::QmomOptions{false}, qmomkit::AbscissaBounds{3.0, 4.0}), qmomkit::QmomStatus::not_realizable},
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet{1.0, 0.0, 1.0}, 2, hyperbolic_options(true))), qmomkit::QmomStatus::invalid_input},
        {qmomkit::compute_qmom(family_case(interior, 2, hyperbolic_options(true), qmomkit::AbscissaBounds{-2.0, 3.0})),
         qmomkit::QmomStatus::invalid_input},
        {qmomkit::compute_qmom(family_case(negative_variance, 2, hyperbolic_options(false))), qmomkit::QmomStatus::not_realizable},
        {qmomkit::compute_qmom(family_case(two_points, 2, hyperbolic_options(false))), qmomkit::QmomStatus::not_realizable}};
    for (const auto& [result, status] : failures)
    {
        assert(result.status == status);
        assert(result.base_node_count == 0);
    }
    assert(std::any_of(failures.begin(), failures.end(), [](const auto& failure) { return !failure.first.weights.empty(); }));
}

void test_qmom_result_initialized_with_its_first_four_members_has_base_node_count_zero()
{
    const qmomkit::QmomResult result{{0.5}, {1.0}, qmomkit::QmomStatus::success, ""};
    assert(result.base_node_count == 0);
}

void test_qmom_state_base_node_count_is_that_of_its_reconstruction()
{
    // States from initial_state and state_candidate keep the base node count
    // of compute_qmom. It is 2 for the three nodes of J_3 and for two points,
    // and 1 where rmin = 0.9 reduces the classical rule from three nodes to
    // one.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::MomentSet four_points(raw_moments_1d({0.5, 1.25, 2.0, 3.5}, {0.25, 0.375, 0.125, 0.25}, 6));
    const qmomkit::MomentSet two_points(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5));
    qmomkit::QmomOptions relative_weight;
    relative_weight.rmin = 0.9;
    const std::vector<std::tuple<qmomkit::QmomCase, std::size_t, std::size_t>> cases{{family_case(interior, 2, hyperbolic_options(true)), 3, 2},
                                                                                     {family_case(two_points, 2, hyperbolic_options(true)), 2, 2},
                                                                                     {qmomkit::QmomCase{four_points, 3, relative_weight}, 1, 1}};
    for (const auto& [qmom_case, active, base] : cases)
    {
        const qmomkit::QmomState state = qmom_case.initial_state();
        assert(state.active_node_count() == active);
        assert(state.base_node_count() == base);
        const qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(qmom_case.moments);
        assert(candidate.ok());
        assert(candidate.state->base_node_count() == base);
    }
}

void test_qmom_hyperbolic_state_candidate_needs_two_n_plus_one_moments()
{
    // Four moments are too few for n = 2 in the hyperbolic family, so the
    // policy check is skipped and the reconstruction reports invalid input; the
    // classical family checks the same moments and rejects them.
    const qmomkit::MomentSet four_moments{1.0, 0.0, -1.0, 0.0};
    qmomkit::RealizabilityPolicy real_line;
    real_line.check_mode = qmomkit::RealizabilityCheckMode::FinalOnly;

    const qmomkit::QmomStateCandidate hyperbolic = family_case(four_moments, 2, hyperbolic_options(true)).state_candidate(four_moments, real_line);
    assert(hyperbolic.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(hyperbolic.reconstruction_status == qmomkit::QmomStatus::invalid_input);
    assert(!hyperbolic.realizability.has_value());
    assert(hyperbolic.message == "Moment sequence has fewer than 2*n+1 entries.");

    const qmomkit::QmomStateCandidate classical = qmomkit::QmomCase{four_moments, 2}.state_candidate(four_moments, real_line);
    assert(classical.status == qmomkit::StateCandidateStatus::realizability_rejected);
}

FamilySettings generalized_options(const bool adaptive, const std::size_t continued_node_count)
{
    FamilySettings settings{qmomkit::QmomFamily::generalized};
    settings.qmom_options.adaptive = adaptive;
    settings.generalized_options.node_count = continued_node_count;
    return settings;
}

void assert_same_qmom_result(const qmomkit::QmomResult& result, const qmomkit::QmomResult& expected)
{
    assert(result.abscissas == expected.abscissas);
    assert(result.weights == expected.weights);
    assert(result.status == expected.status);
    assert(result.message == expected.message);
    assert(result.base_node_count == expected.base_node_count);
}

void test_qmom_generalized_family_is_the_generalized_reconstruction()
{
    // Three points are interior at N = 2 and give the six nodes of J_6 with
    // base node count 2. Two put the moments on the boundary, where both modes
    // return the classical two-node rule with base node count 2.
    // compute_qmom(...) of the case returns what the reconstruction returns,
    // with one QMOM reconstruction per call.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::MomentSet boundary(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5));
    for (const auto& moments_and_nodes : {std::pair{interior, std::size_t{6}}, std::pair{boundary, std::size_t{2}}})
    {
        const qmomkit::MomentSet& moments = moments_and_nodes.first;
        const std::size_t node_count = moments_and_nodes.second;
        for (const bool adaptive : {true, false})
        {
            const FamilySettings options = generalized_options(adaptive, 6);
            qmomkit::WheelerOptions wheeler;
            wheeler.adaptive = adaptive;
            const qmomkit::internal::GeneralizedQuadrature internal =
                qmomkit::internal::compute_generalized_quadrature(moments, 2, wheeler, options.generalized_options, false);
            assert(internal.quadrature.ok());
            const qmomkit::QmomResult expected{internal.quadrature.abscissas, internal.quadrature.weights, qmomkit::QmomStatus::success, "",
                                               internal.base_node_count};
            qmomkit::QmomResult result;
            assert_reconstruction_count(&ReconstructionCounters::qmom_reconstructions, 1,
                                        [&] { result = qmomkit::compute_qmom(family_case(moments, 2, options)); });
            assert_same_qmom_result(result, expected);
            assert(result.weights.size() == node_count);
            assert(result.base_node_count == 2);
        }
    }
}

void test_qmom_generalized_node_count_must_exceed_n()
{
    // N_G = 0, the value an unset node count has, and N_G <= N are invalid input
    // with base node count 0. N_G = N + 1 gives N + 1 nodes.
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    for (const std::size_t continued_node_count : {std::size_t{0}, std::size_t{1}, std::size_t{2}})
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 2, generalized_options(true, continued_node_count)));
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message == "The generalized node count must exceed node_count.");
        assert(result.abscissas.empty() && result.weights.empty());
        assert(result.base_node_count == 0);
    }
    assert(qmomkit::compute_qmom(family_case(moments, 2, generalized_options(true, 3))).weights.size() == 3);
}

void test_qmom_generalized_nu_must_be_finite()
{
    // A non-finite nu is invalid input; any finite nu, also a negative one, is
    // accepted.
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    for (const double nu :
         {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()})
    {
        FamilySettings options = generalized_options(true, 6);
        options.generalized_options.nu = nu;
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 2, options));
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message == "The generalized parameter nu must be finite.");
        assert(result.base_node_count == 0);
    }
    FamilySettings negative = generalized_options(true, 6);
    negative.generalized_options.nu = -3.5;
    assert(qmomkit::compute_qmom(family_case(moments, 2, negative)).weights.size() == 6);
}

void test_qmom_generalized_normal_continuation_takes_no_abscissa_bounds()
{
    // GQMOM with the normal continuation is defined on the real line: bounds
    // are invalid input before any reconstruction, also for a state candidate.
    const std::string message = "The normal continuation of the generalized QMOM family takes no abscissa bounds.";
    const qmomkit::AbscissaBounds bounds{-2.0, 3.0};
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomCase bounded_case = family_case(moments, 2, generalized_options(true, 6), bounds);
    const qmomkit::QmomResult result = qmomkit::compute_qmom(bounded_case);
    assert(result.status == qmomkit::QmomStatus::invalid_input);
    assert(result.message == message);
    assert(result.abscissas.empty() && result.weights.empty());

    const qmomkit::QmomStateCandidate candidate = bounded_case.state_candidate(moments);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(candidate.reconstruction_status == qmomkit::QmomStatus::invalid_input);
    assert(candidate.message == message);
}

void test_qmom_generalized_reports_the_input_checks_of_m0_to_m2n()
{
    // The checks of m_0, ..., m_{2N} with their statuses and messages. An
    // invalid node count N_G is reported before the moments are checked.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    std::vector<double> non_finite = interior.values();
    non_finite[4] = std::numeric_limits<double>::infinity();
    std::vector<double> negative_mass = interior.values();
    negative_mass[0] = -1.0;
    std::vector<double> empty = interior.values();
    empty[0] = 1.0e-40;
    const qmomkit::MomentSet four_moments{1.0, 0.0, 1.0, 0.0};
    const std::vector<std::tuple<qmomkit::QmomResult, qmomkit::QmomStatus, std::string>> cases{
        {qmomkit::compute_qmom(family_case(four_moments, 2, generalized_options(true, 6))), qmomkit::QmomStatus::invalid_input,
         "Moment sequence has fewer than 2*n+1 entries."},
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet(non_finite), 2, generalized_options(true, 6))), qmomkit::QmomStatus::invalid_input,
         "Moment sequence contains non-finite values."},
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet(negative_mass), 2, generalized_options(true, 6))), qmomkit::QmomStatus::not_realizable,
         "Moment sequence is not realizable: m0 < 0."},
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet(empty), 2, generalized_options(true, 6))), qmomkit::QmomStatus::not_realizable,
         "Moment sequence has m0 < cutoff."},
        {qmomkit::compute_qmom(family_case(interior, 0, generalized_options(true, 6))), qmomkit::QmomStatus::invalid_input,
         "node_count must be positive."},
        {qmomkit::compute_qmom(family_case(four_moments, 2, generalized_options(true, 0))), qmomkit::QmomStatus::invalid_input,
         "The generalized node count must exceed node_count."}};
    for (const auto& [result, status, message] : cases)
    {
        assert(result.status == status);
        assert(result.message == message);
        assert(result.base_node_count == 0);
    }
}

void test_qmom_generalized_reads_no_moments_beyond_m2n()
{
    // Moments above order 2N, whatever their values, change nothing.
    const std::vector<double> moments = raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5);
    std::vector<double> extended = moments;
    extended.push_back(-7.0);
    extended.push_back(std::numeric_limits<double>::quiet_NaN());
    for (const bool adaptive : {true, false})
    {
        assert_same_qmom_result(qmomkit::compute_qmom(family_case(qmomkit::MomentSet(extended), 2, generalized_options(adaptive, 6))),
                                qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, generalized_options(adaptive, 6))));
    }
}

void test_qmom_generalized_continues_a_reduced_quadrature_to_the_generalized_node_count()
{
    // The moments of four points are interior at N = 3. With rmin = 0.9 the
    // classical selection reduces them to one node, and with eabs = 0.3 four
    // points of which two are 1/4 apart reduce to two. Each reduced quadrature
    // is continued to the same N_G = 8 nodes, with its own base node count, and
    // a reconstruction with node count k gives the identical result.
    const qmomkit::MomentSet four_points(raw_moments_1d({0.5, 1.25, 2.0, 3.5}, {0.25, 0.375, 0.125, 0.25}, 7));
    FamilySettings relative_weight = generalized_options(true, 8);
    relative_weight.qmom_options.rmin = 0.9;
    const qmomkit::MomentSet close_points(raw_moments_1d({1.0, 1.25, 4.0, 5.0}, {0.25, 0.25, 0.25, 0.25}, 7));
    FamilySettings separation = generalized_options(true, 8);
    separation.qmom_options.eabs = 0.3;
    separation.qmom_options.rmin = 0.0;
    for (const auto& [moments, options, base_node_count] :
         {std::tuple{four_points, relative_weight, std::size_t{1}}, std::tuple{close_points, separation, std::size_t{2}}})
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 3, options));
        assert(result.ok());
        assert(result.weights.size() == 8);
        assert(result.base_node_count == base_node_count);
        assert_same_qmom_result(qmomkit::compute_qmom(family_case(moments, base_node_count, options)), result);
    }
}

void test_qmom_generalized_fixed_mode_refuses_moments_below_the_boundary()
{
    // Two points with m_4 lowered by 1/2 put the moments below the boundary at
    // N = 2, with sigma(2, 2) = -1/2. Fixed mode refuses them with the message
    // of a negative b, and adaptive mode returns the classical two-node rule
    // of m_0, ..., m_3, as the classical selection does.
    std::vector<double> lowered = raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5);
    lowered[4] -= 0.5;
    const qmomkit::MomentSet moments(lowered);
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(family_case(moments, 2, generalized_options(false, 6)));
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message.rfind("Moment sequence has negative recurrence b = ", 0) == 0);
    assert(fixed.base_node_count == 0);

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(family_case(moments, 2, generalized_options(true, 6)));
    const qmomkit::QmomResult classical = qmomkit::compute_qmom(moments, 2);
    assert(adaptive.ok());
    assert(adaptive.abscissas == classical.abscissas && adaptive.weights == classical.weights);
    assert(adaptive.base_node_count == 2);
}

void test_qmom_generalized_non_finite_sigma_is_refused_in_fixed_mode()
{
    // b_1 = 1e200 makes sigma(2, 2) = m_4 - b_1 m_2 overflow to -inf, with a
    // rounding bound of inf. Fixed mode refuses the moments. Adaptive mode
    // returns the classical two-node rule of m_0, ..., m_3, whose coefficients
    // are finite.
    const qmomkit::MomentSet moments{1.0, 0.0, 1.0e200, 0.0, 1.0e300};
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(family_case(moments, 2, generalized_options(false, 6)));
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message == "Wheeler recurrence produced non-finite values.");
    assert(fixed.base_node_count == 0);

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(family_case(moments, 2, generalized_options(true, 6)));
    const qmomkit::QmomResult classical = qmomkit::compute_qmom(moments, 2);
    assert(adaptive.ok());
    assert(adaptive.abscissas == classical.abscissas && adaptive.weights == classical.weights);
    assert(adaptive.base_node_count == 2);
}

void test_qmom_generalized_refuses_an_unsupported_continuation()
{
    // A continuation outside the enumeration is invalid input before the
    // moments are read, for interior moments, for moments on the boundary, and
    // for too few moments.
    FamilySettings options = generalized_options(true, 6);
    options.generalized_options.continuation = static_cast<qmomkit::GeneralizedContinuation>(-1);
    for (const qmomkit::MomentSet& moments : {qmomkit::MomentSet(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5)),
                                              qmomkit::MomentSet(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5)), qmomkit::MomentSet{1.0}})
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 2, options));
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message == "Unsupported generalized continuation.");
        assert(result.base_node_count == 0);
    }
}

void test_qmom_case_of_the_chyqmom_family_is_refused()
{
    // The family chyqmom declares CQMOM coordinates that CHyQMOM reconstructs
    // together, so a QMOM case refuses it as invalid input: compute_qmom
    // returns the status and message, a state candidate reports them, and
    // initial_state throws with the message.
    const std::string message = "The chyqmom family declares CQMOM coordinates that CHyQMOM reconstructs together and is not a QMOM family.";
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomCase chyqmom_case = family_case(moments, 2, FamilySettings{qmomkit::QmomFamily::chyqmom});
    const qmomkit::QmomResult result = qmomkit::compute_qmom(chyqmom_case);
    assert(result.status == qmomkit::QmomStatus::invalid_input);
    assert(result.message == message);
    assert(result.abscissas.empty() && result.weights.empty());

    const qmomkit::QmomStateCandidate candidate = chyqmom_case.state_candidate(moments);
    assert(candidate.status == qmomkit::StateCandidateStatus::invalid_input);
    assert(candidate.reconstruction_status == qmomkit::QmomStatus::invalid_input);
    assert(candidate.message == message);
    assert(!candidate.state.has_value());

    assert(initial_state_error(chyqmom_case) == "QMOM initial state reconstruction failed: " + message);
}

void test_qmom_generalized_strongly_negative_nu_reproduces_the_moments()
{
    // nu = -20 at N = 1 and N_G = 101 makes the continued b_i so small that, in
    // double precision, many continued nodes coincide and carry zero weight;
    // how many depends on the build. The result is a success with N_G nodes on a
    // base of one, and it reproduces m_0, m_1 and m_2.
    FamilySettings options = generalized_options(true, 101);
    options.generalized_options.nu = -20.0;
    const std::vector<double> moments{2.0, 1.0, 1.0};
    const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 1, options));
    assert(result.ok());
    assert(result.weights.size() == 101);
    assert(result.base_node_count == 1);
    const std::vector<double> reproduced = qmomkit::reconstruct_raw_moments(
        qmomkit::Quadrature1D{result.abscissas, result.weights, qmomkit::QuadratureStatus::success, ""}, moments.size());
    for (std::size_t order = 0; order < moments.size(); ++order)
    {
        assert_relative_near(reproduced[order], moments[order], 1.0e-13);
    }
}

void test_qmom_generalized_overflow_is_not_realizable()
{
    // b_i = (i / N)^nu b_N overflows for nu = 1000 and N_G = 101.
    FamilySettings options = generalized_options(true, 101);
    options.generalized_options.nu = 1000.0;
    const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(qmomkit::MomentSet{1.0, 0.0, 1.0}, 1, options));
    assert(result.status == qmomkit::QmomStatus::not_realizable);
    assert(result.message == "Wheeler recurrence produced non-finite values.");
    assert(result.base_node_count == 0);
}

FamilySettings gamma_options(const bool adaptive, const std::size_t continued_node_count)
{
    FamilySettings settings = generalized_options(adaptive, continued_node_count);
    settings.generalized_options.continuation = qmomkit::GeneralizedContinuation::gamma;
    return settings;
}

// m_0, ..., m_{count-1} of a gamma number density with shape alpha and rate
// beta: m_k = m_{k-1} (alpha + k) / beta.
std::vector<double> gamma_moments(const double alpha, const double beta, const std::size_t count)
{
    std::vector<double> moments{1.0};
    for (std::size_t order = 1; order < count; ++order)
    {
        moments.push_back(moments.back() * (alpha + static_cast<double>(order)) / beta);
    }
    return moments;
}

void test_qmom_generalized_gamma_continues_to_the_laguerre_rule()
{
    // For the moments of a gamma number density, the gamma continuation of
    // Fox, Laurent & Passalacqua (2023, Definition 2) is the Laguerre
    // recurrence, so N = 2 and N_G = 6 give the six-node Gauss-Laguerre rule,
    // which classical QMOM reconstructs from the first twelve moments.
    const std::vector<double> moments = gamma_moments(2.5, 1.5, 12);
    const qmomkit::QmomResult result =
        qmomkit::compute_qmom(family_case(qmomkit::MomentSet(std::vector<double>(moments.begin(), moments.begin() + 5)), 2, gamma_options(false, 6)));
    const qmomkit::QmomResult laguerre = qmomkit::compute_qmom(qmomkit::MomentSet(moments), 6, qmomkit::QmomOptions{false});
    assert(result.ok() && laguerre.ok());
    assert(result.base_node_count == 2);
    assert(result.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(result.abscissas[node], laguerre.abscissas[node], 1.0e-10 * laguerre.abscissas.back());
        assert_near(result.weights[node], laguerre.weights[node], 1.0e-10);
    }
}

void test_qmom_generalized_gamma_default_support_is_zero_to_the_largest_double()
{
    // Without abscissa bounds, the gamma continuation takes [0, the largest
    // double], and the result equals that with these bounds given.
    const std::vector<double> moments = gamma_moments(2.5, 1.5, 5);
    const qmomkit::QmomResult implicit = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, gamma_options(false, 6)));
    const qmomkit::QmomResult explicit_bounds = qmomkit::compute_qmom(
        family_case(qmomkit::MomentSet(moments), 2, gamma_options(false, 6), qmomkit::AbscissaBounds{0.0, std::numeric_limits<double>::max()}));
    assert(implicit.ok());
    assert_same_qmom_result(explicit_bounds, implicit);
}

void test_qmom_generalized_gamma_shifts_to_the_lower_bound()
{
    // The gamma continuation on [l, inf) is the one on [0, inf) shifted by l:
    // the moments of the gamma number density shifted by l = 7/3, with bounds
    // [l, the largest double], give the nodes of the unshifted moments plus l
    // and the same weights.
    const std::vector<double> moments = gamma_moments(2.5, 1.5, 5);
    const double lower = 7.0 / 3.0;
    std::vector<double> shifted(5, 0.0);
    for (std::size_t order = 0; order < 5; ++order)
    {
        double binomial = 1.0;
        for (std::size_t power = 0; power <= order; ++power)
        {
            shifted[order] += binomial * moments[power] * std::pow(lower, static_cast<double>(order - power));
            binomial = binomial * static_cast<double>(order - power) / static_cast<double>(power + 1);
        }
    }
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, gamma_options(false, 6)));
    const qmomkit::QmomResult result = qmomkit::compute_qmom(
        family_case(qmomkit::MomentSet(shifted), 2, gamma_options(false, 6), qmomkit::AbscissaBounds{lower, std::numeric_limits<double>::max()}));
    assert(result.ok());
    assert(result.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(result.abscissas[node], reference.abscissas[node] + lower, 1.0e-12 * (reference.abscissas.back() + lower));
        assert_near(result.weights[node], reference.weights[node], 1.0e-12);
    }
}

void test_qmom_generalized_gamma_reduces_moments_outside_the_support()
{
    // The moments of the points -1, 1 and 2 are not those of a number density
    // on [0, inf) at N = 2: their continued nodes leave [0, inf). Fixed mode
    // refuses them, as for bounded classical QMOM, and adaptive mode reduces
    // the base node count to 1, whose continuation lies inside.
    const qmomkit::MomentSet moments(raw_moments_1d({-1.0, 1.0, 2.0}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(family_case(moments, 2, gamma_options(false, 6)));
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");
    assert(fixed.base_node_count == 0);

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(family_case(moments, 2, gamma_options(true, 6)));
    assert(adaptive.ok());
    assert(adaptive.base_node_count == 1);
    assert(adaptive.weights.size() == 6);
    assert(adaptive.abscissas.front() > 0.0);
}

void test_qmom_generalized_gamma_returns_the_classical_quadrature_on_the_boundary()
{
    // The moments of two points at N = 2 lie on the boundary of moment space,
    // where GQMOM is the classical two-node quadrature, in both modes.
    const qmomkit::MomentSet moments(raw_moments_1d({0.5, 1.5}, {0.25, 0.75}, 5));
    for (const bool adaptive : {true, false})
    {
        const qmomkit::QmomResult result = qmomkit::compute_qmom(family_case(moments, 2, gamma_options(adaptive, 6)));
        assert(result.ok());
        assert(result.base_node_count == 2);
        assert(result.weights.size() == 2);
        assert_near(result.abscissas[0], 0.5, 1.0e-12);
        assert_near(result.abscissas[1], 1.5, 1.0e-12);
    }
}

void test_qmom_generalized_gamma_refuses_nodes_beyond_the_upper_bound()
{
    // For gamma moments, every base node count continues to the Laguerre rule,
    // whose largest of six nodes lies near 13.4. Bounds [0, 5] cut it off at
    // every count, so both modes are not_realizable.
    const qmomkit::MomentSet moments(gamma_moments(2.5, 1.5, 5));
    for (const bool adaptive : {true, false})
    {
        const qmomkit::QmomResult result =
            qmomkit::compute_qmom(family_case(moments, 2, gamma_options(adaptive, 6), qmomkit::AbscissaBounds{0.0, 5.0}));
        assert(result.status == qmomkit::QmomStatus::not_realizable);
        assert(result.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");
        assert(result.base_node_count == 0);
    }
}

void test_qmom_generalized_gamma_does_not_read_nu()
{
    // nu belongs to the normal continuation: the gamma continuation gives the
    // same result for any nu, also a non-finite one.
    const qmomkit::MomentSet moments(raw_moments_1d({0.5, 1.25, 2.75}, {0.25, 0.375, 0.375}, 5));
    FamilySettings options = gamma_options(true, 6);
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(moments, 2, options));
    assert(reference.ok());
    options.generalized_options.nu = std::numeric_limits<double>::quiet_NaN();
    assert_same_qmom_result(qmomkit::compute_qmom(family_case(moments, 2, options)), reference);
}

FamilySettings lognormal_options(const bool adaptive, const std::size_t continued_node_count)
{
    FamilySettings settings = generalized_options(adaptive, continued_node_count);
    settings.generalized_options.continuation = qmomkit::GeneralizedContinuation::lognormal;
    return settings;
}

// m_0, ..., m_{count-1} of a lognormal number density with mu = 0 and
// eta = exp(sigma^2 / 2): m_k = eta^(k^2).
std::vector<double> lognormal_moments(const double eta, const std::size_t count)
{
    std::vector<double> moments;
    for (std::size_t order = 0; order < count; ++order)
    {
        moments.push_back(std::pow(eta, static_cast<double>(order * order)));
    }
    return moments;
}

void test_qmom_generalized_lognormal_continues_to_the_stieltjes_wigert_rule()
{
    // For the moments of a lognormal number density, the lognormal
    // continuation of Fox, Laurent & Passalacqua (2023, Definition 3) is the
    // Stieltjes-Wigert recurrence, so N = 2 and N_G = 6 give the six-node
    // Gauss rule of the Stieltjes-Wigert polynomials, which classical QMOM
    // reconstructs from the first twelve moments.
    const std::vector<double> moments = lognormal_moments(1.1, 12);
    const qmomkit::QmomResult result = qmomkit::compute_qmom(
        family_case(qmomkit::MomentSet(std::vector<double>(moments.begin(), moments.begin() + 5)), 2, lognormal_options(false, 6)));
    const qmomkit::QmomResult stieltjes_wigert = qmomkit::compute_qmom(qmomkit::MomentSet(moments), 6, qmomkit::QmomOptions{false});
    assert(result.ok() && stieltjes_wigert.ok());
    assert(result.base_node_count == 2);
    assert(result.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(result.abscissas[node], stieltjes_wigert.abscissas[node], 1.0e-10 * stieltjes_wigert.abscissas.back());
        assert_near(result.weights[node], stieltjes_wigert.weights[node], 1.0e-10);
    }
}

void test_qmom_generalized_lognormal_shifts_to_the_lower_bound()
{
    // The lognormal continuation on [l, inf) is the one on [0, inf) shifted by
    // l: the moments of the lognormal number density shifted by l = 7/3, with
    // bounds [l, the largest double], give the nodes of the unshifted moments
    // plus l and the same weights. Removing the shift from the moments loses
    // digits, so the errors reach about 1e-13 and the tolerance is 1e-11.
    const std::vector<double> moments = lognormal_moments(1.1, 5);
    const double lower = 7.0 / 3.0;
    std::vector<double> shifted(5, 0.0);
    for (std::size_t order = 0; order < 5; ++order)
    {
        double binomial = 1.0;
        for (std::size_t power = 0; power <= order; ++power)
        {
            shifted[order] += binomial * moments[power] * std::pow(lower, static_cast<double>(order - power));
            binomial = binomial * static_cast<double>(order - power) / static_cast<double>(power + 1);
        }
    }
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, lognormal_options(false, 6)));
    const qmomkit::QmomResult result = qmomkit::compute_qmom(
        family_case(qmomkit::MomentSet(shifted), 2, lognormal_options(false, 6), qmomkit::AbscissaBounds{lower, std::numeric_limits<double>::max()}));
    assert(reference.ok() && result.ok());
    assert(result.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(result.abscissas[node], reference.abscissas[node] + lower, 1.0e-11 * (reference.abscissas.back() + lower));
        assert_near(result.weights[node], reference.weights[node], 1.0e-11);
    }
}

void test_qmom_generalized_lognormal_reduces_moments_outside_the_support()
{
    // The moments of the points -1, 1 and 2 are not those of a number density
    // on [0, inf) at N = 2: their continued nodes leave [0, inf). Fixed mode
    // refuses them, as for bounded classical QMOM, and adaptive mode reduces
    // the base node count to 1, whose continuation lies inside.
    const qmomkit::MomentSet moments(raw_moments_1d({-1.0, 1.0, 2.0}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(family_case(moments, 2, lognormal_options(false, 6)));
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");
    assert(fixed.base_node_count == 0);

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(family_case(moments, 2, lognormal_options(true, 6)));
    assert(adaptive.ok());
    assert(adaptive.base_node_count == 1);
    assert(adaptive.weights.size() == 6);
    assert(adaptive.abscissas.front() > 0.0);
}

void test_qmom_generalized_lognormal_does_not_read_nu()
{
    // nu belongs to the normal continuation: the lognormal continuation gives
    // the same result for any nu, also a non-finite one.
    const qmomkit::MomentSet moments(raw_moments_1d({0.5, 1.25, 2.75}, {0.25, 0.375, 0.375}, 5));
    FamilySettings options = lognormal_options(true, 6);
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(moments, 2, options));
    assert(reference.ok());
    options.generalized_options.nu = std::numeric_limits<double>::quiet_NaN();
    assert_same_qmom_result(qmomkit::compute_qmom(family_case(moments, 2, options)), reference);
}

FamilySettings beta_options(const bool adaptive, const std::size_t continued_node_count)
{
    FamilySettings settings = generalized_options(adaptive, continued_node_count);
    settings.generalized_options.continuation = qmomkit::GeneralizedContinuation::beta;
    return settings;
}

// m_0, ..., m_{count-1} of the beta number density x^beta (1 - x)^alpha on
// (0, 1) with m_0 = 1, in the notation of Fox, Laurent & Passalacqua (2023,
// eq. 32): m_k = m_{k-1} (beta + k) / (alpha + beta + 1 + k).
std::vector<double> beta_moments(const double alpha, const double beta, const std::size_t count)
{
    std::vector<double> moments{1.0};
    for (std::size_t order = 1; order < count; ++order)
    {
        const auto k = static_cast<double>(order);
        moments.push_back(moments.back() * (beta + k) / (alpha + beta + 1.0 + k));
    }
    return moments;
}

void test_qmom_generalized_beta_continues_to_the_jacobi_rule()
{
    // For the moments of a beta number density, the beta continuation of Fox,
    // Laurent & Passalacqua (2023, Definition 4) is the recurrence of the Jacobi
    // polynomials on (0, 1), so N = 2 and N_G = 4 give the four-node Gauss rule
    // of the Jacobi polynomials, which classical QMOM reconstructs from the
    // first eight moments.
    const std::vector<double> moments = beta_moments(1.0, 3.0, 8);
    const qmomkit::QmomResult result =
        qmomkit::compute_qmom(family_case(qmomkit::MomentSet(std::vector<double>(moments.begin(), moments.begin() + 5)), 2, beta_options(false, 4)));
    const qmomkit::QmomResult jacobi = qmomkit::compute_qmom(qmomkit::MomentSet(moments), 4, qmomkit::QmomOptions{false});
    assert(result.ok() && jacobi.ok());
    assert(result.base_node_count == 2);
    assert(result.weights.size() == 4);
    for (std::size_t node = 0; node < 4; ++node)
    {
        assert_near(result.abscissas[node], jacobi.abscissas[node], 1.0e-11);
        assert_near(result.weights[node], jacobi.weights[node], 1.0e-11);
    }
}

void test_qmom_generalized_beta_default_support_is_the_unit_interval()
{
    // Without abscissa bounds, the beta continuation takes [0, 1], and the
    // result equals that with these bounds given.
    const std::vector<double> moments = beta_moments(1.0, 3.0, 5);
    const qmomkit::QmomResult implicit = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, beta_options(false, 6)));
    const qmomkit::QmomResult explicit_bounds =
        qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, beta_options(false, 6), qmomkit::AbscissaBounds{0.0, 1.0}));
    assert(implicit.ok());
    assert_same_qmom_result(explicit_bounds, implicit);
}

void test_qmom_generalized_beta_maps_to_the_bounds()
{
    // The beta continuation on [l, u] is the one on [0, 1] mapped by
    // x = l + (u - l) y: the moments of the beta number density mapped to
    // [-1, 3], with these bounds, give the nodes of the unmapped moments mapped
    // the same way and the same weights.
    const std::vector<double> moments = beta_moments(1.0, 3.0, 5);
    const double lower = -1.0;
    const double width = 4.0;
    std::vector<double> mapped(5, 0.0);
    for (std::size_t order = 0; order < 5; ++order)
    {
        double binomial = 1.0;
        for (std::size_t power = 0; power <= order; ++power)
        {
            mapped[order] +=
                binomial * std::pow(width, static_cast<double>(power)) * moments[power] * std::pow(lower, static_cast<double>(order - power));
            binomial = binomial * static_cast<double>(order - power) / static_cast<double>(power + 1);
        }
    }
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(qmomkit::MomentSet(moments), 2, beta_options(false, 6)));
    const qmomkit::QmomResult result =
        qmomkit::compute_qmom(family_case(qmomkit::MomentSet(mapped), 2, beta_options(false, 6), qmomkit::AbscissaBounds{lower, lower + width}));
    assert(reference.ok() && result.ok());
    assert(result.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(result.abscissas[node], lower + (width * reference.abscissas[node]), 1.0e-12 * width);
        assert_near(result.weights[node], reference.weights[node], 1.0e-12);
    }
}

void test_qmom_generalized_beta_reduces_moments_outside_the_support()
{
    // The moments of the points 0.25, 0.5 and 1.25 are not those of a number
    // density on [0, 1] at N = 2: their continued nodes leave [0, 1]. Fixed
    // mode refuses them, as for bounded classical QMOM, and adaptive mode
    // reduces the base node count to 1, whose continuation lies inside.
    const qmomkit::MomentSet moments(raw_moments_1d({0.25, 0.5, 1.25}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(family_case(moments, 2, beta_options(false, 6)));
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");
    assert(fixed.base_node_count == 0);

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(family_case(moments, 2, beta_options(true, 6)));
    assert(adaptive.ok());
    assert(adaptive.base_node_count == 1);
    assert(adaptive.weights.size() == 6);
    assert(adaptive.abscissas.front() > 0.0 && adaptive.abscissas.back() < 1.0);
}

void test_qmom_generalized_beta_does_not_read_nu()
{
    // nu belongs to the normal continuation: the beta continuation gives the
    // same result for any nu, also a non-finite one.
    const qmomkit::MomentSet moments(raw_moments_1d({0.125, 0.5, 0.875}, {0.25, 0.375, 0.375}, 5));
    FamilySettings options = beta_options(true, 6);
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(family_case(moments, 2, options));
    assert(reference.ok());
    options.generalized_options.nu = std::numeric_limits<double>::quiet_NaN();
    assert_same_qmom_result(qmomkit::compute_qmom(family_case(moments, 2, options)), reference);
}

void test_qmom_generalized_gamma_reports_input_failures_at_once()
{
    // In adaptive mode, an input failure is returned at once rather than retried
    // with fewer nodes, which would read fewer moments. N = 2 reconstructs the
    // moments of three points, but N = 3 needs m_6: without it, and with a
    // non-finite m_6, the result is invalid_input.
    const std::vector<double> five = raw_moments_1d({0.5, 1.25, 2.75}, {0.25, 0.375, 0.375}, 5);
    assert(qmomkit::compute_qmom(family_case(qmomkit::MomentSet(five), 2, gamma_options(true, 6))).ok());
    std::vector<double> seven = raw_moments_1d({0.5, 1.25, 2.75}, {0.25, 0.375, 0.375}, 7);
    seven[6] = std::numeric_limits<double>::infinity();
    const std::vector<std::pair<qmomkit::QmomResult, std::string>> cases{
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet(five), 3, gamma_options(true, 9))), "Moment sequence has fewer than 2*n+1 entries."},
        {qmomkit::compute_qmom(family_case(qmomkit::MomentSet(seven), 3, gamma_options(true, 9))), "Moment sequence contains non-finite values."}};
    for (const auto& [result, message] : cases)
    {
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message == message);
        assert(result.base_node_count == 0);
    }
}

void test_qmom_generalized_continues_a_boundary_reduction_by_rmin()
{
    // The moments of three points at N = 3 lie on the boundary at three nodes,
    // but the point of weight 1e-8 fails rmin = 1e-6. The classical selection
    // reduces to two nodes, whose moments lie inside moment space, so the
    // normal continuation continues them to N_G = 9 nodes with base node
    // count 2.
    FamilySettings options = generalized_options(true, 9);
    options.qmom_options.rmin = 1.0e-6;
    const qmomkit::QmomResult result =
        qmomkit::compute_qmom(family_case(qmomkit::MomentSet(raw_moments_1d({-1.0, 1.0, 3.0}, {0.5, 0.5, 1.0e-8}, 7)), 3, options));
    assert(result.ok());
    assert(result.base_node_count == 2);
    assert(result.weights.size() == 9);
}

void test_qmom_growth_trial_of_the_generalized_family_is_a_single_attempt()
{
    // A growth trial accepts only the base node count it asks for. Where the
    // classical selection reduces it, here by rmin, neither continuation
    // continues the smaller count. Where the continued nodes leave the bounds
    // of the gamma continuation, there is no retry with fewer nodes. In every
    // case, compute_qmom(...) succeeds with a smaller base node count.
    FamilySettings normal = generalized_options(true, 9);
    normal.qmom_options.rmin = 1.0e-6;
    FamilySettings gamma = gamma_options(true, 9);
    gamma.qmom_options.rmin = 1.0e-6;
    const qmomkit::MomentSet small_weight(raw_moments_1d({-1.0, 1.0, 3.0}, {0.5, 0.5, 1.0e-8}, 7));
    const qmomkit::MomentSet positive_small_weight(raw_moments_1d({0.5, 1.5, 3.0}, {0.5, 0.5, 1.0e-8}, 7));
    for (const auto& entry : {std::pair{small_weight, normal}, std::pair{positive_small_weight, gamma}})
    {
        const qmomkit::MomentSet& moments = entry.first;
        const FamilySettings& options = entry.second;
        assert(qmomkit::compute_qmom(family_case(moments, 3, options)).base_node_count == 2);
        qmomkit::QmomResult trial;
        assert_reconstruction_count(&ReconstructionCounters::qmom_reconstructions, 1,
                                    [&]
                                    {
                                        trial = qmomkit::internal::compute_qmom_growth_trial(
                                            moments, {3, options.qmom_options, std::nullopt, options.family, options.generalized_options});
                                    });
        assert(trial.status == qmomkit::QmomStatus::not_realizable);
        assert(trial.message == "The generalized reconstruction found fewer base nodes than requested.");
        assert(trial.base_node_count == 0);
    }

    const qmomkit::MomentSet outside(raw_moments_1d({-1.0, 1.0, 2.0}, {0.25, 0.375, 0.375}, 5));
    assert(qmomkit::compute_qmom(family_case(outside, 2, gamma_options(true, 6))).base_node_count == 1);
    const FamilySettings gamma_six = gamma_options(true, 6);
    const qmomkit::QmomResult gamma_trial = qmomkit::internal::compute_qmom_growth_trial(
        outside, {2, gamma_six.qmom_options, std::nullopt, gamma_six.family, gamma_six.generalized_options});
    assert(gamma_trial.status == qmomkit::QmomStatus::not_realizable);
    assert(gamma_trial.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");
    assert(gamma_trial.base_node_count == 0);
}

void test_qmom_growth_trial_of_the_other_families_is_compute_qmom()
{
    // The classical and hyperbolic families reconstruct a growth trial as
    // compute_qmom(...) does, also where rmin reduces the node count.
    const qmomkit::MomentSet small_weight(raw_moments_1d({-1.0, 1.0, 3.0}, {0.5, 0.5, 1.0e-8}, 7));
    FamilySettings classical;
    classical.qmom_options.rmin = 1.0e-6;
    FamilySettings hyperbolic = hyperbolic_options(true);
    hyperbolic.qmom_options.rmin = 1.0e-6;
    for (const FamilySettings& options : {classical, hyperbolic})
    {
        const qmomkit::QmomResult expected = qmomkit::compute_qmom(family_case(small_weight, 3, options));
        assert(expected.ok() && expected.base_node_count < 3);
        assert_same_qmom_result(qmomkit::internal::compute_qmom_growth_trial(
                                    small_weight, {3, options.qmom_options, std::nullopt, options.family, options.generalized_options}),
                                expected);
    }
}

void test_qmom_generalized_state_holds_up_to_its_node_count()
{
    // The maximum node count is N_G, while the state keeps N and the moments
    // m_0, ..., m_{2N}. Interior moments give N_G active nodes with base node
    // count N, moments on the boundary the classical count.
    const qmomkit::MomentSet interior(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    const qmomkit::MomentSet boundary(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 5));
    for (const bool adaptive : {true, false})
    {
        const qmomkit::QmomState state = family_case(interior, 2, generalized_options(adaptive, 7)).initial_state();
        assert(state.maximum_node_count() == 7);
        assert(state.active_node_count() == 7);
        assert(state.base_node_count() == 2);
        assert(qmomkit::internal::QmomStateAccess::node_count(state) == 2);
        assert(state.moment_values().size() == 5);

        const qmomkit::QmomState on_boundary = family_case(boundary, 2, generalized_options(adaptive, 7)).initial_state();
        assert(on_boundary.maximum_node_count() == 7);
        assert(on_boundary.active_node_count() == 2);
        assert(on_boundary.base_node_count() == 2);
    }
}

void assert_strictly_ascending(const std::vector<double>& values)
{
    assert(std::adjacent_find(values.begin(), values.end(), [](const double lhs, const double rhs) { return lhs >= rhs; }) == values.end());
}

void test_hyqmom_characteristic_speeds_refuse_the_other_families()
{
    const qmomkit::MomentSet moments(raw_moments_1d({-1.25, 0.5, 2.75}, {0.25, 0.375, 0.375}, 5));
    for (const FamilySettings& options : {FamilySettings{}, generalized_options(true, 6)})
    {
        const qmomkit::QmomState state = family_case(moments, 2, options).initial_state();
        const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message == "Characteristic speeds require the hyperbolic QMOM family.");
        assert(result.speeds.empty());
        assert(result.weights.empty());
        assert(result.closure_moment == 0.0);
    }
}

void test_hyqmom_characteristic_speeds_are_those_of_the_stored_moments()
{
    // The speeds of a state are the internal speeds of its stored moments
    // with its node count and options, bit for bit: n + 1 nodes, adaptive and
    // fixed; a classical quadrature; n + 1 nodes that are not the quadrature
    // reconstructed from their moments, as after advection; and an rmin that
    // reduces a classical quadrature.
    const qmomkit::MomentSet moments(raw_moments_1d({-1.0, 0.25, 1.5, 2.0}, {0.2, 0.3, 0.3, 0.2}, 5));
    FamilySettings large_rmin = hyperbolic_options(true);
    large_rmin.qmom_options.rmin = 0.4;
    const std::vector<std::pair<qmomkit::QmomState, std::size_t>> cases{
        {family_case(moments, 2, hyperbolic_options(true)).initial_state(), 2},
        {family_case(moments, 2, hyperbolic_options(false)).initial_state(), 2},
        {family_case(qmomkit::MomentSet(raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 7)), 3, hyperbolic_options(true)).initial_state(), 3},
        {state_from_quadrature(qmomkit::QmomResult{{-1.0, 0.75, 2.5}, {0.25, 0.375, 0.375}}, 5, 2, hyperbolic_options(true)), 2},
        {state_from_quadrature(qmomkit::QmomResult{{-1.25, 2.75}, {0.25, 0.75}}, 5, 2, large_rmin), 2}};
    for (const auto& [state, n] : cases)
    {
        const qmomkit::QmomOptions& options = state.qmom_options();
        const qmomkit::internal::HyperbolicCharacteristicSpeeds expected = qmomkit::internal::compute_hyperbolic_characteristic_speeds(
            qmomkit::MomentSet(state.moment_values()), n, qmomkit::WheelerOptions{options.adaptive, options.rmin, options.eabs, options.cutoff});
        const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
        assert(result.ok());
        assert(result.status == qmom_status_of(expected.status));
        assert(result.message == expected.message);
        assert(result.speeds == expected.speeds);
        assert(result.weights == expected.weights);
        assert(result.closure_moment == expected.closure_moment);
    }
}

void test_hyqmom_characteristic_speeds_of_moments_on_the_boundary_to_rounding_are_those_of_the_classical_quadrature()
{
    // n = 3: four distinct nodes, one of weight 2^-60, whose moments the
    // Wheeler recurrence finds on the boundary, sigma(3, 3) <= tau_3. No public
    // path makes this state. The stored moments are reconstructed as the
    // classical quadrature of the three heavy points, so the speeds are 0,
    // 1.375 and 1.625, each twice, and their mean, 1.
    const std::vector<double> abscissas{0.0, 1.125, 1.375, 1.625};
    const std::vector<double> weights{0.25, std::ldexp(1.0, -60), 0.75, 1.0};
    const qmomkit::Quadrature1D nodes{abscissas, weights, qmomkit::QuadratureStatus::success, ""};
    const qmomkit::WheelerRecurrence recurrence =
        qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet(qmomkit::reconstruct_raw_moments(nodes, 8)), 4);
    assert(recurrence.ok());
    assert(recurrence.sigma[3] <= recurrence.tolerance[3]);

    const qmomkit::QmomState state = state_from_quadrature(qmomkit::QmomResult{abscissas, weights}, 7, 3, hyperbolic_options(true));
    const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
    assert(result.ok());
    const std::vector<double> boundary{0.0, 0.0, 1.0, 1.375, 1.375, 1.625, 1.625};
    assert(result.speeds.size() == boundary.size());
    for (std::size_t i = 0; i < boundary.size(); ++i)
    {
        assert_near(result.speeds[i], boundary[i], 1.0e-12);
    }
}

void test_hyqmom_characteristic_speeds_at_node_count_one_are_the_mean_and_the_mean_shifted_by_sqrt3_sigma()
{
    // n = 1 with mean 0.5 and standard deviation 0.75: J_1 = [mu], and K_2 has
    // diagonal mu, mu and off-diagonal sqrt(3) sigma, so the speeds are mu and
    // mu -+ sqrt(3) sigma.
    const qmomkit::QmomState state = family_case(qmomkit::MomentSet{2.0, 1.0, 1.625}, 1, hyperbolic_options(true)).initial_state();
    assert(state.active_node_count() == 2);
    const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
    assert(result.ok());
    assert(result.speeds.size() == 3);
    const double spread = std::sqrt(3.0) * 0.75;
    assert_near(result.speeds[0], 0.5 - spread, 1.0e-14);
    assert_near(result.speeds[1], 0.5, 1.0e-14);
    assert_near(result.speeds[2], 0.5 + spread, 1.0e-14);
}

void test_hyqmom_characteristic_speeds_of_a_classical_quadrature_are_its_abscissas_twice_and_their_mean()
{
    // Two points on the boundary at n = 2 and at n = 3 give their abscissas,
    // each twice, and their mean, 0.75; the one node that rmin = 0.4 leaves of
    // them at n = 2, above their weight ratio of 1/3, gives their mean, 1.75,
    // three times.
    const std::vector<double> two_points = raw_moments_1d({-1.25, 2.75}, {0.25, 0.75}, 7);
    FamilySettings large_rmin = hyperbolic_options(true);
    large_rmin.qmom_options.rmin = 0.4;
    const std::vector<std::pair<qmomkit::QmomState, std::vector<double>>> cases{
        {family_case(qmomkit::MomentSet(two_points), 2, hyperbolic_options(true)).initial_state(), {-1.25, -1.25, 0.75, 2.75, 2.75}},
        {family_case(qmomkit::MomentSet(two_points), 3, hyperbolic_options(true)).initial_state(), {-1.25, -1.25, 0.75, 2.75, 2.75}},
        {family_case(qmomkit::MomentSet(two_points), 2, large_rmin).initial_state(), {1.75, 1.75, 1.75}}};
    for (const auto& [state, expected] : cases)
    {
        assert((2 * state.active_node_count()) + 1 == expected.size());
        const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
        assert(result.ok());
        assert(result.speeds.size() == expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i)
        {
            assert_near(result.speeds[i], expected[i], 1.0e-14);
        }
    }
}

void test_hyqmom_characteristic_speeds_count_only_the_nodes_that_the_moments_resolve()
{
    // No public path makes these states directly; advection can. Three nodes
    // at n = 2, two of them 0.5 apart, give the five distinct speeds of three
    // nodes. With the two 1e-9 apart, the stored moments resolve only two
    // nodes, and the speeds are those of their classical quadrature: its two
    // abscissas, each twice, and their mean, near -1.25, 2.75 and 0.75. Two
    // nodes at zero give the speeds of one point at zero.
    const qmomkit::QmomState resolved =
        state_from_quadrature(qmomkit::QmomResult{{-1.25, 2.75, 3.25}, {0.25, 0.375, 0.375}}, 5, 2, hyperbolic_options(true));
    const qmomkit::HyqmomCharacteristicSpeeds distinct = qmomkit::compute_hyqmom_characteristic_speeds(resolved);
    assert(distinct.ok());
    assert(distinct.speeds.size() == 5);
    assert_strictly_ascending(distinct.speeds);

    const qmomkit::QmomState close =
        state_from_quadrature(qmomkit::QmomResult{{-1.25, 2.75, 2.75 + 1.0e-9}, {0.25, 0.375, 0.375}}, 5, 2, hyperbolic_options(true));
    const qmomkit::QmomResult reconstruction =
        qmomkit::compute_qmom(qmomkit::QmomCase{qmomkit::MomentSet(close.moment_values()), 2, close.qmom_options(), {}, close.family()});
    assert(reconstruction.ok());
    assert(reconstruction.abscissas.size() == 2);
    const std::vector<double>& abscissas = reconstruction.abscissas;
    std::vector<double> expected{abscissas[0], abscissas[0], (abscissas[0] + abscissas[1]) / 2.0, abscissas[1], abscissas[1]};
    const qmomkit::HyqmomCharacteristicSpeeds merged = qmomkit::compute_hyqmom_characteristic_speeds(close);
    assert(merged.ok());
    assert(merged.speeds == expected);
    const std::vector<double> boundary{-1.25, -1.25, 0.75, 2.75, 2.75};
    for (std::size_t i = 0; i < boundary.size(); ++i)
    {
        assert_near(merged.speeds[i], boundary[i], 1.0e-8);
    }

    const qmomkit::QmomState coincident = state_from_quadrature(qmomkit::QmomResult{{0.0, 0.0}, {0.5, 0.5}}, 3, 1, hyperbolic_options(true));
    const qmomkit::HyqmomCharacteristicSpeeds point = qmomkit::compute_hyqmom_characteristic_speeds(coincident);
    assert(point.ok());
    assert((point.speeds == std::vector<double>{0.0, 0.0, 0.0}));
}

void test_hyqmom_characteristic_speeds_apply_the_options_of_the_state()
{
    // The stored moments are reconstructed with the state's options. Two nodes
    // of weight ratio 1/3 at n = 2 give their abscissas, each twice, and their
    // mean, 0.75; rmin = 0.4, above that ratio, leaves one node at their mean,
    // 1.75, three times. In fixed mode, three nodes of which two coincide have
    // moments that support only two nodes, which is not realizable.
    const qmomkit::QmomResult two_nodes{{-1.25, 2.75}, {0.25, 0.75}};
    FamilySettings large_rmin = hyperbolic_options(true);
    large_rmin.qmom_options.rmin = 0.4;
    const std::vector<std::pair<FamilySettings, std::vector<double>>> cases{{hyperbolic_options(true), {-1.25, -1.25, 0.75, 2.75, 2.75}},
                                                                            {large_rmin, {1.75, 1.75, 1.75}}};
    for (const auto& [options, expected] : cases)
    {
        const qmomkit::QmomState state = state_from_quadrature(two_nodes, 5, 2, options);
        const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
        assert(result.ok());
        assert(result.speeds.size() == expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i)
        {
            assert_near(result.speeds[i], expected[i], 1.0e-14);
        }
    }

    const qmomkit::QmomState fixed =
        state_from_quadrature(qmomkit::QmomResult{{-1.25, 2.75, 2.75}, {0.25, 0.375, 0.375}}, 5, 2, hyperbolic_options(false));
    const qmomkit::HyqmomCharacteristicSpeeds refused = qmomkit::compute_hyqmom_characteristic_speeds(fixed);
    assert(refused.status == qmomkit::QmomStatus::not_realizable);
    assert(refused.message.rfind("Moment sequence supports at most 2 nodes", 0) == 0);
    assert(refused.speeds.empty());
    assert(refused.weights.empty());
    assert(refused.closure_moment == 0.0);
}

void test_hyqmom_speed_weights_and_closure_moment_are_those_of_the_reconstructed_quadrature()
{
    // Three nodes at n = 2 that are not the HyQMOM quadrature of their own
    // moments, as after advection. The speeds with their weights have the
    // stored moments m_0, ..., m_4 and, as m_5, the closure moment. The closure
    // moment is m_5 of the quadrature reconstructed from the stored moments,
    // 36.897, not m_5 of the nodes of the state, 36.460.
    const qmomkit::QmomResult nodes{{-1.0, 0.75, 2.5}, {0.25, 0.375, 0.375}};
    const qmomkit::QmomState state = state_from_quadrature(nodes, 5, 2, hyperbolic_options(true));
    const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
    assert(result.ok());
    assert(result.speeds.size() == 5);
    assert(result.weights.size() == result.speeds.size());
    std::vector<double> moments(6, 0.0);
    for (std::size_t i = 0; i < result.speeds.size(); ++i)
    {
        assert(result.weights[i] > 0.0);
        for (std::size_t k = 0; k < moments.size(); ++k)
        {
            moments[k] += result.weights[i] * std::pow(result.speeds[i], static_cast<double>(k));
        }
    }
    const std::vector<double>& stored = state.moment_values();
    for (std::size_t k = 0; k < stored.size(); ++k)
    {
        assert_near(moments[k], stored[k], 1.0e-13 * std::abs(stored[k]));
    }

    const qmomkit::QmomResult reconstruction =
        qmomkit::compute_qmom(qmomkit::QmomCase{qmomkit::MomentSet(stored), 2, state.qmom_options(), {}, state.family()});
    assert(reconstruction.ok());
    const double closure = qmomkit::evaluate_generalized_moment(reconstruction, 5.0);
    assert_near(result.closure_moment, closure, 1.0e-13 * closure);
    assert_near(moments[5], result.closure_moment, 1.0e-13 * closure);
    assert_near(result.closure_moment, 36.897, 1.0e-3);
    assert_near(qmomkit::evaluate_generalized_moment(nodes, 5.0), 36.460, 1.0e-3);
}

void test_qmom_rejects_zero_node_count()
{
    // A zero node count is invalid input for every combination of inversion
    // options. The adaptive bounded-support combination is the one that used to
    // report success with an empty quadrature, which a caller that checks ok()
    // before reading weights and abscissas cannot defend against.
    const qmomkit::MomentSet moments{1.0, 0.8, 2.8, 4.4};
    const qmomkit::AbscissaBounds bounds{-10.0, 10.0};

    const auto assert_rejected = [](const qmomkit::QmomResult& result)
    {
        assert(!result.ok());
        assert(result.status == qmomkit::QmomStatus::invalid_input);
        assert(result.message.find("positive") != std::string::npos);
        assert(result.weights.empty());
        assert(result.abscissas.empty());
    };

    for (const bool adaptive : {false, true})
    {
        qmomkit::QmomOptions options;
        options.adaptive = adaptive;

        assert_rejected(qmomkit::compute_qmom(moments, 0, options));
        assert_rejected(qmomkit::compute_qmom(moments, 0, options, bounds));
        assert_rejected(qmomkit::compute_qmom(qmomkit::QmomCase{moments, 0, options, bounds}));
    }
}

void test_qmom_rejects_fewer_than_2n_moments_with_or_without_bounds()
{
    // An n-node rule needs 2n moments, with or without bounds and in fixed or
    // adaptive mode: four moments support two nodes and nothing more. Bounds do
    // not turn a request the moments cannot support into a smaller rule, and do
    // not change how it is rejected. The largest counts would overflow 2n; they
    // are rejected without any attempt.
    const qmomkit::MomentSet moments{1.0, 0.8, 2.8, 4.4};
    const qmomkit::AbscissaBounds bounds{-10.0, 10.0};
    for (const bool adaptive : {false, true})
    {
        qmomkit::QmomOptions options;
        options.adaptive = adaptive;

        const qmomkit::QmomResult supported = qmomkit::compute_qmom(moments, 2, options, bounds);
        assert(supported.ok());
        assert(supported.weights.size() == 2);

        for (const std::size_t requested :
             {std::size_t{3}, std::size_t{64}, std::numeric_limits<std::size_t>::max() / 2 + 1, std::numeric_limits<std::size_t>::max()})
        {
            const qmomkit::QmomResult unbounded = qmomkit::compute_qmom(moments, requested, options);
            const qmomkit::QmomResult bounded = qmomkit::compute_qmom(moments, requested, options, bounds);
            for (const qmomkit::QmomResult* const result : {&unbounded, &bounded})
            {
                assert(!result->ok());
                assert(result->status == qmomkit::QmomStatus::invalid_input);
                assert(result->weights.empty());
            }
            const bool overflows = requested > std::numeric_limits<std::size_t>::max() / 2;
            assert(bounded.message == unbounded.message);
            assert(bounded.message ==
                   (overflows ? "max_nodes is too large to derive the required moment count." : "Moment sequence has fewer than 2*n entries."));
        }
    }
}

void test_qmom_rejects_non_finite_moments_with_or_without_bounds()
{
    // A non-finite value among the first 2n moments is invalid input with or
    // without bounds, in fixed or adaptive mode, and initial_state() throws on
    // it. With bounds in adaptive mode a rule of fewer nodes does not read the
    // value, so it must be rejected before any candidate is tried rather than
    // answered with that rule.
    const std::vector<double> rule_moments{1.0, 0.55, 0.3625, 0.259375}; // 0.4 at 0.25, 0.6 at 0.75
    const qmomkit::AbscissaBounds bounds{0.0, 1.0};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (const bool adaptive : {false, true})
    {
        qmomkit::QmomOptions options;
        options.adaptive = adaptive;
        assert(qmomkit::compute_qmom(qmomkit::MomentSet(rule_moments), 2, options, bounds).ok());

        for (std::size_t order = 0; order < rule_moments.size(); ++order)
        {
            for (const double non_finite : {nan, inf, -inf})
            {
                std::vector<double> values = rule_moments;
                values[order] = non_finite;
                const qmomkit::MomentSet moments(values);
                const qmomkit::QmomResult unbounded = qmomkit::compute_qmom(moments, 2, options);
                const qmomkit::QmomResult bounded = qmomkit::compute_qmom(moments, 2, options, bounds);
                for (const qmomkit::QmomResult* const result : {&unbounded, &bounded})
                {
                    assert(result->status == qmomkit::QmomStatus::invalid_input);
                    assert(result->message == "Moment sequence contains non-finite values.");
                    assert(result->weights.empty() && result->abscissas.empty());
                }

                bool threw = false;
                try
                {
                    static_cast<void>(qmomkit::QmomCase{moments, 2, options, bounds}.initial_state());
                }
                catch (const std::runtime_error& error)
                {
                    threw = std::string(error.what()) == "QMOM initial state reconstruction failed: Moment sequence contains non-finite values.";
                }
                assert(threw);
            }
        }
    }
}

void test_qmom_initial_state_rejects_non_finite_moments_above_2n_minus_1()
{
    // The reconstruction reads only the first 2n moments, so compute_qmom
    // accepts a non-finite moment above them. It is still invalid input, so
    // initial_state() rejects it, as state_candidate() does.
    std::vector<double> values{1.0, 0.55, 0.3625, 0.259375, 0.19140625};
    values[4] = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::QmomCase qmom_case{qmomkit::MomentSet(values), 2};
    assert(qmomkit::compute_qmom(qmom_case).ok());
    assert(qmom_case.state_candidate(qmom_case.moments).status == qmomkit::StateCandidateStatus::invalid_input);

    bool threw = false;
    try
    {
        static_cast<void>(qmom_case.initial_state());
    }
    catch (const std::runtime_error& error)
    {
        threw = std::string(error.what()) == "QMOM initial state reconstruction failed: Moment sequence contains non-finite values.";
    }
    assert(threw);
}

void test_qmom_recovers_bounded_rule_of_large_magnitude()
{
    const std::vector<double> abscissas{2.0e50, 5.0e50};
    const std::vector<double> weights{0.25, 0.75};
    const qmomkit::MomentSet moments(raw_moments_1d(abscissas, weights, 4));

    const qmomkit::QmomResult result = qmomkit::compute_qmom(moments, 2, {}, qmomkit::AbscissaBounds{1.0e50, 6.0e50});

    assert(result.ok());
    assert(result.abscissas.size() == abscissas.size());
    for (std::size_t node = 0; node < abscissas.size(); ++node)
    {
        assert_relative_near(result.abscissas[node], abscissas[node], 1.0e-12);
        assert_near(result.weights[node], weights[node], 1.0e-12);
    }
}

void test_qmom_bounds_margin_is_relative_to_the_nodes()
{
    // With bounds [0, 100] and nodes near 1, the margin is 1e-12, the largest
    // node magnitude times 1e-12, not 1e-10 from the bounds. A node at -5e-13
    // is accepted, one at -5e-11 is outside: fixed mode refuses it, and
    // adaptive mode reduces to the one node of the mean.
    const qmomkit::AbscissaBounds bounds{0.0, 100.0};
    const std::vector<double> weights{0.5, 0.5};
    const qmomkit::QmomResult inside =
        qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d({-5.0e-13, 1.0}, weights, 4)), 2, qmomkit::QmomOptions{false}, bounds);
    assert(inside.ok());
    assert(inside.weights.size() == 2);

    const qmomkit::MomentSet outside(raw_moments_1d({-5.0e-11, 1.0}, weights, 4));
    const qmomkit::QmomResult fixed = qmomkit::compute_qmom(outside, 2, qmomkit::QmomOptions{false}, bounds);
    assert(fixed.status == qmomkit::QmomStatus::not_realizable);
    assert(fixed.message == "Bounded-support Wheeler inversion returned nodes outside the configured interval.");

    const qmomkit::QmomResult adaptive = qmomkit::compute_qmom(outside, 2, qmomkit::QmomOptions{}, bounds);
    assert(adaptive.ok());
    assert(adaptive.weights.size() == 1);
    assert(adaptive.base_node_count == 1);
    assert_relative_near(adaptive.abscissas[0], outside[1] / outside[0], 1.0e-15);
}

void test_qmom_bounds_with_the_largest_double_as_upper_bound_check_the_lower_bound()
{
    // An upper bound of the largest double leaves the margin at the lower
    // bound to the nodes: with nodes near 1, a node at -1e-13 is accepted and
    // one at -1e-6 is outside.
    const qmomkit::AbscissaBounds bounds{0.0, std::numeric_limits<double>::max()};
    const std::vector<double> weights{0.5, 0.5};
    const qmomkit::QmomResult inside =
        qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d({-1.0e-13, 1.0}, weights, 4)), 2, qmomkit::QmomOptions{false}, bounds);
    assert(inside.ok());
    assert(inside.weights.size() == 2);

    const qmomkit::QmomResult outside =
        qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d({-1.0e-6, 1.0}, weights, 4)), 2, qmomkit::QmomOptions{false}, bounds);
    assert(outside.status == qmomkit::QmomStatus::not_realizable);
}

void test_qmom_bounds_accept_a_rule_of_fewer_points_at_once()
{
    // Eight moments of the two points 0.25 and 0.75 ask for four nodes. The
    // adaptive inversion at four gives the rule of the two points, which every
    // count down to two gives as well, and the bounds [0, 1] accept it after
    // that one inversion. It is the rule without bounds and the rule of a
    // request for two nodes.
    const qmomkit::MomentSet moments(raw_moments_1d({0.25, 0.75}, {0.4, 0.6}, 8));
    const qmomkit::AbscissaBounds bounds{0.0, 1.0};
    qmomkit::QmomResult bounded;
    assert_reconstruction_count(&ReconstructionCounters::wheeler_calls, 1, [&] { bounded = qmomkit::compute_qmom(moments, 4, {}, bounds); });
    assert(bounded.ok());
    assert(bounded.weights.size() == 2);
    assert(bounded.base_node_count == 2);
    for (const qmomkit::QmomResult& other : {qmomkit::compute_qmom(moments, 4, {}), qmomkit::compute_qmom(moments, 2, {}, bounds)})
    {
        assert(bounded.abscissas == other.abscissas);
        assert(bounded.weights == other.weights);
    }
    assert_relative_near(bounded.abscissas[0], 0.25, 1.0e-12);
    assert_relative_near(bounded.abscissas[1], 0.75, 1.0e-12);
}

void test_qmom_bounds_skip_the_counts_of_a_rule_outside_them()
{
    // The two points 0.25 and 1.25 carry the eight moments, and 1.25 lies
    // outside [0, 1]. The inversion at four gives these two points, which
    // every count down to two would give again, so the next candidate is one
    // node, at the mean 0.75, which the bounds accept. That takes two
    // inversions, and the result is the rule of a request for one node.
    const qmomkit::MomentSet moments(raw_moments_1d({0.25, 1.25}, {0.5, 0.5}, 8));
    const qmomkit::AbscissaBounds bounds{0.0, 1.0};
    qmomkit::QmomResult bounded;
    assert_reconstruction_count(&ReconstructionCounters::wheeler_calls, 2, [&] { bounded = qmomkit::compute_qmom(moments, 4, {}, bounds); });
    assert(bounded.ok());
    const qmomkit::QmomResult one_node = qmomkit::compute_qmom(moments, 1, {}, bounds);
    assert(bounded.abscissas == one_node.abscissas);
    assert(bounded.weights == one_node.weights);
    assert(bounded.abscissas == std::vector<double>{moments[1] / moments[0]});
}

void test_qmom_is_unit_covariant()
{
    const std::vector<double> reference_abscissas{-0.5, 1.75};
    const std::vector<double> weights{0.25, 0.75};
    const qmomkit::QmomOptions options{false};
    const qmomkit::QmomResult reference = qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d(reference_abscissas, weights, 4)), 2, options);
    assert(reference.ok());

    for (const double factor : std::vector<double>{1.0e-9, 1.0e-6, 1.0, 1.0e3, 1.0e6})
    {
        std::vector<double> scaled_abscissas = reference_abscissas;
        for (double& abscissa : scaled_abscissas)
        {
            abscissa *= factor;
        }
        const qmomkit::QmomResult result = qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d(scaled_abscissas, weights, 4)), 2, options);
        assert(result.ok());
        assert(result.weights.size() == reference.weights.size());
        for (std::size_t node = 0; node < result.weights.size(); ++node)
        {
            assert_near(result.weights[node], reference.weights[node], 1.0e-12);
            assert_near(result.abscissas[node] / factor, reference.abscissas[node], 1.0e-12);
        }
    }

    qmomkit::QmomOptions adaptive_options = options;
    adaptive_options.adaptive = true;
    const qmomkit::QmomResult adaptive_reference = qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d({0.25}, {1.0}, 4)), 2, adaptive_options);
    assert(adaptive_reference.ok());
    assert(adaptive_reference.weights.size() == 1);
    for (const double factor : std::vector<double>{1.0e-9, 1.0e6})
    {
        const qmomkit::QmomResult adaptive_result =
            qmomkit::compute_qmom(qmomkit::MomentSet(raw_moments_1d({0.25 * factor}, {1.0}, 4)), 2, adaptive_options);
        assert(adaptive_result.ok());
        assert(adaptive_result.weights.size() == adaptive_reference.weights.size());
        assert_near(adaptive_result.abscissas.front() / factor, adaptive_reference.abscissas.front(), 1.0e-12);
    }
}

void test_fixed_cqmom_refuses_point_mass_branch_in_every_unit()
{
    // The second x-branch is a point mass in y, so its conditional moments
    // support one y-node, not the two a fixed count requires. The refusal must
    // not depend on the sign roundoff gives the degenerate recurrence entry,
    // which changes with the unit of y.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.25, 0.25};
    for (const double unit : {1.0e-6, 1.0e-3, 0.37, 1.0, 3.0, 1.0e3, 1.0e6})
    {
        const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 2.0, 2.0}, {-0.5 * unit, 0.8 * unit, 0.3 * unit, 0.3 * unit}};
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(
            cqmom_case_from_tensor(hierarchy, {extents, raw_moments_from_terminals(extents, weights, abscissas)}, {}, qmomkit::QmomOptions{false}));
        assert(!result.ok());
        assert(result.status == qmomkit::CqmomStatus::qmom_failed);
        assert(result.failed_phase_space_dimension == 1);
    }
}

void test_one_dimensional_cqmom_agrees_with_qmom()
{
    const std::vector<double> moments = raw_moments_1d({-1.0, 2.0}, {0.4, 0.6}, 4);
    const qmomkit::QmomResult qmom = qmomkit::compute_qmom(qmomkit::MomentSet(moments), 2);

    const qmomkit::PhaseSpaceHierarchy hierarchy({2});
    const qmomkit::CqmomResult cqmom = qmomkit::compute_cqmom(qmomkit::CqmomCase{
        qmomkit::extract_cqmom_moments({{4}, moments}, qmomkit::create_cqmom_moment_layout(hierarchy)), {}, qmomkit::QmomOptions{false}});

    assert(qmom.ok());
    assert(cqmom.ok());
    assert(cqmom.quadrature.number_of_dimensions() == 1);
    assert(cqmom.quadrature.total_nodes() == 2);

    for (std::size_t node = 0; node < 2; ++node)
    {
        assert_near(cqmom.quadrature.weight({node}), qmom.weights[node], 1.0e-13);
        assert_near(cqmom.quadrature.abscissa(0, {node}), qmom.abscissas[node], 1.0e-13);
    }
}

void test_cqmom_public_api_two_dimensional_manufactured_case()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};

    const std::vector<double> x{-0.75, 1.25};
    const std::vector<double> y{0.2, 1.4};
    const std::vector<double> x_weights{0.35, 0.65};
    const std::vector<double> y_weights{0.8, 0.2};

    std::vector<double> weights(hierarchy.total_nodes(), 0.0);
    std::vector<std::vector<double>> abscissas(2, std::vector<double>(hierarchy.total_nodes(), 0.0));
    for (std::size_t i = 0; i < 2; ++i)
    {
        for (std::size_t j = 0; j < 2; ++j)
        {
            const std::size_t flat = hierarchy.flatten_node_index({i, j});
            weights[flat] = x_weights[i] * y_weights[j];
            abscissas[0][flat] = x[i];
            abscissas[1][flat] = y[j];
        }
    }

    const std::vector<double> moments = raw_moments_from_grid(hierarchy, extents, weights, abscissas);
    const auto cqmom_case =
        cqmom_case_from_tensor(hierarchy, {extents, moments}, {}, qmomkit::QmomOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed);
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(result.ok());
    assert(result.status == qmomkit::CqmomStatus::success);
    assert(!result.diagnostics.empty());
    for (const qmomkit::CqmomDiagnostics& diagnostics : result.diagnostics)
    {
        assert(diagnostics.qmom_status == qmomkit::QmomStatus::success);
        assert(diagnostics.conditional_moment_status == qmomkit::ConditionalMomentStatus::success);
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_moment_diagnostics.residual_norm.has_value());
            assert(diagnostics.conditional_moment_diagnostics.condition_estimate.has_value());
        }
    }

    for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
    {
        const std::size_t flat = hierarchy.flatten_node_index(node_index);
        assert_near(result.quadrature.weight(node_index), weights[flat], 1.0e-12);
        assert_near(result.quadrature.abscissa(0, node_index), abscissas[0][flat], 1.0e-12);
        assert_near(result.quadrature.abscissa(1, node_index), abscissas[1][flat], 1.0e-12);
    }

    const std::vector<double> first_node = result.quadrature.node({0, 0});
    const std::vector<double> last_node = result.quadrature.node({1, 1});
    assert(first_node.size() == 2);
    assert(last_node.size() == 2);
    assert_near(first_node[0], x[0], 1.0e-12);
    assert_near(first_node[1], y[0], 1.0e-12);
    assert_near(last_node[0], x[1], 1.0e-12);
    assert_near(last_node[1], y[1], 1.0e-12);
}

void test_cqmom_recovers_coordinates_of_disparate_magnitude()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> x{2.0e50, 5.0e50};
    const std::vector<double> y{-4.0e-50, 3.0e-50};
    const std::vector<double> x_weights{0.25, 0.75};
    const std::vector<double> y_weights{0.6, 0.4};
    std::vector<double> weights(hierarchy.total_nodes(), 0.0);
    std::vector<std::vector<double>> abscissas(2, std::vector<double>(hierarchy.total_nodes(), 0.0));
    for (std::size_t i = 0; i < 2; ++i)
    {
        for (std::size_t j = 0; j < 2; ++j)
        {
            const std::size_t flat = hierarchy.flatten_node_index({i, j});
            weights[flat] = x_weights[i] * y_weights[j];
            abscissas[0][flat] = x[i];
            abscissas[1][flat] = y[j];
        }
    }

    const qmomkit::QmomOptions options{false};
    auto cqmom_case = cqmom_case_from_tensor(hierarchy, {extents, raw_moments_from_grid(hierarchy, extents, weights, abscissas)}, {}, options,
                                             qmomkit::CqmomDiagnosticLevel::detailed);
    cqmom_case.abscissa_bounds = {qmomkit::AbscissaBounds{1.0e50, 6.0e50}, qmomkit::AbscissaBounds{-5.0e-50, 4.0e-50}};
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    const std::vector<double> reference_x{2.0, 5.0};
    const std::vector<double> reference_y{-4.0, 3.0};
    std::vector<std::vector<double>> reference_abscissas(2, std::vector<double>(hierarchy.total_nodes(), 0.0));
    for (std::size_t i = 0; i < 2; ++i)
    {
        for (std::size_t j = 0; j < 2; ++j)
        {
            const std::size_t flat = hierarchy.flatten_node_index({i, j});
            reference_abscissas[0][flat] = reference_x[i];
            reference_abscissas[1][flat] = reference_y[j];
        }
    }
    const auto reference_cqmom_case =
        cqmom_case_from_tensor(hierarchy, {extents, raw_moments_from_grid(hierarchy, extents, weights, reference_abscissas)}, {}, options,
                               qmomkit::CqmomDiagnosticLevel::detailed);
    const qmomkit::CqmomResult reference = qmomkit::compute_cqmom(reference_cqmom_case);

    assert(result.ok());
    assert(reference.ok());
    // Relative to the value itself: a floor of 1 would accept any y within 1e-11.
    const auto assert_relative_to = [](const double actual, const double expected, const double tolerance)
    { assert(std::abs(actual - expected) <= tolerance * std::abs(expected)); };
    for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
    {
        const std::size_t flat = hierarchy.flatten_node_index(node_index);
        assert_near(result.quadrature.weight(node_index), weights[flat], 1.0e-12);
        assert_relative_to(result.quadrature.abscissa(0, node_index), abscissas[0][flat], 1.0e-11);
        assert_relative_to(result.quadrature.abscissa(1, node_index), abscissas[1][flat], 1.0e-11);
        assert_near(result.quadrature.weight(node_index), reference.quadrature.weight(node_index), 1.0e-12);
        assert_relative_near(result.quadrature.abscissa(0, node_index) / 1.0e50, reference.quadrature.abscissa(0, node_index), 1.0e-11);
        assert_relative_near(result.quadrature.abscissa(1, node_index) / 1.0e-50, reference.quadrature.abscissa(1, node_index), 1.0e-11);
    }
    assert(!result.diagnostics.empty());
    std::vector<bool> bounded_dimension_seen(2, false);
    for (const qmomkit::CqmomDiagnostics& diagnostics : result.diagnostics)
    {
        if (!diagnostics.bounded_support_interval_present)
        {
            continue;
        }
        bounded_dimension_seen[diagnostics.phase_space_dimension] = true;
        const qmomkit::AbscissaBounds expected = cqmom_case.abscissa_bounds[diagnostics.phase_space_dimension].value();
        assert_relative_to(diagnostics.bounded_support_interval.lower, expected.lower, 1.0e-12);
        assert_relative_to(diagnostics.bounded_support_interval.upper, expected.upper, 1.0e-12);
    }
    assert(bounded_dimension_seen[0] && bounded_dimension_seen[1]);
}

void test_cqmom_public_api_reports_conditional_moment_failure()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.5, 0.5};
    const std::vector<std::vector<double>> abscissas{{-1.0, 1.0}, {2.0, -1.0}};
    qmomkit::ConditionalMomentOptions conditional_options;
    conditional_options.singular_tolerance = 1.0;
    const auto cqmom_case = cqmom_case_from_tensor(hierarchy, {extents, raw_moments_from_terminals(extents, weights, abscissas)}, conditional_options,
                                                   qmomkit::QmomOptions{false});

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::conditional_moment_failed);
    assert(result.failed_phase_space_dimension == 0);
    // The public contract makes the quadrature diagnostic-only whenever the
    // overall CQMOM result fails; callers must gate it on result.ok().
    assert(!result.message.empty());
    assert(result.message.find("Vandermonde") != std::string::npos);
    assert(!result.diagnostics.empty());
    const auto failed_diagnostic =
        std::find_if(result.diagnostics.begin(), result.diagnostics.end(), [](const qmomkit::CqmomDiagnostics& diagnostics)
                     { return diagnostics.conditional_moment_status == qmomkit::ConditionalMomentStatus::singular_system; });
    assert(failed_diagnostic != result.diagnostics.end());
    assert(failed_diagnostic->conditioning_level == 0);
    assert(failed_diagnostic->phase_space_dimension == 0);
    assert(failed_diagnostic->parent_path.empty());
    assert(!failed_diagnostic->message.empty());
}

void test_cqmom_public_api_exposes_adaptive_branch_counts()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.1, 0.3, 0.6};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 1.0}, {-2.0, 2.0, 3.0}};
    const std::vector<double> moments = raw_moments_from_terminals(extents, weights, abscissas);

    const auto cqmom_case =
        cqmom_case_from_tensor(hierarchy, {extents, moments}, {}, {true, 1.0e-10, 1.0e-10, 1.0e-12}, qmomkit::CqmomDiagnosticLevel::basic);
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(result.ok());
    assert(result.quadrature.adaptive_branch_counts_enabled());
    assert(!result.quadrature.has_rectangular_storage());
    assert(result.quadrature.total_nodes() == 3);
    assert(result.quadrature.terminal_paths().size() == 3);

    bool saw_reduced_branch = false;
    for (const qmomkit::CqmomDiagnostics& diagnostics : result.diagnostics)
    {
        assert(diagnostics.adaptive_branch_counts_enabled);
        if (diagnostics.conditioning_level == 1 && diagnostics.parent_path == qmomkit::ConditioningPath({1}))
        {
            saw_reduced_branch = true;
            assert(diagnostics.requested_node_count == 2);
            assert(diagnostics.actual_node_count == 1);
            assert(diagnostics.adaptive_node_count_reduced);
        }
    }
    assert(saw_reduced_branch);
}

void test_cqmom_adaptive_root_branch_uses_relative_rmin_only()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const double density_scale = 0.05;
    const std::vector<double> weights(4, 0.25 * density_scale);
    const std::vector<std::vector<double>> abscissas{{10.0, 10.0, 20.0, 20.0}, {-1.0, 1.0, -1.0, 1.0}};
    const qmomkit::QmomOptions qmom_options{true, 0.1, 1.0e-10, 1.0e-30};
    const auto cqmom_case = cqmom_case_from_tensor(hierarchy, {extents, raw_moments_from_terminals(extents, weights, abscissas)}, {}, qmom_options,
                                                   qmomkit::CqmomDiagnosticLevel::basic);

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 4);
    assert_near(std::accumulate(result.quadrature.weights().begin(), result.quadrature.weights().end(), 0.0), density_scale, 1.0e-14);

    bool saw_unreduced_root = false;
    for (const qmomkit::CqmomDiagnostics& diagnostics : result.diagnostics)
    {
        if (diagnostics.conditioning_level == 0)
        {
            saw_unreduced_root = true;
            assert(diagnostics.actual_node_count == 2);
            assert(!diagnostics.adaptive_node_count_reduced);
        }
    }
    assert(saw_unreduced_root);
}

void test_cqmom_diagnostic_levels_control_expensive_diagnostics()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 1.5, 1.5}, {0.25, 2.0, 0.25, 2.0}};
    const std::vector<double> moments = raw_moments_from_grid(hierarchy, extents, weights, abscissas);

    // Built without a diagnostic level, so the library default applies.
    const qmomkit::CqmomCase default_cqmom_case{
        qmomkit::extract_cqmom_moments({extents, moments}, qmomkit::create_cqmom_moment_layout(hierarchy)), {}, qmomkit::QmomOptions{false}};
    assert(default_cqmom_case.diagnostic_level == qmomkit::CqmomDiagnosticLevel::none);

    qmomkit::internal::performance::CounterSession default_session;
    const qmomkit::CqmomResult default_result = [&]()
    {
        qmomkit::internal::performance::CounterScope scope(default_session);
        return qmomkit::compute_cqmom(default_cqmom_case);
    }();
    assert(default_result.ok());
    assert(default_result.diagnostics.empty());
    assert(default_session.snapshot().linear_algebra.condition_estimates == 0);

    qmomkit::CqmomCase detailed_cqmom_case = default_cqmom_case;
    detailed_cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::detailed;
    const qmomkit::CqmomResult detailed_result = qmomkit::compute_cqmom(detailed_cqmom_case);
    assert(detailed_result.ok());
    assert_same_quadrature(default_result.quadrature, detailed_result.quadrature, 1.0e-13);
    assert(!detailed_result.diagnostics.empty());
    assert(detailed_result.diagnostics.front().conditional_moment_diagnostics.residual_norm.has_value());
    assert(detailed_result.diagnostics.front().conditional_moment_diagnostics.condition_estimate.has_value());

    qmomkit::CqmomCase basic_cqmom_case = default_cqmom_case;
    basic_cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::basic;
    const qmomkit::CqmomResult basic_result = qmomkit::compute_cqmom(basic_cqmom_case);
    assert(basic_result.ok());
    assert_same_quadrature(default_result.quadrature, basic_result.quadrature, 1.0e-13);
    assert(basic_result.diagnostics.size() == detailed_result.diagnostics.size());
    for (const qmomkit::CqmomDiagnostics& diagnostics : basic_result.diagnostics)
    {
        assert(diagnostics.qmom_status == qmomkit::QmomStatus::success);
        assert(diagnostics.conditional_moment_status == qmomkit::ConditionalMomentStatus::success);
        assert(!diagnostics.conditional_moment_diagnostics.residual_norm.has_value());
        assert(!diagnostics.conditional_moment_diagnostics.condition_estimate.has_value());
        assert(!diagnostics.conditional_moment_diagnostics.conditioning_warning);
    }
}

void test_cqmom_none_diagnostics_preserves_failure_context()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    auto silent_cqmom_case = cqmom_case_from_tensor(hierarchy, {{4, 4}, std::vector<double>(16, 0.0)}, {}, qmomkit::QmomOptions{false});
    silent_cqmom_case.diagnostic_level = qmomkit::CqmomDiagnosticLevel::none;

    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(silent_cqmom_case);

    assert(!result.ok());
    assert(result.status == qmomkit::CqmomStatus::qmom_failed);
    assert(!result.message.empty());
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.front().qmom_status != qmomkit::QmomStatus::success);
    assert(!result.diagnostics.front().message.empty());
}

void test_cqmom_settings_format()
{
    const std::string formatted = qmomkit::format_cqmom_settings(true, qmomkit::VandermondeSolver::dense, qmomkit::CqmomDiagnosticLevel::detailed);
    assert(formatted.find("adaptive = enabled") != std::string::npos);
    assert(formatted.find("Vandermonde solver = dense") != std::string::npos);
    assert(formatted.find("diagnostic level = detailed") != std::string::npos);

    const std::string pivoted_qr =
        qmomkit::format_cqmom_settings(false, qmomkit::VandermondeSolver::pivoted_qr, qmomkit::CqmomDiagnosticLevel::basic);
    assert(pivoted_qr.find("adaptive = disabled") != std::string::npos);
    assert(pivoted_qr.find("Vandermonde solver = pivoted_qr") != std::string::npos);
    assert(pivoted_qr.find("diagnostic level = basic") != std::string::npos);

    const std::string svd = qmomkit::format_cqmom_settings(false, qmomkit::VandermondeSolver::svd, qmomkit::CqmomDiagnosticLevel::basic);
    assert(svd.find("Vandermonde solver = svd") != std::string::npos);

    const std::string moore_penrose =
        qmomkit::format_cqmom_settings(false, qmomkit::VandermondeSolver::moore_penrose, qmomkit::CqmomDiagnosticLevel::basic);
    assert(moore_penrose.find("Vandermonde solver = moore_penrose") != std::string::npos);
}

void test_cqmom_diagnostics_default_bounded_support_placeholder()
{
    const qmomkit::CqmomDiagnostics diagnostics;
    assert(!diagnostics.bounded_support_checked);
    assert(!diagnostics.bounded_support_interval_present);
    assert_near(diagnostics.bounded_support_interval.lower, 0.0, 0.0);
    assert_near(diagnostics.bounded_support_interval.upper, 0.0, 0.0);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"moment_set_public_container_behavior", test_moment_set_public_container_behavior},
            {"cqmom_prepared_case_and_state_assignment_preserve_independent_values",
             test_cqmom_prepared_case_and_state_assignment_preserve_independent_values},
            {"cqmom_moment_layout_two_dimensional_reduced_set", test_cqmom_moment_layout_two_dimensional_reduced_set},
            {"cqmom_moment_layout_three_dimensional_recursive_indices", test_cqmom_moment_layout_three_dimensional_recursive_indices},
            {"cqmom_moment_layout_non_identity_conditioning_order", test_cqmom_moment_layout_non_identity_conditioning_order},
            {"cqmom_moment_layout_unequal_node_counts", test_cqmom_moment_layout_unequal_node_counts},
            {"extract_cqmom_moments_takes_required_tensor_values", test_extract_cqmom_moments_takes_required_tensor_values},
            {"cqmom_moment_data_lookup_reflects_public_value_updates", test_cqmom_moment_data_lookup_reflects_public_value_updates},
            {"extract_cqmom_moments_respects_non_identity_conditioning_order", test_extract_cqmom_moments_respects_non_identity_conditioning_order},
            {"extract_cqmom_moments_handles_unequal_node_counts", test_extract_cqmom_moments_handles_unequal_node_counts},
            {"extract_cqmom_moments_reports_missing_tensor_moment", test_extract_cqmom_moments_reports_missing_tensor_moment},
            {"create_cqmom_moment_data_converts_valid_selected_result", test_create_cqmom_moment_data_converts_valid_selected_result},
            {"create_cqmom_moment_data_rejects_failed_selected_result", test_create_cqmom_moment_data_rejects_failed_selected_result},
            {"create_cqmom_moment_data_rejects_index_order_mismatch", test_create_cqmom_moment_data_rejects_index_order_mismatch},
            {"create_cqmom_moment_data_rejects_missing_values", test_create_cqmom_moment_data_rejects_missing_values},
            {"create_cqmom_moment_data_rejects_extra_values", test_create_cqmom_moment_data_rejects_extra_values},
            {"create_cqmom_moment_data_rejects_non_finite_values", test_create_cqmom_moment_data_rejects_non_finite_values},
            {"create_cqmom_moment_data_from_independent_product_selected_moments",
             test_create_cqmom_moment_data_from_independent_product_selected_moments},
            {"cqmom_case_promotes_to_state_and_exposes_quadrature", test_cqmom_case_promotes_to_state_and_exposes_quadrature},
            {"cqmom_state_candidate_matches_initial_state", test_cqmom_state_candidate_matches_initial_state},
            {"cqmom_state_candidate_applies_coordinate_policies", test_cqmom_state_candidate_applies_coordinate_policies},
            {"cqmom_state_candidate_reports_failures_without_throwing", test_cqmom_state_candidate_reports_failures_without_throwing},
            {"cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds", test_cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds},
            {"cqmom_candidate_layouts_must_match_the_coordinate_families", test_cqmom_candidate_layouts_must_match_the_coordinate_families},
            {"cqmom_coordinate_policy_reads_the_moments_of_a_hyperbolic_coordinate",
             test_cqmom_coordinate_policy_reads_the_moments_of_a_hyperbolic_coordinate},
            {"cqmom_diagnostics_carry_the_chyqmom_flags", test_cqmom_diagnostics_carry_the_chyqmom_flags},
            {"cqmom_diagnostics_carry_the_flags_of_three_chyqmom_coordinates", test_cqmom_diagnostics_carry_the_flags_of_three_chyqmom_coordinates},
            {"cqmom_diagnostics_carry_the_chyqmom_flags_of_every_parent_node", test_cqmom_diagnostics_carry_the_chyqmom_flags_of_every_parent_node},
            {"cqmom_case_public_api_rejects_missing_values", test_cqmom_case_public_api_rejects_missing_values},
            {"cqmom_case_public_api_rejects_non_finite_values", test_cqmom_case_public_api_rejects_non_finite_values},
            {"cqmom_case_public_api_rejects_invalid_options", test_cqmom_case_public_api_rejects_invalid_options},
            {"cqmom_case_public_api_rejects_incompatible_layout", test_cqmom_case_public_api_rejects_incompatible_layout},
            {"cqmom_public_api_rejects_unrepresentable_required_moment_extent_before_storage",
             test_cqmom_public_api_rejects_unrepresentable_required_moment_extent_before_storage},
            {"qmom_public_api_matches_wheeler", test_qmom_public_api_matches_wheeler},
            {"qmom_state_candidate_matches_initial_state", test_qmom_state_candidate_matches_initial_state},
            {"qmom_state_candidate_applies_the_realizability_policy", test_qmom_state_candidate_applies_the_realizability_policy},
            {"qmom_state_candidate_accepts_indeterminate_moments_when_allowed", test_qmom_state_candidate_accepts_indeterminate_moments_when_allowed},
            {"qmom_state_candidate_reports_failures_without_throwing", test_qmom_state_candidate_reports_failures_without_throwing},
            {"qmom_absorbing_lower_requires_abscissa_bounds", test_qmom_absorbing_lower_requires_abscissa_bounds},
            {"qmom_absorbing_lower_requires_adaptive_node_counts", test_qmom_absorbing_lower_requires_adaptive_node_counts},
            {"qmom_absorbing_lower_accepts_bounded_adaptive_cases", test_qmom_absorbing_lower_accepts_bounded_adaptive_cases},
            {"qmom_state_carries_absorbing_lower", test_qmom_state_carries_absorbing_lower},
            {"qmom_hyperbolic_family_is_the_hyperbolic_reconstruction", test_qmom_hyperbolic_family_is_the_hyperbolic_reconstruction},
            {"qmom_hyperbolic_family_takes_no_abscissa_bounds", test_qmom_hyperbolic_family_takes_no_abscissa_bounds},
            {"qmom_hyperbolic_state_holds_up_to_n_plus_one_nodes", test_qmom_hyperbolic_state_holds_up_to_n_plus_one_nodes},
            {"qmom_hyperbolic_state_candidate_stores_the_moments_of_its_quadrature",
             test_qmom_hyperbolic_state_candidate_stores_the_moments_of_its_quadrature},
            {"qmom_hyperbolic_state_candidate_needs_two_n_plus_one_moments", test_qmom_hyperbolic_state_candidate_needs_two_n_plus_one_moments},
            {"qmom_generalized_family_is_the_generalized_reconstruction", test_qmom_generalized_family_is_the_generalized_reconstruction},
            {"qmom_generalized_node_count_must_exceed_n", test_qmom_generalized_node_count_must_exceed_n},
            {"qmom_generalized_nu_must_be_finite", test_qmom_generalized_nu_must_be_finite},
            {"qmom_generalized_normal_continuation_takes_no_abscissa_bounds", test_qmom_generalized_normal_continuation_takes_no_abscissa_bounds},
            {"qmom_generalized_reports_the_input_checks_of_m0_to_m2n", test_qmom_generalized_reports_the_input_checks_of_m0_to_m2n},
            {"qmom_generalized_reads_no_moments_beyond_m2n", test_qmom_generalized_reads_no_moments_beyond_m2n},
            {"qmom_generalized_continues_a_reduced_quadrature_to_the_generalized_node_count",
             test_qmom_generalized_continues_a_reduced_quadrature_to_the_generalized_node_count},
            {"qmom_generalized_non_finite_sigma_is_refused_in_fixed_mode", test_qmom_generalized_non_finite_sigma_is_refused_in_fixed_mode},
            {"qmom_generalized_refuses_an_unsupported_continuation", test_qmom_generalized_refuses_an_unsupported_continuation},
            {"qmom_case_of_the_chyqmom_family_is_refused", test_qmom_case_of_the_chyqmom_family_is_refused},
            {"qmom_generalized_fixed_mode_refuses_moments_below_the_boundary", test_qmom_generalized_fixed_mode_refuses_moments_below_the_boundary},
            {"qmom_generalized_strongly_negative_nu_reproduces_the_moments", test_qmom_generalized_strongly_negative_nu_reproduces_the_moments},
            {"qmom_generalized_overflow_is_not_realizable", test_qmom_generalized_overflow_is_not_realizable},
            {"qmom_generalized_state_holds_up_to_its_node_count", test_qmom_generalized_state_holds_up_to_its_node_count},
            {"qmom_generalized_gamma_continues_to_the_laguerre_rule", test_qmom_generalized_gamma_continues_to_the_laguerre_rule},
            {"qmom_generalized_gamma_default_support_is_zero_to_the_largest_double",
             test_qmom_generalized_gamma_default_support_is_zero_to_the_largest_double},
            {"qmom_generalized_gamma_shifts_to_the_lower_bound", test_qmom_generalized_gamma_shifts_to_the_lower_bound},
            {"qmom_generalized_gamma_reduces_moments_outside_the_support", test_qmom_generalized_gamma_reduces_moments_outside_the_support},
            {"qmom_generalized_gamma_returns_the_classical_quadrature_on_the_boundary",
             test_qmom_generalized_gamma_returns_the_classical_quadrature_on_the_boundary},
            {"qmom_generalized_gamma_refuses_nodes_beyond_the_upper_bound", test_qmom_generalized_gamma_refuses_nodes_beyond_the_upper_bound},
            {"qmom_generalized_gamma_does_not_read_nu", test_qmom_generalized_gamma_does_not_read_nu},
            {"qmom_generalized_lognormal_continues_to_the_stieltjes_wigert_rule",
             test_qmom_generalized_lognormal_continues_to_the_stieltjes_wigert_rule},
            {"qmom_generalized_lognormal_shifts_to_the_lower_bound", test_qmom_generalized_lognormal_shifts_to_the_lower_bound},
            {"qmom_generalized_lognormal_reduces_moments_outside_the_support", test_qmom_generalized_lognormal_reduces_moments_outside_the_support},
            {"qmom_generalized_lognormal_does_not_read_nu", test_qmom_generalized_lognormal_does_not_read_nu},
            {"qmom_generalized_beta_continues_to_the_jacobi_rule", test_qmom_generalized_beta_continues_to_the_jacobi_rule},
            {"qmom_generalized_beta_default_support_is_the_unit_interval", test_qmom_generalized_beta_default_support_is_the_unit_interval},
            {"qmom_generalized_beta_maps_to_the_bounds", test_qmom_generalized_beta_maps_to_the_bounds},
            {"qmom_generalized_beta_reduces_moments_outside_the_support", test_qmom_generalized_beta_reduces_moments_outside_the_support},
            {"qmom_generalized_beta_does_not_read_nu", test_qmom_generalized_beta_does_not_read_nu},
            {"qmom_generalized_gamma_reports_input_failures_at_once", test_qmom_generalized_gamma_reports_input_failures_at_once},
            {"qmom_generalized_continues_a_boundary_reduction_by_rmin", test_qmom_generalized_continues_a_boundary_reduction_by_rmin},
            {"qmom_growth_trial_of_the_generalized_family_is_a_single_attempt", test_qmom_growth_trial_of_the_generalized_family_is_a_single_attempt},
            {"qmom_growth_trial_of_the_other_families_is_compute_qmom", test_qmom_growth_trial_of_the_other_families_is_compute_qmom},
            {"qmom_classical_base_node_count_is_the_node_count", test_qmom_classical_base_node_count_is_the_node_count},
            {"qmom_hyperbolic_base_node_count_is_n_for_its_n_plus_one_nodes", test_qmom_hyperbolic_base_node_count_is_n_for_its_n_plus_one_nodes},
            {"qmom_failed_reconstructions_have_base_node_count_zero", test_qmom_failed_reconstructions_have_base_node_count_zero},
            {"qmom_result_initialized_with_its_first_four_members_has_base_node_count_zero",
             test_qmom_result_initialized_with_its_first_four_members_has_base_node_count_zero},
            {"qmom_state_base_node_count_is_that_of_its_reconstruction", test_qmom_state_base_node_count_is_that_of_its_reconstruction},
            {"hyqmom_characteristic_speeds_refuse_the_other_families", test_hyqmom_characteristic_speeds_refuse_the_other_families},
            {"hyqmom_characteristic_speeds_are_those_of_the_stored_moments", test_hyqmom_characteristic_speeds_are_those_of_the_stored_moments},
            {"hyqmom_characteristic_speeds_of_moments_on_the_boundary_to_rounding_are_those_of_the_classical_quadrature",
             test_hyqmom_characteristic_speeds_of_moments_on_the_boundary_to_rounding_are_those_of_the_classical_quadrature},
            {"hyqmom_characteristic_speeds_at_node_count_one_are_the_mean_and_the_mean_shifted_by_sqrt3_sigma",
             test_hyqmom_characteristic_speeds_at_node_count_one_are_the_mean_and_the_mean_shifted_by_sqrt3_sigma},
            {"hyqmom_characteristic_speeds_of_a_classical_quadrature_are_its_abscissas_twice_and_their_mean",
             test_hyqmom_characteristic_speeds_of_a_classical_quadrature_are_its_abscissas_twice_and_their_mean},
            {"hyqmom_characteristic_speeds_count_only_the_nodes_that_the_moments_resolve",
             test_hyqmom_characteristic_speeds_count_only_the_nodes_that_the_moments_resolve},
            {"hyqmom_characteristic_speeds_apply_the_options_of_the_state", test_hyqmom_characteristic_speeds_apply_the_options_of_the_state},
            {"hyqmom_speed_weights_and_closure_moment_are_those_of_the_reconstructed_quadrature",
             test_hyqmom_speed_weights_and_closure_moment_are_those_of_the_reconstructed_quadrature},
            {"qmom_rejects_zero_node_count", test_qmom_rejects_zero_node_count},
            {"qmom_rejects_fewer_than_2n_moments_with_or_without_bounds", test_qmom_rejects_fewer_than_2n_moments_with_or_without_bounds},
            {"qmom_rejects_non_finite_moments_with_or_without_bounds", test_qmom_rejects_non_finite_moments_with_or_without_bounds},
            {"qmom_initial_state_rejects_non_finite_moments_above_2n_minus_1", test_qmom_initial_state_rejects_non_finite_moments_above_2n_minus_1},
            {"qmom_recovers_bounded_rule_of_large_magnitude", test_qmom_recovers_bounded_rule_of_large_magnitude},
            {"qmom_bounds_margin_is_relative_to_the_nodes", test_qmom_bounds_margin_is_relative_to_the_nodes},
            {"qmom_bounds_with_the_largest_double_as_upper_bound_check_the_lower_bound",
             test_qmom_bounds_with_the_largest_double_as_upper_bound_check_the_lower_bound},
            {"qmom_bounds_accept_a_rule_of_fewer_points_at_once", test_qmom_bounds_accept_a_rule_of_fewer_points_at_once},
            {"qmom_bounds_skip_the_counts_of_a_rule_outside_them", test_qmom_bounds_skip_the_counts_of_a_rule_outside_them},
            {"qmom_is_unit_covariant", test_qmom_is_unit_covariant},
            {"one_dimensional_cqmom_agrees_with_qmom", test_one_dimensional_cqmom_agrees_with_qmom},
            {"cqmom_public_api_two_dimensional_manufactured_case", test_cqmom_public_api_two_dimensional_manufactured_case},
            {"cqmom_recovers_coordinates_of_disparate_magnitude", test_cqmom_recovers_coordinates_of_disparate_magnitude},
            {"fixed_cqmom_refuses_point_mass_branch_in_every_unit", test_fixed_cqmom_refuses_point_mass_branch_in_every_unit},
            {"cqmom_public_api_reports_conditional_moment_failure", test_cqmom_public_api_reports_conditional_moment_failure},
            {"cqmom_public_api_exposes_adaptive_branch_counts", test_cqmom_public_api_exposes_adaptive_branch_counts},
            {"cqmom_adaptive_root_branch_uses_relative_rmin_only", test_cqmom_adaptive_root_branch_uses_relative_rmin_only},
            {"cqmom_diagnostic_levels_control_expensive_diagnostics", test_cqmom_diagnostic_levels_control_expensive_diagnostics},
            {"cqmom_none_diagnostics_preserves_failure_context", test_cqmom_none_diagnostics_preserves_failure_context},
            {"cqmom_settings_format", test_cqmom_settings_format},
            {"cqmom_diagnostics_default_bounded_support_placeholder", test_cqmom_diagnostics_default_bounded_support_placeholder},
        });
}
