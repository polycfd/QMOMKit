#include "conditional_vandermonde_matrix.hpp"
#include "internal/cqmom_case.hpp"
#include "internal/hyperbolic_quadrature.hpp"
#include "internal/moment_source.hpp"
#include "internal/performance.hpp"
#include "internal/recursive_quadrature.hpp"
#include "internal/vandermonde.hpp"
#include "qmomkit/qmom.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <cassert>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

double raw_moment_1d(const std::vector<double>& nodes, const std::vector<double>& weights, const std::size_t order)
{
    double value = 0.0;
    for (std::size_t node = 0; node < nodes.size(); ++node)
    {
        value += weights[node] * std::pow(nodes[node], static_cast<int>(order));
    }
    return value;
}

qmomkit::CqmomMomentData independent_product_moments(const qmomkit::CqmomMomentLayout& layout)
{
    const std::vector<std::vector<double>> nodes_by_dimension{{-0.5, 1.0}, {0.25, 1.5}, {-1.25, 0.75}};
    const std::vector<std::vector<double>> weights_by_dimension{{0.4, 0.6}, {0.7, 0.3}, {0.2, 0.8}};
    assert(layout.hierarchy.number_of_dimensions() <= nodes_by_dimension.size());

    std::vector<double> values;
    values.reserve(layout.required_indices.size());
    for (const qmomkit::MultiIndexView index : layout.required_indices)
    {
        double value = 1.0;
        for (std::size_t dimension = 0; dimension < layout.hierarchy.number_of_dimensions(); ++dimension)
        {
            value *= raw_moment_1d(nodes_by_dimension[dimension], weights_by_dimension[dimension], index[dimension]);
        }
        values.push_back(value);
    }
    return qmomkit::CqmomMomentData{layout, std::move(values)};
}

void assert_near(const double actual, const double expected)
{
    assert(std::abs(actual - expected) < 1.0e-12);
}

void assert_vector_near(const std::vector<double>& actual, const std::vector<double>& expected)
{
    assert(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        assert_near(actual[i], expected[i]);
    }
}

qmomkit::RawMomentTensor independent_product_moment_tensor(const qmomkit::PhaseSpaceHierarchy& hierarchy)
{
    const std::vector<std::vector<double>> nodes_by_dimension{{-0.5, 1.0}, {0.25, 1.5}, {-1.25, 0.75}};
    const std::vector<std::vector<double>> weights_by_dimension{{0.4, 0.6}, {0.7, 0.3}, {0.2, 0.8}};
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat_index = 0; flat_index < values.size(); ++flat_index)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat_index, extents);
        double value = 1.0;
        for (std::size_t dimension = 0; dimension < hierarchy.number_of_dimensions(); ++dimension)
        {
            value *= raw_moment_1d(nodes_by_dimension[dimension], weights_by_dimension[dimension], index[dimension]);
        }
        values[flat_index] = value;
    }
    return qmomkit::RawMomentTensor{extents, std::move(values)};
}

void assert_same_cqmom_result(const qmomkit::CqmomResult& actual, const qmomkit::CqmomResult& expected)
{
    assert(actual.status == expected.status);
    assert(actual.ok() == expected.ok());
    assert(actual.quadrature.weights().size() == expected.quadrature.weights().size());
    assert(actual.quadrature.abscissas().size() == expected.quadrature.abscissas().size());
    for (std::size_t node = 0; node < actual.quadrature.weights().size(); ++node)
    {
        assert_near(actual.quadrature.weights()[node], expected.quadrature.weights()[node]);
    }
    for (std::size_t dimension = 0; dimension < actual.quadrature.abscissas().size(); ++dimension)
    {
        assert(actual.quadrature.abscissas()[dimension].size() == expected.quadrature.abscissas()[dimension].size());
        for (std::size_t node = 0; node < actual.quadrature.abscissas()[dimension].size(); ++node)
        {
            assert_near(actual.quadrature.abscissas()[dimension][node], expected.quadrature.abscissas()[dimension][node]);
        }
    }
}

void assert_active_count_counters(const qmomkit::internal::performance::PerformanceCounters& counters, const std::size_t expected_derivations,
                                  const std::size_t expected_validations, const std::size_t expected_transition_builds)
{
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.cqmom_topology.active_count_derivations == expected_derivations);
    assert(counters.cqmom_topology.active_count_validations == expected_validations);
    assert(counters.cqmom_topology.active_count_transition_builds == expected_transition_builds);
#else
    (void)expected_derivations;
    (void)expected_validations;
    (void)expected_transition_builds;
    assert(counters.cqmom_topology.active_count_derivations == 0);
    assert(counters.cqmom_topology.active_count_validations == 0);
    assert(counters.cqmom_topology.active_count_transition_builds == 0);
#endif
}

qmomkit::RawMomentTensor adaptive_ragged_moment_tensor()
{
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.5};
    const std::vector<std::vector<double>> abscissas{{-1.0, 1.0, 1.0}, {0.0, -0.5, 0.5}};
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat_index = 0; flat_index < values.size(); ++flat_index)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat_index, extents);
        for (std::size_t node = 0; node < weights.size(); ++node)
        {
            double contribution = weights[node];
            for (std::size_t dimension = 0; dimension < abscissas.size(); ++dimension)
            {
                contribution *= std::pow(abscissas[dimension][node], static_cast<int>(index[dimension]));
            }
            values[flat_index] += contribution;
        }
    }
    return {extents, std::move(values)};
}

qmomkit::CqmomState adaptive_ragged_state()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::QmomOptions qmom_options;
    qmom_options.adaptive = true;
    qmom_options.rmin = 1.0e-10;
    qmom_options.eabs = 1.0e-12;
    qmom_options.cutoff = 1.0e-12;
    const qmomkit::CqmomCase cqmom_case{qmomkit::extract_cqmom_moments(adaptive_ragged_moment_tensor(), layout), {}, qmom_options};
    return qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case).initial_state();
}

void test_instrumentation_mode_matches_build_option()
{
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(qmomkit::internal::performance::enabled());
#else
    assert(!qmomkit::internal::performance::enabled());
#endif
}

void test_counter_scope_records_direct_events_when_enabled()
{
    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        qmomkit::internal::performance::record_qmom_reconstruction();
        qmomkit::internal::performance::record_wheeler_call();
        qmomkit::internal::performance::record_vandermonde_solve(qmomkit::internal::performance::VandermondeSolveKind::bjorck_pereyra);
        qmomkit::internal::performance::record_vandermonde_solve(qmomkit::internal::performance::VandermondeSolveKind::pivoted_qr);
        qmomkit::internal::performance::record_vandermonde_solve(qmomkit::internal::performance::VandermondeSolveKind::svd);
        qmomkit::internal::performance::record_active_count_derivation();
        qmomkit::internal::performance::record_active_count_validation();
        qmomkit::internal::performance::record_active_count_transition_build();
        qmomkit::internal::performance::record_embedded_rk_step(true);
        qmomkit::internal::performance::record_embedded_rk_step(false);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.qmom_reconstructions == 1);
    assert(counters.reconstruction.wheeler_calls == 1);
    assert(counters.linear_algebra.vandermonde_solves == 3);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 1);
    assert(counters.linear_algebra.pivoted_qr_solves == 1);
    assert(counters.linear_algebra.svd_solves == 1);
    assert_active_count_counters(counters, 1, 1, 1);
    assert(counters.time_integration.embedded_rk_accepted_steps == 1);
    assert(counters.time_integration.embedded_rk_rejected_steps == 1);

    session.reset();
    const qmomkit::internal::performance::PerformanceCounters reset_counters = session.snapshot();
    assert(reset_counters.linear_algebra.vandermonde_solves == 0);
    assert(reset_counters.linear_algebra.svd_solves == 0);
#else
    assert(counters.reconstruction.qmom_reconstructions == 0);
    assert(counters.reconstruction.wheeler_calls == 0);
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
    assert_active_count_counters(counters, 0, 0, 0);
    assert(counters.time_integration.embedded_rk_accepted_steps == 0);
    assert(counters.time_integration.embedded_rk_rejected_steps == 0);
#endif
}

void test_adaptive_cqmom_phase_space_evolution_records_active_count_work_when_enabled()
{
    const qmomkit::PhaseSpaceVelocity velocity = qmomkit::make_phase_space_velocity(
        [](double, const std::vector<double>& coordinate) { return std::vector<double>{0.05 + 0.01 * coordinate[0], -0.02 + 0.03 * coordinate[1]}; });
    const qmomkit::CqmomMomentSource zero_source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    const auto exercise_adaptive_storage = [&](const qmomkit::CqmomState& initialized_state)
    {
        qmomkit::CqmomPhaseSpaceEvolutionOptions options;
        // Advection keeps the counts of the state; only the reconstruction
        // after a source step derives and checks them.
        qmomkit::internal::performance::CounterSession advection_session;
        {
            qmomkit::internal::performance::CounterScope scope(advection_session);
            const qmomkit::CqmomPhaseSpaceEvolutionResult result = qmomkit::advance_cqmom_advection(initialized_state, 0.0, 0.1, velocity, options);
            assert(result.ok());
        }
        assert_active_count_counters(advection_session.snapshot(), 0, 0, 0);

        qmomkit::internal::performance::CounterSession moment_source_session;
        {
            qmomkit::internal::performance::CounterScope scope(moment_source_session);
            const qmomkit::CqmomPhaseSpaceEvolutionResult result =
                qmomkit::advance_cqmom_moment_source(initialized_state, 0.0, 0.1, zero_source, options);
            assert(result.ok());
        }
        assert_active_count_counters(moment_source_session.snapshot(), 1, 1, 1);

        for (const qmomkit::PhaseSpaceEvolutionScheme scheme :
             {qmomkit::PhaseSpaceEvolutionScheme::advsrc, qmomkit::PhaseSpaceEvolutionScheme::srcadv, qmomkit::PhaseSpaceEvolutionScheme::strang})
        {
            options.scheme = scheme;
            qmomkit::internal::performance::CounterSession scheme_session;
            {
                qmomkit::internal::performance::CounterScope scope(scheme_session);
                const qmomkit::CqmomPhaseSpaceEvolutionResult result =
                    qmomkit::advance_cqmom_phase_space(initialized_state, 0.0, 0.1, velocity, zero_source, options);
                assert(result.ok());
            }
            assert_active_count_counters(scheme_session.snapshot(), 1, 1, 1);
        }
    };

    qmomkit::internal::performance::CounterSession adaptive_initialization_session;
    std::optional<qmomkit::CqmomState> adaptive_state;
    {
        qmomkit::internal::performance::CounterScope scope(adaptive_initialization_session);
        adaptive_state.emplace(adaptive_ragged_state());
    }
    assert_active_count_counters(adaptive_initialization_session.snapshot(), 1, 0, 0);
    assert(adaptive_state.has_value());
    exercise_adaptive_storage(*adaptive_state);

    const qmomkit::PhaseSpaceHierarchy fixed_hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout fixed_layout = qmomkit::create_cqmom_moment_layout(fixed_hierarchy);
    const qmomkit::CqmomCase fixed_cqmom_case{
        qmomkit::extract_cqmom_moments(independent_product_moment_tensor(fixed_hierarchy), fixed_layout), {}, qmomkit::QmomOptions{false}};
    const qmomkit::CqmomState fixed_state = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(fixed_cqmom_case).initial_state();
    const auto& fixed_metadata = qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(fixed_state);
    assert(fixed_metadata != nullptr);
    qmomkit::internal::performance::CounterSession fixed_session;
    {
        qmomkit::internal::performance::CounterScope scope(fixed_session);
        qmomkit::CqmomPhaseSpaceEvolutionOptions options;
        const qmomkit::CqmomPhaseSpaceEvolutionResult advection = qmomkit::advance_cqmom_advection(fixed_state, 0.0, 0.1, velocity, options);
        const qmomkit::CqmomPhaseSpaceEvolutionResult moment_source =
            qmomkit::advance_cqmom_moment_source(fixed_state, 0.0, 0.1, zero_source, options);
        assert(advection.ok());
        assert(moment_source.ok());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(advection.state).get() == fixed_metadata.get());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(moment_source.state).get() == fixed_metadata.get());
    }
    assert_active_count_counters(fixed_session.snapshot(), 0, 0, 0);
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    // Only the reconstruction after the source step uses the prepared metadata;
    // advection reconstructs nothing.
    assert(fixed_session.snapshot().reconstruction.cqmom_prepared_metadata_uses == 1);
    assert(fixed_session.snapshot().reconstruction.cqmom_dynamic_metadata_builds == 0);
#endif
}

qmomkit::internal::DenseMatrix make_vandermonde_rhs(const std::vector<double>& nodes, const std::vector<double>& weights,
                                                    const qmomkit::internal::DenseMatrix& solution)
{
    const qmomkit::internal::DenseMatrix system = qmomkit::test::make_conditional_vandermonde_matrix(nodes, weights);
    qmomkit::internal::DenseMatrix rhs(system.rows(), solution.cols());
    for (std::size_t row = 0; row < system.rows(); ++row)
    {
        for (std::size_t col = 0; col < solution.cols(); ++col)
        {
            double value = 0.0;
            for (std::size_t k = 0; k < system.cols(); ++k)
            {
                value += system(row, k) * solution(k, col);
            }
            rhs(row, col) = value;
        }
    }
    return rhs;
}

void test_explicit_svd_vandermonde_records_only_svd_counter_when_enabled()
{
    const std::vector<double> nodes{-0.5, 0.25, 1.5};
    const std::vector<double> weights{0.75, -1.25, 0.5};
    qmomkit::internal::DenseMatrix solution(3, 2);
    solution(0, 0) = 1.0;
    solution(1, 0) = -0.5;
    solution(2, 0) = 2.0;
    solution(0, 1) = -3.0;
    solution(1, 1) = 0.25;
    solution(2, 1) = 1.5;

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::internal::VandermondeSolveOptions options{qmomkit::VandermondeSolver::svd, 1.0e-14};
        const qmomkit::internal::VandermondeSolveResult result = qmomkit::internal::solve_conditional_vandermonde_system(
            nodes, weights, make_vandermonde_rhs(nodes, weights, solution), options, "singular");
        assert(result.success);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.linear_algebra.vandermonde_solves == 1);
    assert(counters.linear_algebra.svd_solves == 1);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.dense_linear_solves == 0);
    assert(counters.linear_algebra.residual_checks == 0);
#else
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.dense_linear_solves == 0);
    assert(counters.linear_algebra.residual_checks == 0);
#endif
}

void test_explicit_svd_vandermonde_rank_deficiency_still_records_attempt_when_enabled()
{
    const std::vector<double> nodes{1.0, 1.0};
    const std::vector<double> weights{0.5, 0.5};
    const qmomkit::internal::DenseMatrix rhs(2, 1);

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::internal::VandermondeSolveOptions options{qmomkit::VandermondeSolver::svd, 1.0e-14};
        const qmomkit::internal::VandermondeSolveResult result =
            qmomkit::internal::solve_conditional_vandermonde_system(nodes, weights, rhs, options, "singular");
        assert(!result.success);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.linear_algebra.vandermonde_solves == 1);
    assert(counters.linear_algebra.svd_solves == 1);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.dense_linear_solves == 0);
    assert(counters.linear_algebra.residual_checks == 0);
#else
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.dense_linear_solves == 0);
    assert(counters.linear_algebra.residual_checks == 0);
#endif
}

void test_gcqmom_solve_records_one_pivoted_qr_solve_when_enabled()
{
    // The GCQMOM solve of a continued generalized branch counts as one pivoted
    // QR conditional solve, as the conditional Vandermonde solver counts its
    // own. The right-hand side holds the moments m_0 and m_1 of the points.
    const std::vector<double> abscissas{-0.5, 0.25, 0.75, 1.5};
    const std::vector<double> weights{0.125, 0.25, 0.375, 0.25};
    qmomkit::internal::DenseMatrix rhs(2, 1);
    rhs(0, 0) = 1.0;
    rhs(1, 0) = 0.65625;

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::internal::GcqmomSolveResult result =
            qmomkit::internal::solve_gcqmom_system({0.0, 1.0}, abscissas, weights, rhs, qmomkit::ConditionalMomentOptions{}, false);
        assert(result.success);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.linear_algebra.vandermonde_solves == 1);
    assert(counters.linear_algebra.pivoted_qr_solves == 1);
#else
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
#endif
    assert(counters.linear_algebra.bjorck_pereyra_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
    assert(counters.linear_algebra.dense_linear_solves == 0);
}

void test_continued_generalized_branch_records_one_pivoted_qr_solve_when_enabled()
{
    // A two-dimensional reconstruction whose generalized root holds the
    // continued GQMOM quadrature of its four distinct values solves for its
    // children once, with the GCQMOM solve, which counts as one pivoted QR
    // conditional solve. The branches of the last coordinate solve nothing.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0] = {qmomkit::QmomFamily::generalized, {6, qmomkit::GeneralizedContinuation::normal, 1.0}};
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families);
    const std::vector<double> x{-1.0, -1.0, -0.5, -0.5, 0.5, 0.5, 1.25, 1.25};
    const std::vector<double> y{0.5, 1.0, 0.25, 1.5, 0.75, 1.25, 1.0, 2.0};
    const std::vector<double> weights{0.1, 0.15, 0.1, 0.1, 0.15, 0.1, 0.15, 0.15};
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(extents[0] * extents[1], 0.0);
    for (std::size_t i = 0; i < extents[0]; ++i)
    {
        for (std::size_t j = 0; j < extents[1]; ++j)
        {
            for (std::size_t point = 0; point < x.size(); ++point)
            {
                values[(i * extents[1]) + j] += weights[point] * std::pow(x[point], static_cast<int>(i)) * std::pow(y[point], static_cast<int>(j));
            }
        }
    }
    const qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments(qmomkit::RawMomentTensor{extents, values}, qmomkit::create_cqmom_moment_layout(hierarchy))};

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
        assert(result.ok());
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.linear_algebra.vandermonde_solves == 1);
    assert(counters.linear_algebra.pivoted_qr_solves == 1);
#else
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
#endif
}

void test_qmom_workflow_records_coarse_reconstruction_events_when_enabled()
{
    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::QmomResult result = qmomkit::compute_qmom(qmomkit::MomentSet{1.0, 0.5, 0.5, 0.5}, 2);
        assert(result.ok());
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.qmom_reconstructions == 1);
    assert(counters.reconstruction.wheeler_calls == 1);
#else
    assert(counters.reconstruction.qmom_reconstructions == 0);
    assert(counters.reconstruction.wheeler_calls == 0);
#endif
}

void test_hyperbolic_quadrature_records_one_wheeler_call_when_enabled()
{
    // Interior moments give the J_3 rule; two weighted points put the moments on
    // the boundary, and the classical fallback must not record a second call.
    const std::vector<std::pair<qmomkit::MomentSet, std::size_t>> cases{{qmomkit::MomentSet{1.0, 0.0, 1.0, 0.25, 2.0}, 3},
                                                                        {qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, 1.0}, 2}};
    for (const auto& [moments, node_count] : cases)
    {
        qmomkit::internal::performance::CounterSession session;
        {
            qmomkit::internal::performance::CounterScope scope(session);
            const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, 2, {});
            assert(result.ok());
            assert(result.weights.size() == node_count);
        }

        const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
        assert(counters.reconstruction.wheeler_calls == 1);
#else
        assert(counters.reconstruction.wheeler_calls == 0);
#endif
    }
}

void test_three_node_hyqmom_records_one_wheeler_call_when_enabled()
{
    // Interior moments give the three-node rule, and two weighted points put the
    // moments on the boundary, where the classical fallback must not record a
    // second call.
    const std::vector<std::pair<qmomkit::MomentSet, std::size_t>> cases{{qmomkit::MomentSet{1.0, 0.0, 1.0, 0.25, 2.0}, 3},
                                                                        {qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, 1.0}, 2}};
    for (const auto& [moments, node_count] : cases)
    {
        qmomkit::internal::performance::CounterSession session;
        {
            qmomkit::internal::performance::CounterScope scope(session);
            const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(moments, {});
            assert(result.quadrature.ok());
            assert(result.quadrature.weights.size() == node_count);
        }

        const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
        assert(counters.reconstruction.wheeler_calls == 1);
#else
        assert(counters.reconstruction.wheeler_calls == 0);
#endif
    }
}

void test_chyqmom_block_records_two_wheeler_calls_when_enabled()
{
    // The reconstruction of two chyqmom coordinates inverts the moments of the
    // first coordinate and those of the second coordinate's marginal, one
    // Wheeler call each. The rules of the children are built from statistics,
    // which inverts no moments, and no conditional system is solved.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::chyqmom;
    families.coordinates[1].family = qmomkit::QmomFamily::chyqmom;
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families);
    const std::vector<double> u{-0.75, 0.5, 1.0, 2.25};
    const std::vector<double> v{-1.75, -1.0, -0.25, -3.0};
    const std::vector<double> weights{0.625, 0.125, 0.125, 0.125};
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(extents[0] * extents[1], 0.0);
    for (std::size_t i = 0; i < extents[0]; ++i)
    {
        for (std::size_t j = 0; j < extents[1]; ++j)
        {
            for (std::size_t point = 0; point < u.size(); ++point)
            {
                values[(i * extents[1]) + j] += weights[point] * std::pow(u[point], static_cast<int>(i)) * std::pow(v[point], static_cast<int>(j));
            }
        }
    }
    const qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments(qmomkit::RawMomentTensor{extents, values}, qmomkit::create_cqmom_moment_layout(hierarchy))};

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
        assert(result.ok());
        assert(result.quadrature.weights().size() == 9);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.cqmom_reconstructions == 1);
    assert(counters.reconstruction.wheeler_calls == 2);
#else
    assert(counters.reconstruction.cqmom_reconstructions == 0);
    assert(counters.reconstruction.wheeler_calls == 0);
#endif
    assert(counters.linear_algebra.vandermonde_solves == 0);
}

void test_chyqmom_pair_statistics_record_two_wheeler_calls_when_enabled()
{
    // The statistics of the first level of a 3D block invert the moments of
    // the marginals of the second and third coordinates, one Wheeler call each.
    // The conditional correlation inverts no moments. The rule of the first
    // coordinate is computed before the counters run.
    const std::vector<double> weights{0.625, 0.125, 0.125, 0.125};
    const std::vector<double> u{-0.75, 0.5, 1.0, 2.25};
    const std::vector<double> v{-1.75, -1.0, -0.25, -3.0};
    const std::vector<double> w{-2.75, -1.25, -3.0, -3.0};
    const auto moments = [&weights](const std::vector<double>& nodes)
    {
        std::vector<double> values(5);
        for (std::size_t order = 0; order < values.size(); ++order)
        {
            values[order] = raw_moment_1d(nodes, weights, order);
        }
        return qmomkit::MomentSet(values);
    };
    const auto cross_moment = [&weights](const std::vector<double>& first, const std::vector<double>& second)
    {
        double value = 0.0;
        for (std::size_t point = 0; point < weights.size(); ++point)
        {
            value += weights[point] * first[point] * second[point];
        }
        return value;
    };
    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments(u), {});
    assert(first_level.quadrature.ok());
    const qmomkit::MomentSet second_moments = moments(v);
    const qmomkit::MomentSet third_moments = moments(w);

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::internal::ChyqmomPairStatistics result = qmomkit::internal::compute_chyqmom_pair_statistics(
            first_level, second_moments, third_moments, cross_moment(u, v), cross_moment(u, w), cross_moment(v, w), {});
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.wheeler_calls == 2);
#else
    assert(counters.reconstruction.wheeler_calls == 0);
#endif
}

void test_chyqmom_three_coordinates_record_three_wheeler_calls_when_enabled()
{
    // The reconstruction of three chyqmom coordinates inverts the moments of
    // the first coordinate and those of the marginals of the second and third,
    // one Wheeler call each. The rules of the second and third coordinates are
    // built from statistics, which inverts no moments, and no conditional
    // system is solved.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(3)};
    for (qmomkit::CoordinateFamily& coordinate : families.coordinates)
    {
        coordinate.family = qmomkit::QmomFamily::chyqmom;
    }
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {0, 1, 2}, families);
    const std::vector<double> weights{0.625, 0.125, 0.125, 0.125};
    const std::vector<std::vector<double>> points{{-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.75, -1.25, -3.0, -3.0}};
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (std::size_t point = 0; point < weights.size(); ++point)
        {
            double contribution = weights[point];
            for (std::size_t dimension = 0; dimension < 3; ++dimension)
            {
                contribution *= std::pow(points[dimension][point], static_cast<int>(index[dimension]));
            }
            values[flat] += contribution;
        }
    }
    const qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments(qmomkit::RawMomentTensor{extents, values}, qmomkit::create_cqmom_moment_layout(hierarchy))};

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
        assert(result.ok());
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.cqmom_reconstructions == 1);
    assert(counters.reconstruction.wheeler_calls == 3);
#else
    assert(counters.reconstruction.cqmom_reconstructions == 0);
    assert(counters.reconstruction.wheeler_calls == 0);
#endif
    assert(counters.linear_algebra.vandermonde_solves == 0);
}

void test_chyqmom_under_a_classical_parent_records_its_wheeler_calls_when_enabled()
{
    // Under a classical parent of node count 2, a reconstruction inverts the
    // parent's moments, solves one conditional system for the moments of
    // CHyQMOM at the parent's two nodes, and at each of them inverts the
    // moments of the first chyqmom coordinate and those of the marginals of
    // the further ones: one Wheeler call for the parent and two or three for
    // each parent node.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(1 + chyqmom_count)};
        for (qmomkit::CoordinateFamily& coordinate : families.coordinates)
        {
            coordinate.family = qmomkit::QmomFamily::chyqmom;
        }
        families.coordinates[0].family = qmomkit::QmomFamily::classical;
        const std::vector<std::size_t> node_counts(1 + chyqmom_count, 2);
        std::vector<std::size_t> order(1 + chyqmom_count);
        for (std::size_t level = 0; level < order.size(); ++level)
        {
            order[level] = level;
        }
        const qmomkit::PhaseSpaceHierarchy hierarchy(node_counts, order, families);
        // Two clusters of four weighted points, at the parent values -1/2
        // and 1.
        const std::vector<double> weights{0.625, 0.125, 0.125, 0.125, 0.125, 0.5, 0.125, 0.25};
        const std::vector<std::vector<double>> points{{-0.5, -0.5, -0.5, -0.5, 1.0, 1.0, 1.0, 1.0},
                                                      {-0.75, 0.5, 1.0, 2.25, 0.75, -2.5, -1.5, 3.0},
                                                      {-1.75, -1.0, -0.25, -3.0, -0.75, 1.5, 2.75, -2.0},
                                                      {-2.75, -1.25, -3.0, -3.0, -2.5, -2.75, -3.0, -3.0}};
        const std::vector<std::size_t> extents = hierarchy.moment_extents();
        std::vector<double> values(qmomkit::product_extents(extents), 0.0);
        for (std::size_t flat = 0; flat < values.size(); ++flat)
        {
            const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
            for (std::size_t point = 0; point < weights.size(); ++point)
            {
                double contribution = weights[point];
                for (std::size_t dimension = 0; dimension < index.size(); ++dimension)
                {
                    contribution *= std::pow(points[dimension][point], static_cast<int>(index[dimension]));
                }
                values[flat] += contribution;
            }
        }
        const qmomkit::CqmomCase cqmom_case{
            qmomkit::extract_cqmom_moments(qmomkit::RawMomentTensor{extents, values}, qmomkit::create_cqmom_moment_layout(hierarchy))};

        qmomkit::internal::performance::CounterSession session;
        {
            qmomkit::internal::performance::CounterScope scope(session);
            const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
            assert(result.ok());
        }

        const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
        assert(counters.reconstruction.cqmom_reconstructions == 1);
        assert(counters.reconstruction.wheeler_calls == 1 + (2 * chyqmom_count));
        assert(counters.linear_algebra.vandermonde_solves == 1);
#else
        assert(counters.reconstruction.cqmom_reconstructions == 0);
        assert(counters.reconstruction.wheeler_calls == 0);
        assert(counters.linear_algebra.vandermonde_solves == 0);
#endif
    }
}

void test_hyqmom_characteristic_speeds_record_one_wheeler_call_when_enabled()
{
    // The speeds invert the stored moments once, whether they give the n + 1
    // nodes or a classical quadrature on the boundary, and return no
    // quadrature, so no QMOM reconstruction is recorded.
    for (const qmomkit::MomentSet& moments : {qmomkit::MomentSet{1.0, 0.0, 1.0, 0.25, 2.0}, qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, 1.0}})
    {
        const qmomkit::QmomState state = qmomkit::QmomCase{moments, 2, {}, {}, qmomkit::QmomFamily::hyperbolic}.initial_state();
        qmomkit::internal::performance::CounterSession session;
        {
            qmomkit::internal::performance::CounterScope scope(session);
            const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
            assert(result.ok());
        }

        const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
        assert(counters.reconstruction.qmom_reconstructions == 0);
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
        assert(counters.reconstruction.wheeler_calls == 1);
#else
        assert(counters.reconstruction.wheeler_calls == 0);
#endif
    }
}

void test_cqmom_source_update_reuses_stage_layout_when_enabled()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    std::vector<double> values(layout.required_indices.size(), 0.0);
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        values[i] = 1.0 + 0.1 * static_cast<double>(i);
    }
    const qmomkit::CqmomMomentData moments{layout, values};

    constexpr double lambda = -0.25;
    constexpr double time_step = 0.1;
    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::CqmomMomentSourceUpdateResult> result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        result.emplace(qmomkit::advance_cqmom_moments_with_source(moments, 0.0, time_step,
                                                                  [](double, const qmomkit::CqmomSourceContext& context)
                                                                  {
                                                                      std::vector<double> rate(context.size(), 0.0);
                                                                      for (std::size_t i = 0; i < rate.size(); ++i)
                                                                      {
                                                                          rate[i] = lambda * context.value(i);
                                                                      }
                                                                      return qmomkit::CqmomMomentRate{rate};
                                                                  }));
    }

    assert(result.has_value());
    assert(result->ok());
    const double z = lambda * time_step;
    const double factor = 1.0 + z + 0.5 * z * z + (z * z * z) / 6.0;
    for (std::size_t i = 0; i < values.size(); ++i)
    {
        assert(std::abs(result->moments.values[i] - values[i] * factor) < 1.0e-14);
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.moment_layout_builds == 1);
    assert(counters.time_integration.source_rk_stages == 3);
#else
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.time_integration.source_rk_stages == 0);
#endif
}

void test_cqmom_generalized_source_moments_reuse_one_quadrature_per_stage_when_enabled()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomCase cqmom_case{independent_product_moments(layout)};
    const qmomkit::CqmomState state = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case).initial_state();
    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::CqmomPhaseSpaceEvolutionResult> result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        result.emplace(qmomkit::advance_cqmom_moment_source(state, 0.0, 0.1,
                                                            [](double, const qmomkit::CqmomSourceContext& context)
                                                            {
                                                                // Dimension one is strictly positive in independent_product_moments.
                                                                const double first = context.generalized_moment({0.0, 1.0 / 3.0});
                                                                const double second = context.generalized_moment({0.0, 4.0 / 3.0});
                                                                const double repeated = context.generalized_moment({0.0, 1.0 / 3.0});
                                                                assert(std::isfinite(first));
                                                                assert(std::isfinite(second));
                                                                assert_near(first, repeated);
                                                                return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)};
                                                            }));
    }

    assert(result.has_value());
    assert(result->ok());
    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    // SSP-RK3 evaluates three source stages. Repeated generalized queries in
    // each context share one stage quadrature; one additional reconstruction
    // is the accepted post-source inversion.
    assert(counters.reconstruction.cqmom_reconstructions == 4);
    assert(counters.time_integration.source_rk_stages == 3);
#else
    assert(counters.reconstruction.cqmom_reconstructions == 0);
    assert(counters.time_integration.source_rk_stages == 0);
#endif
}

void test_trusted_cqmom_source_update_matches_general_path_and_skips_layout_validation()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    qmomkit::MomentSourceUpdateOptions options;
    options.ssp_rk3_options.estimate_error = true;

    std::vector<double> general_times;
    const qmomkit::CqmomMomentSource general_source = [&general_times](const double time, const qmomkit::CqmomSourceContext& context)
    {
        general_times.push_back(time);
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            rate[i] = -0.25 * context.value(i);
        }
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };

    qmomkit::internal::performance::CounterSession general_session;
    std::optional<qmomkit::CqmomMomentSourceUpdateResult> general_result;
    {
        qmomkit::internal::performance::CounterScope scope(general_session);
        general_result.emplace(qmomkit::advance_cqmom_moments_with_source(moments, 0.2, 0.1, general_source, options));
    }

    std::vector<double> trusted_times;
    const qmomkit::CqmomMomentSource trusted_source = [&trusted_times](const double time, const qmomkit::CqmomSourceContext& context)
    {
        trusted_times.push_back(time);
        std::vector<double> rate(context.size(), 0.0);
        for (std::size_t i = 0; i < rate.size(); ++i)
        {
            rate[i] = -0.25 * context.value(i);
        }
        return qmomkit::CqmomMomentRate{std::move(rate)};
    };

    // The callback never asks for the stage quadrature, so the context never
    // reads the prepared metadata, which is null here.
    const qmomkit::CqmomCase reconstruction_case{moments};
    qmomkit::internal::performance::CounterSession trusted_session;
    std::optional<qmomkit::CqmomMomentSourceUpdateResult> trusted_result;
    {
        qmomkit::internal::performance::CounterScope scope(trusted_session);
        trusted_result.emplace(qmomkit::internal::advance_trusted_cqmom_moments_with_source(moments, 0.2, 0.1, trusted_source, options,
                                                                                            reconstruction_case, {}, nullptr));
    }

    assert(general_result.has_value());
    assert(trusted_result.has_value());
    assert(general_result->ok());
    assert(trusted_result->ok());
    assert(general_result->status == trusted_result->status);
    assert(general_result->message == trusted_result->message);
    assert(general_result->diagnostics.ssp_rk3_status == trusted_result->diagnostics.ssp_rk3_status);
    assert(general_result->diagnostics.retries == trusted_result->diagnostics.retries);
    assert_near(general_result->diagnostics.time_step_used, trusted_result->diagnostics.time_step_used);
    assert(general_result->diagnostics.error_estimate.has_value());
    assert(trusted_result->diagnostics.error_estimate.has_value());
    assert_near(*general_result->diagnostics.error_estimate, *trusted_result->diagnostics.error_estimate);
    assert_vector_near(general_result->moments.values, trusted_result->moments.values);
    assert(general_result->moments.layout.required_indices == trusted_result->moments.layout.required_indices);
    assert_vector_near(general_times, trusted_times);
    assert(general_times.size() == 3);

    const qmomkit::internal::performance::PerformanceCounters general_counters = general_session.snapshot();
    const qmomkit::internal::performance::PerformanceCounters trusted_counters = trusted_session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(general_counters.reconstruction.moment_layout_builds == 1);
    assert(trusted_counters.reconstruction.moment_layout_builds == 0);
    assert(general_counters.time_integration.source_rk_stages == 3);
    assert(trusted_counters.time_integration.source_rk_stages == 3);
#else
    assert(general_counters.reconstruction.moment_layout_builds == 0);
    assert(trusted_counters.reconstruction.moment_layout_builds == 0);
    assert(general_counters.time_integration.source_rk_stages == 0);
    assert(trusted_counters.time_integration.source_rk_stages == 0);
#endif
}

void test_trusted_cqmom_source_update_matches_general_boundary_failures()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    const qmomkit::CqmomMomentSource zero_source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    // The callbacks never ask for the stage quadrature, so the context never
    // reads the prepared metadata, which is null here.
    const qmomkit::CqmomCase reconstruction_case{moments};

    const qmomkit::CqmomMomentBoundaryContribution throwing_boundary = [](double, const qmomkit::CqmomSourceContext&) -> qmomkit::CqmomMomentRate
    { throw std::runtime_error("boundary failure"); };
    const qmomkit::CqmomMomentSourceUpdateResult general =
        qmomkit::advance_cqmom_moments_with_source(moments, 0.0, 0.1, zero_source, throwing_boundary, {});
    const qmomkit::CqmomMomentSourceUpdateResult trusted = qmomkit::internal::advance_trusted_cqmom_moments_with_source(
        moments, 0.0, 0.1, zero_source, throwing_boundary, {}, reconstruction_case, {}, nullptr);

    assert(!general.ok());
    assert(!trusted.ok());
    assert(general.status == trusted.status);
    assert(general.message == trusted.message);
    assert_vector_near(general.moments.values, moments.values);
    assert_vector_near(trusted.moments.values, moments.values);

    const qmomkit::CqmomMomentSource wrong_size_source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size() + 1, 0.0)}; };
    const qmomkit::CqmomMomentSourceUpdateResult general_wrong_size =
        qmomkit::advance_cqmom_moments_with_source(moments, 0.0, 0.1, wrong_size_source, {});
    const qmomkit::CqmomMomentSourceUpdateResult trusted_wrong_size =
        qmomkit::internal::advance_trusted_cqmom_moments_with_source(moments, 0.0, 0.1, wrong_size_source, {}, reconstruction_case, {}, nullptr);
    assert(!general_wrong_size.ok());
    assert(!trusted_wrong_size.ok());
    assert(general_wrong_size.status == trusted_wrong_size.status);
    assert(general_wrong_size.message == trusted_wrong_size.message);
    assert_vector_near(general_wrong_size.moments.values, moments.values);
    assert_vector_near(trusted_wrong_size.moments.values, moments.values);
}

void test_state_phase_space_evolution_source_update_skips_redundant_layout_validation_when_enabled()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    const qmomkit::CqmomCase cqmom_case{moments};
    const qmomkit::CqmomState state = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case).initial_state();
    const qmomkit::CqmomMomentSource source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::CqmomPhaseSpaceEvolutionResult> result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        result.emplace(qmomkit::advance_cqmom_moment_source(state, 0.0, 0.1, source));
    }

    assert(result.has_value());
    assert(result->ok());
    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 1);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(counters.time_integration.source_rk_stages == 3);
    assert(counters.phase_space_evolution.post_source_inversions == 1);
#else
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(counters.time_integration.source_rk_stages == 0);
#endif
}

void test_ssp_node_advection_does_not_record_source_rk_stages_when_enabled()
{
    qmomkit::Quadrature1D quadrature;
    quadrature.abscissas = {1.0, 2.0};
    quadrature.weights = {0.4, 0.6};

    qmomkit::NodeAdvectionOptions options;
    options.scheme = qmomkit::NodeAdvectionScheme::ssp_rk3;

    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::QmomNodeAdvectionResult> result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        result.emplace(qmomkit::advance_nodes(
            quadrature, 0.0, 0.1,
            qmomkit::make_phase_space_velocity([](double, const std::vector<double>& xi) { return std::vector<double>{0.25 * xi[0]}; }), options));
    }

    assert(result.has_value());
    assert(result->ok());
    assert(result->diagnostics.scheme == qmomkit::NodeAdvectionScheme::ssp_rk3);

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.time_integration.node_rhs_evaluations == 6);
    assert(counters.time_integration.source_rk_stages == 0);
    assert(counters.time_integration.source_rk_retries == 0);
    assert(counters.time_integration.embedded_rk_accepted_steps == 0);
    assert(counters.time_integration.embedded_rk_rejected_steps == 0);
#else
    assert(counters.time_integration.node_rhs_evaluations == 0);
    assert(counters.time_integration.source_rk_stages == 0);
    assert(counters.time_integration.source_rk_retries == 0);
    assert(counters.time_integration.embedded_rk_accepted_steps == 0);
    assert(counters.time_integration.embedded_rk_rejected_steps == 0);
#endif
}

void test_public_cqmom_case_reconstruction_reuses_validated_global_layout_when_enabled()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    const qmomkit::CqmomCase cqmom_case{moments, {}, qmomkit::QmomOptions{false}};

    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::CqmomResult> result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        result.emplace(qmomkit::compute_cqmom(cqmom_case));
    }

    assert(result.has_value());
    assert(result->ok());
    assert(result->quadrature.total_nodes() == 4);
    assert_near(result->quadrature.weight({0, 0}), 0.28);
    assert_near(result->quadrature.weight({0, 1}), 0.12);
    assert_near(result->quadrature.weight({1, 0}), 0.42);
    assert_near(result->quadrature.weight({1, 1}), 0.18);
    assert_near(result->quadrature.abscissa(0, {0, 0}), -0.5);
    assert_near(result->quadrature.abscissa(0, {1, 1}), 1.0);
    assert_near(result->quadrature.abscissa(1, {0, 0}), 0.25);
    assert_near(result->quadrature.abscissa(1, {1, 1}), 1.5);

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.moment_layout_builds == 3);
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 1);
#else
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
#endif
}

// The expected counts are only checked when instrumentation is compiled in.
void assert_trusted_case_reconstruction_uses_prepared_metadata(const std::vector<std::size_t>& node_counts,
                                                               [[maybe_unused]] const std::size_t expected_wheeler_calls,
                                                               [[maybe_unused]] const std::size_t expected_vandermonde_solves)
{
    const qmomkit::PhaseSpaceHierarchy hierarchy(node_counts);
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    const qmomkit::CqmomCase cqmom_case{moments};
    const qmomkit::CqmomResult public_result = qmomkit::compute_cqmom(cqmom_case);
    assert(public_result.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
    qmomkit::internal::performance::CounterSession session;
    std::optional<qmomkit::CqmomResult> trusted_result;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        trusted_result.emplace(qmomkit::compute_cqmom(cqmom_prepared_case));
    }

    assert(trusted_result.has_value());
    assert(trusted_result->ok());
    assert_same_cqmom_result(*trusted_result, public_result);

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 1);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(counters.reconstruction.wheeler_calls == expected_wheeler_calls);
    assert(counters.linear_algebra.vandermonde_solves == expected_vandermonde_solves);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
#else
    assert(counters.reconstruction.moment_layout_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(counters.reconstruction.wheeler_calls == 0);
    assert(counters.linear_algebra.vandermonde_solves == 0);
    assert(counters.linear_algebra.pivoted_qr_solves == 0);
    assert(counters.linear_algebra.svd_solves == 0);
#endif
}

void test_trusted_cqmom_prepared_case_reconstruction_skips_global_layout_validation_when_enabled()
{
    assert_trusted_case_reconstruction_uses_prepared_metadata({2, 2}, 3, 1);
    assert_trusted_case_reconstruction_uses_prepared_metadata({2, 2, 2}, 7, 3);
}

// Both fixed and adaptive cases reconstruct from prepared metadata. The branch
// layout a case prepares differs between the two - an adaptive tree carries a
// child case for every parent node count Wheeler could realize - so the cached
// plan is keyed on adaptive_branch_counts and is reused only by a matching
// request. Neither kind falls back to building metadata per reconstruction.
void test_fixed_and_adaptive_cqmom_metadata_counters()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    const qmomkit::CqmomCase fixed_cqmom_case{moments, {}, qmomkit::QmomOptions{false}};

    qmomkit::internal::performance::CounterSession fixed_session;
    {
        qmomkit::internal::performance::CounterScope scope(fixed_session);
        const qmomkit::CqmomPreparedCase fixed_cqmom_prepared_case =
            qmomkit::internal::CqmomConstructionAccess::create_prepared_case(fixed_cqmom_case);
        assert(qmomkit::compute_cqmom(fixed_cqmom_prepared_case).ok());
        assert(qmomkit::compute_cqmom(fixed_cqmom_prepared_case).ok());
    }

    const qmomkit::CqmomCase adaptive_cqmom_case{moments, {}, {true, 1.0e-10, 1.0e-12, 1.0e-12}};
    qmomkit::internal::performance::CounterSession adaptive_session;
    {
        qmomkit::internal::performance::CounterScope scope(adaptive_session);
        const qmomkit::CqmomPreparedCase adaptive_cqmom_prepared_case =
            qmomkit::internal::CqmomConstructionAccess::create_prepared_case(adaptive_cqmom_case);
        assert(qmomkit::compute_cqmom(adaptive_cqmom_prepared_case).ok());
    }

    const qmomkit::internal::performance::PerformanceCounters fixed_counters = fixed_session.snapshot();
    const qmomkit::internal::performance::PerformanceCounters adaptive_counters = adaptive_session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(fixed_counters.reconstruction.cqmom_prepared_metadata_builds == 1);
    assert(fixed_counters.reconstruction.cqmom_prepared_metadata_uses == 2);
    assert(fixed_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(adaptive_counters.reconstruction.cqmom_prepared_metadata_builds == 1);
    assert(adaptive_counters.reconstruction.cqmom_prepared_metadata_uses == 1);
    assert(adaptive_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
#else
    assert(fixed_counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(fixed_counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(fixed_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(adaptive_counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(adaptive_counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(adaptive_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
#endif
}

void test_every_fixed_state_factory_prepares_and_reconstructs_without_dynamic_metadata()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomCase cqmom_case{independent_product_moments(layout), {}, qmomkit::QmomOptions{false}};
    const qmomkit::CqmomState initial_state = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case).initial_state();
    const qmomkit::CqmomQuadrature initial_quadrature = initial_state.quadrature();
    const qmomkit::CqmomMomentSource zero_source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    qmomkit::internal::performance::CounterSession session;
    {
        qmomkit::internal::performance::CounterScope scope(session);
        // Each factory builds the metadata of a new lineage once; the prepared
        // case's candidate shares that of its case.
        const qmomkit::CqmomPreparedCase prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
        std::vector<qmomkit::CqmomState> states;
        states.reserve(4);
        states.push_back(cqmom_case.initial_state());
        states.push_back(prepared_case.initial_state());
        states.push_back(*prepared_case.state_candidate(cqmom_case.moments).state);
        states.push_back(qmomkit::internal::CqmomConstructionAccess::create_state(cqmom_case, {}, qmomkit::CqmomQuadrature{initial_quadrature}));

        for (const qmomkit::CqmomState& state : states)
        {
            assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(state) != nullptr);
            const qmomkit::CqmomPhaseSpaceEvolutionResult result = qmomkit::advance_cqmom_moment_source(state, 0.0, 0.1, zero_source);
            assert(result.ok());
            assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(result.state).get() ==
                   qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(state).get());
        }
    }

    const qmomkit::internal::performance::PerformanceCounters counters = session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    // Three new lineages build metadata: CqmomCase::initial_state(), the
    // prepared case and create_state(...). Three reconstructions create states
    // and four follow their source steps.
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 3);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 7);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
#else
    assert(counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
#endif
}

// CqmomCase::initial_state() builds the branch structure on every call, while
// a CqmomPreparedCase builds it once and hands it on to every case derived from
// it with config::with_initial_moments(...), and so to the states of those
// cases. Either way a state steps on the structure it was given and never
// builds another, so the two routes do the same reconstruction work.
void test_cqmom_initial_state_builds_branch_structure_once_per_call_or_prepared_case()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moments = independent_product_moments(layout);
    // Doubling every moment doubles every weight, so these moments stay
    // realizable but describe a different state.
    std::vector<double> doubled_values = moments.values;
    for (double& value : doubled_values)
    {
        value *= 2.0;
    }
    const qmomkit::CqmomMomentData doubled_moments{layout, doubled_values};
    const qmomkit::CqmomCase cqmom_case{moments};
    const qmomkit::CqmomCase doubled_cqmom_case{doubled_moments};
    const qmomkit::CqmomMomentSource zero_source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    qmomkit::internal::performance::CounterSession case_session;
    {
        qmomkit::internal::performance::CounterScope scope(case_session);
        const qmomkit::CqmomState first = cqmom_case.initial_state();
        const qmomkit::CqmomState second = doubled_cqmom_case.initial_state();
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(first).get() !=
               qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(second).get());
        const qmomkit::CqmomPhaseSpaceEvolutionResult advanced = qmomkit::advance_cqmom_moment_source(first, 0.0, 0.1, zero_source);
        assert(advanced.ok());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(advanced.state).get() ==
               qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(first).get());
    }

    qmomkit::internal::performance::CounterSession prepared_session;
    {
        qmomkit::internal::performance::CounterScope scope(prepared_session);
        const qmomkit::CqmomPreparedCase cqmom_prepared_case(cqmom_case);
        const auto doubled_cqmom_prepared_case_result = qmomkit::config::with_initial_moments(cqmom_prepared_case, doubled_moments);
        assert(doubled_cqmom_prepared_case_result.ok());
        const qmomkit::CqmomState first = cqmom_prepared_case.initial_state();
        const qmomkit::CqmomState second = doubled_cqmom_prepared_case_result.value().initial_state();
        assert(second.moment_values() != first.moment_values());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(first).get() ==
               qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(cqmom_prepared_case).get());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(second).get() ==
               qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(cqmom_prepared_case).get());
        const qmomkit::CqmomPhaseSpaceEvolutionResult advanced = qmomkit::advance_cqmom_moment_source(first, 0.0, 0.1, zero_source);
        assert(advanced.ok());
        assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(advanced.state).get() ==
               qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(first).get());
    }

    const qmomkit::internal::performance::PerformanceCounters case_counters = case_session.snapshot();
    const qmomkit::internal::performance::PerformanceCounters prepared_counters = prepared_session.snapshot();
#if defined(QMOMKIT_ENABLE_PERFORMANCE_INSTRUMENTATION)
    assert(case_counters.reconstruction.cqmom_prepared_metadata_builds == 2);
    assert(prepared_counters.reconstruction.cqmom_prepared_metadata_builds == 1);
    assert(case_counters.reconstruction.cqmom_prepared_metadata_uses > 0);
    assert(case_counters.reconstruction.cqmom_prepared_metadata_uses == prepared_counters.reconstruction.cqmom_prepared_metadata_uses);
#else
    assert(case_counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(prepared_counters.reconstruction.cqmom_prepared_metadata_builds == 0);
    assert(case_counters.reconstruction.cqmom_prepared_metadata_uses == 0);
    assert(prepared_counters.reconstruction.cqmom_prepared_metadata_uses == 0);
#endif
    assert(case_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
    assert(prepared_counters.reconstruction.cqmom_dynamic_metadata_builds == 0);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"instrumentation_mode_matches_build_option", test_instrumentation_mode_matches_build_option},
            {"counter_scope_records_direct_events_when_enabled", test_counter_scope_records_direct_events_when_enabled},
            {"adaptive_cqmom_phase_space_evolution_records_active_count_work_when_enabled",
             test_adaptive_cqmom_phase_space_evolution_records_active_count_work_when_enabled},
            {"explicit_svd_vandermonde_records_only_svd_counter_when_enabled", test_explicit_svd_vandermonde_records_only_svd_counter_when_enabled},
            {"explicit_svd_vandermonde_rank_deficiency_still_records_attempt_when_enabled",
             test_explicit_svd_vandermonde_rank_deficiency_still_records_attempt_when_enabled},
            {"gcqmom_solve_records_one_pivoted_qr_solve_when_enabled", test_gcqmom_solve_records_one_pivoted_qr_solve_when_enabled},
            {"continued_generalized_branch_records_one_pivoted_qr_solve_when_enabled",
             test_continued_generalized_branch_records_one_pivoted_qr_solve_when_enabled},
            {"qmom_workflow_records_coarse_reconstruction_events_when_enabled", test_qmom_workflow_records_coarse_reconstruction_events_when_enabled},
            {"hyperbolic_quadrature_records_one_wheeler_call_when_enabled", test_hyperbolic_quadrature_records_one_wheeler_call_when_enabled},
            {"three_node_hyqmom_records_one_wheeler_call_when_enabled", test_three_node_hyqmom_records_one_wheeler_call_when_enabled},
            {"chyqmom_block_records_two_wheeler_calls_when_enabled", test_chyqmom_block_records_two_wheeler_calls_when_enabled},
            {"chyqmom_pair_statistics_record_two_wheeler_calls_when_enabled", test_chyqmom_pair_statistics_record_two_wheeler_calls_when_enabled},
            {"chyqmom_three_coordinates_record_three_wheeler_calls_when_enabled",
             test_chyqmom_three_coordinates_record_three_wheeler_calls_when_enabled},
            {"chyqmom_under_a_classical_parent_records_its_wheeler_calls_when_enabled",
             test_chyqmom_under_a_classical_parent_records_its_wheeler_calls_when_enabled},
            {"hyqmom_characteristic_speeds_record_one_wheeler_call_when_enabled",
             test_hyqmom_characteristic_speeds_record_one_wheeler_call_when_enabled},
            {"cqmom_source_update_reuses_stage_layout_when_enabled", test_cqmom_source_update_reuses_stage_layout_when_enabled},
            {"cqmom_generalized_source_moments_reuse_one_quadrature_per_stage_when_enabled",
             test_cqmom_generalized_source_moments_reuse_one_quadrature_per_stage_when_enabled},
            {"trusted_cqmom_source_update_matches_general_path_and_skips_layout_validation",
             test_trusted_cqmom_source_update_matches_general_path_and_skips_layout_validation},
            {"trusted_cqmom_source_update_matches_general_boundary_failures", test_trusted_cqmom_source_update_matches_general_boundary_failures},
            {"state_phase_space_evolution_source_update_skips_redundant_layout_validation_when_enabled",
             test_state_phase_space_evolution_source_update_skips_redundant_layout_validation_when_enabled},
            {"ssp_node_advection_does_not_record_source_rk_stages_when_enabled",
             test_ssp_node_advection_does_not_record_source_rk_stages_when_enabled},
            {"public_cqmom_case_reconstruction_reuses_validated_global_layout_when_enabled",
             test_public_cqmom_case_reconstruction_reuses_validated_global_layout_when_enabled},
            {"trusted_cqmom_prepared_case_reconstruction_skips_global_layout_validation_when_enabled",
             test_trusted_cqmom_prepared_case_reconstruction_skips_global_layout_validation_when_enabled},
            {"fixed_and_adaptive_cqmom_metadata_counters", test_fixed_and_adaptive_cqmom_metadata_counters},
            {"every_fixed_state_factory_prepares_and_reconstructs_without_dynamic_metadata",
             test_every_fixed_state_factory_prepares_and_reconstructs_without_dynamic_metadata},
            {"cqmom_initial_state_builds_branch_structure_once_per_call_or_prepared_case",
             test_cqmom_initial_state_builds_branch_structure_once_per_call_or_prepared_case},
        });
}
