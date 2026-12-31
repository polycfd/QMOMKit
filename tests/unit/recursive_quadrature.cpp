#include "internal/recursive_quadrature.hpp"

#include "internal/bounded_quadrature.hpp"
#include "internal/coordinate_scales.hpp"
#include "internal/cqmom_validation.hpp"
#include "qmomkit/qmomkit.hpp"
#include "ragged_quadrature_topology.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

// These tests construct a full tensor of raw moments; reconstruction takes only
// the moments the hierarchy requires. The request is fixed unless the Wheeler
// options ask for adaptive reconstruction.
qmomkit::internal::RecursiveQuadratureMomentDataRequest
moment_data_request(const qmomkit::PhaseSpaceHierarchy& hierarchy, const qmomkit::RawMomentTensor& moment_tensor,
                    const qmomkit::ConditionalMomentOptions& conditional_options = {},
                    const qmomkit::WheelerOptions& wheeler_options = qmomkit::WheelerOptions{false},
                    const qmomkit::CqmomDiagnosticLevel diagnostic_level = qmomkit::CqmomDiagnosticLevel::none,
                    const qmomkit::VandermondeSolver solver = qmomkit::VandermondeSolver::automatic,
                    const qmomkit::CqmomAbscissaBounds& coordinate_support = {})
{
    return {hierarchy,
            qmomkit::extract_cqmom_moments(moment_tensor, qmomkit::create_cqmom_moment_layout(hierarchy)),
            conditional_options,
            wheeler_options,
            diagnostic_level,
            solver,
            {},
            false,
            coordinate_support};
}

void assert_vector_equal(const std::vector<std::size_t>& actual, const std::vector<std::size_t>& expected)
{
    assert(actual == expected);
}

void assert_vector_near(const std::vector<double>& actual, const std::vector<double>& expected)
{
    assert(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        assert(actual[i] == expected[i]);
    }
}

void assert_near(const double actual, const double expected, const double tolerance)
{
    assert(std::abs(actual - expected) <= tolerance);
}

std::vector<double> raw_moments_from_quadrature(const qmomkit::internal::RecursiveQuadrature& quadrature, const std::vector<std::size_t>& extents)
{
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    const qmomkit::PhaseSpaceHierarchy& hierarchy = quadrature.hierarchy();
    for (std::size_t flat_moment = 0; flat_moment < moments.size(); ++flat_moment)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_moment, extents);
        double value = 0.0;
        for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
        {
            double contribution = quadrature.weight(node_index);
            for (std::size_t dimension = 0; dimension < hierarchy.number_of_dimensions(); ++dimension)
            {
                contribution *= std::pow(quadrature.abscissa(dimension, node_index), static_cast<int>(moment_index[dimension]));
            }
            value += contribution;
        }
        moments[flat_moment] = value;
    }
    return moments;
}

std::vector<double> raw_moments_from_terminal_quadrature(const std::vector<std::vector<double>>& abscissas, const std::vector<double>& weights,
                                                         const std::vector<std::size_t>& extents)
{
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat_moment = 0; flat_moment < moments.size(); ++flat_moment)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_moment, extents);
        double value = 0.0;
        for (std::size_t node = 0; node < weights.size(); ++node)
        {
            double contribution = weights[node];
            for (std::size_t dimension = 0; dimension < abscissas.size(); ++dimension)
            {
                contribution *= std::pow(abscissas[dimension][node], static_cast<int>(moment_index[dimension]));
            }
            value += contribution;
        }
        moments[flat_moment] = value;
    }
    return moments;
}

std::vector<double> indexed_values(const std::vector<std::size_t>& extents)
{
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        values[flat] = 100.0 + static_cast<double>(flat);
    }
    return values;
}

struct BranchMomentSliceFixture
{
    std::shared_ptr<const qmomkit::internal::BranchMomentLayout> layout;
    qmomkit::internal::BranchMomentSlice slice;
};

BranchMomentSliceFixture make_branch_slice_from_tensor(const qmomkit::PhaseSpaceHierarchy& hierarchy, const qmomkit::RawMomentTensor& moment_tensor)
{
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::vector<std::size_t> moment_extents = hierarchy.moment_extents();
    std::vector<std::size_t> ordered_extents;
    std::vector<std::size_t> ordered_maximum_node_counts;
    ordered_extents.reserve(hierarchy.number_of_dimensions());
    ordered_maximum_node_counts.reserve(hierarchy.number_of_dimensions());
    for (const std::size_t dimension : hierarchy.conditioning_order())
    {
        ordered_extents.push_back(moment_extents[dimension]);
        ordered_maximum_node_counts.push_back(hierarchy.maximum_node_counts()[dimension]);
    }

    std::vector<qmomkit::MultiIndex> ordered_indices;
    std::vector<double> values;
    ordered_indices.reserve(layout.required_indices.size());
    values.reserve(layout.required_indices.size());
    for (const qmomkit::MultiIndexView phase_space_index : layout.required_indices)
    {
        qmomkit::MultiIndex ordered_index(hierarchy.number_of_dimensions(), 0);
        for (std::size_t axis = 0; axis < hierarchy.number_of_dimensions(); ++axis)
        {
            ordered_index[axis] = phase_space_index[hierarchy.conditioning_order()[axis]];
        }
        ordered_indices.push_back(std::move(ordered_index));
        values.push_back(moment_tensor.values[qmomkit::flatten_multi_index(phase_space_index, moment_tensor.extents)]);
    }

    std::shared_ptr<const qmomkit::internal::BranchMomentLayout> branch_layout =
        qmomkit::internal::create_branch_moment_layout(std::move(ordered_extents), std::move(ordered_indices), true, ordered_maximum_node_counts);
    return {branch_layout, {branch_layout.get(), std::move(values)}};
}

void assert_matrix_value(const qmomkit::internal::DenseMatrix& matrix, const std::size_t row, const std::size_t col, const double expected)
{
    assert(matrix(row, col) == expected);
}

void assert_raw_moments_reconstructed(const qmomkit::internal::RecursiveQuadratureResult& result, const std::vector<double>& expected_moments,
                                      const std::vector<std::size_t>& extents, const double tolerance)
{
    assert(result.ok());
    const std::vector<double> reconstructed = raw_moments_from_quadrature(result.quadrature, extents);
    assert(reconstructed.size() == expected_moments.size());
    for (std::size_t i = 0; i < expected_moments.size(); ++i)
    {
        assert_near(reconstructed[i], expected_moments[i], tolerance);
    }
}

void assert_quadrature_matches(const qmomkit::internal::RecursiveQuadrature& actual, const qmomkit::internal::RecursiveQuadrature& expected,
                               const double tolerance)
{
    assert(actual.hierarchy().node_counts() == expected.hierarchy().node_counts());
    assert(actual.hierarchy().conditioning_order() == expected.hierarchy().conditioning_order());
    for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(expected.hierarchy()))
    {
        assert_near(actual.weight(node_index), expected.weight(node_index), tolerance);
        for (std::size_t dimension = 0; dimension < expected.number_of_dimensions(); ++dimension)
        {
            assert_near(actual.abscissa(dimension, node_index), expected.abscissa(dimension, node_index), tolerance);
        }
    }
}

void assert_terminal_quadrature_matches(const qmomkit::internal::RecursiveQuadrature& actual, const qmomkit::internal::RecursiveQuadrature& expected,
                                        const double tolerance)
{
    assert(actual.hierarchy().node_counts() == expected.hierarchy().node_counts());
    assert(actual.hierarchy().conditioning_order() == expected.hierarchy().conditioning_order());
    assert(actual.weights().size() == expected.weights().size());
    assert(actual.abscissas().size() == expected.abscissas().size());
    assert(actual.terminal_paths() == expected.terminal_paths());
    for (std::size_t node = 0; node < expected.weights().size(); ++node)
    {
        assert_near(actual.weights()[node], expected.weights()[node], tolerance);
    }
    for (std::size_t dimension = 0; dimension < expected.abscissas().size(); ++dimension)
    {
        assert(actual.abscissas()[dimension].size() == expected.abscissas()[dimension].size());
        for (std::size_t node = 0; node < expected.abscissas()[dimension].size(); ++node)
        {
            assert_near(actual.abscissas()[dimension][node], expected.abscissas()[dimension][node], tolerance);
        }
    }
}

void assert_recursive_results_equivalent(const qmomkit::internal::RecursiveQuadratureResult& actual,
                                         const qmomkit::internal::RecursiveQuadratureResult& expected, const double tolerance)
{
    assert(actual.status == expected.status);
    assert(actual.ok() == expected.ok());
    assert(actual.failed_path == expected.failed_path);
    assert(actual.failed_conditioning_level == expected.failed_conditioning_level);
    assert(actual.diagnostics.size() == expected.diagnostics.size());
    for (std::size_t i = 0; i < expected.diagnostics.size(); ++i)
    {
        assert(actual.diagnostics[i].conditioning_level == expected.diagnostics[i].conditioning_level);
        assert(actual.diagnostics[i].path == expected.diagnostics[i].path);
        assert(actual.diagnostics[i].phase_space_dimension == expected.diagnostics[i].phase_space_dimension);
        assert(actual.diagnostics[i].requested_node_count == expected.diagnostics[i].requested_node_count);
        assert(actual.diagnostics[i].actual_node_count == expected.diagnostics[i].actual_node_count);
        assert(actual.diagnostics[i].wheeler_status == expected.diagnostics[i].wheeler_status);
        assert(actual.diagnostics[i].conditional_moment_status == expected.diagnostics[i].conditional_moment_status);
    }

    if (actual.ok())
    {
        if (expected.quadrature.has_rectangular_storage())
        {
            assert_quadrature_matches(actual.quadrature, expected.quadrature, tolerance);
        }
        else
        {
            assert_terminal_quadrature_matches(actual.quadrature, expected.quadrature, tolerance);
        }
    }
}

void assert_recursive_numerics_equivalent(const qmomkit::internal::RecursiveQuadratureResult& actual,
                                          const qmomkit::internal::RecursiveQuadratureResult& expected, const double tolerance)
{
    assert(actual.status == expected.status);
    assert(actual.ok() == expected.ok());
    assert(actual.failed_path == expected.failed_path);
    assert(actual.failed_conditioning_level == expected.failed_conditioning_level);

    if (actual.ok())
    {
        if (expected.quadrature.has_rectangular_storage())
        {
            assert_quadrature_matches(actual.quadrature, expected.quadrature, tolerance);
        }
        else
        {
            assert_terminal_quadrature_matches(actual.quadrature, expected.quadrature, tolerance);
        }
    }
}

std::vector<qmomkit::CqmomDiagnosticLevel> diagnostic_levels()
{
    return {qmomkit::CqmomDiagnosticLevel::none, qmomkit::CqmomDiagnosticLevel::basic, qmomkit::CqmomDiagnosticLevel::detailed};
}

qmomkit::CqmomAbscissaBounds bounded_support_for_dimension(const std::size_t dimensions, const std::size_t dimension,
                                                           const qmomkit::AbscissaBounds interval)
{
    qmomkit::CqmomAbscissaBounds support(dimensions);
    support.at(dimension) = interval;
    return support;
}

void assert_cqmom_results_numerically_equivalent(const qmomkit::CqmomResult& actual, const qmomkit::CqmomResult& expected, const double tolerance)
{
    assert(actual.status == expected.status);
    assert(actual.ok() == expected.ok());
    assert(actual.failed_phase_space_dimension == expected.failed_phase_space_dimension);
    if (!actual.ok())
    {
        return;
    }

    assert(actual.quadrature.hierarchy().node_counts() == expected.quadrature.hierarchy().node_counts());
    assert(actual.quadrature.hierarchy().conditioning_order() == expected.quadrature.hierarchy().conditioning_order());
    assert(actual.quadrature.adaptive_branch_counts_enabled() == expected.quadrature.adaptive_branch_counts_enabled());
    assert(actual.quadrature.has_rectangular_storage() == expected.quadrature.has_rectangular_storage());
    assert(actual.quadrature.terminal_paths() == expected.quadrature.terminal_paths());
    assert(actual.quadrature.weights().size() == expected.quadrature.weights().size());
    assert(actual.quadrature.abscissas().size() == expected.quadrature.abscissas().size());
    for (std::size_t node = 0; node < expected.quadrature.weights().size(); ++node)
    {
        assert_near(actual.quadrature.weights()[node], expected.quadrature.weights()[node], tolerance);
    }
    for (std::size_t dimension = 0; dimension < expected.quadrature.abscissas().size(); ++dimension)
    {
        assert(actual.quadrature.abscissas()[dimension].size() == expected.quadrature.abscissas()[dimension].size());
        for (std::size_t node = 0; node < expected.quadrature.abscissas()[dimension].size(); ++node)
        {
            assert_near(actual.quadrature.abscissas()[dimension][node], expected.quadrature.abscissas()[dimension][node], tolerance);
        }
    }
}

void assert_terminal_coordinate_inside_interval(const qmomkit::internal::RecursiveQuadratureResult& result, const std::size_t dimension,
                                                const qmomkit::AbscissaBounds interval, const double tolerance)
{
    assert(result.ok());
    assert(dimension < result.quadrature.abscissas().size());
    for (const double node : result.quadrature.abscissas()[dimension])
    {
        assert(node >= interval.lower - tolerance);
        assert(node <= interval.upper + tolerance);
    }
}

void assert_terminal_weights_positive(const qmomkit::internal::RecursiveQuadratureResult& result)
{
    assert(result.ok());
    for (const double weight : result.quadrature.weights())
    {
        assert(weight > 0.0);
    }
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

template <typename Function> void assert_throws_invalid_argument_with_message(Function function, const std::string& expected_message)
{
    bool threw = false;
    try
    {
        function();
    }
    catch (const std::invalid_argument& error)
    {
        threw = true;
        assert(std::string(error.what()) == expected_message);
    }
    assert(threw);
}

void test_flat_multi_index_round_trip()
{
    const std::vector<std::size_t> extents{2, 3, 4};
    const std::size_t total = qmomkit::product_extents(extents);

    assert(total == 24);
    for (std::size_t flat_index = 0; flat_index < total; ++flat_index)
    {
        const qmomkit::MultiIndex multi_index = qmomkit::unflatten_multi_index(flat_index, extents);
        assert(qmomkit::flatten_multi_index(multi_index, extents) == flat_index);
    }

    assert_vector_equal(qmomkit::unflatten_multi_index(0, extents), {0, 0, 0});
    assert_vector_equal(qmomkit::unflatten_multi_index(1, extents), {0, 0, 1});
    assert_vector_equal(qmomkit::unflatten_multi_index(4, extents), {0, 1, 0});
    assert_vector_equal(qmomkit::unflatten_multi_index(23, extents), {1, 2, 3});
    assert(qmomkit::flatten_multi_index({1, 2, 3}, extents) == 23);
}

void test_enumerate_multi_indices_row_major()
{
    const std::vector<qmomkit::MultiIndex> indices = qmomkit::enumerate_multi_indices({2, 3});

    assert(indices.size() == 6);
    assert_vector_equal(indices[0], {0, 0});
    assert_vector_equal(indices[1], {0, 1});
    assert_vector_equal(indices[2], {0, 2});
    assert_vector_equal(indices[3], {1, 0});
    assert_vector_equal(indices[5], {1, 2});
}

void test_branch_local_layout_identity_wheeler_and_rhs_offsets()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::RawMomentTensor moment_tensor{{4, 4}, indexed_values({4, 4})};
    const BranchMomentSliceFixture fixture = make_branch_slice_from_tensor(hierarchy, moment_tensor);
    const qmomkit::internal::BranchMomentSlice& slice = fixture.slice;

    assert(slice.layout);
    assert_vector_equal(slice.layout->extents, {4, 4});
    assert(slice.values.size() == slice.layout->indices.size());
    assert_vector_near(qmomkit::internal::extract_wheeler_moments(slice), {100.0, 104.0, 108.0, 112.0});

    const qmomkit::internal::DenseMatrix rhs = qmomkit::internal::make_branch_rhs_matrix(slice, 2);
    assert(rhs.rows() == 2);
    assert(rhs.cols() == 4);
    assert_matrix_value(rhs, 0, 0, 100.0);
    assert_matrix_value(rhs, 0, 1, 101.0);
    assert_matrix_value(rhs, 0, 2, 102.0);
    assert_matrix_value(rhs, 0, 3, 103.0);
    assert_matrix_value(rhs, 1, 0, 104.0);
    assert_matrix_value(rhs, 1, 1, 105.0);
    assert_matrix_value(rhs, 1, 2, 106.0);
    assert_matrix_value(rhs, 1, 3, 107.0);
}

void test_branch_local_layout_non_identity_wheeler_and_rhs_offsets()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const qmomkit::RawMomentTensor moment_tensor{{4, 4}, indexed_values({4, 4})};
    const BranchMomentSliceFixture fixture = make_branch_slice_from_tensor(hierarchy, moment_tensor);
    const qmomkit::internal::BranchMomentSlice& slice = fixture.slice;

    assert(slice.layout);
    assert_vector_equal(slice.layout->extents, {4, 4});
    assert_vector_near(qmomkit::internal::extract_wheeler_moments(slice), {100.0, 101.0, 102.0, 103.0});

    const qmomkit::internal::DenseMatrix rhs = qmomkit::internal::make_branch_rhs_matrix(slice, 2);
    assert(rhs.rows() == 2);
    assert(rhs.cols() == 4);
    assert_matrix_value(rhs, 0, 0, 100.0);
    assert_matrix_value(rhs, 0, 1, 104.0);
    assert_matrix_value(rhs, 0, 2, 108.0);
    assert_matrix_value(rhs, 0, 3, 112.0);
    assert_matrix_value(rhs, 1, 0, 101.0);
    assert_matrix_value(rhs, 1, 1, 105.0);
    assert_matrix_value(rhs, 1, 2, 109.0);
    assert_matrix_value(rhs, 1, 3, 113.0);
}

void test_branch_local_layout_unequal_node_counts_and_adaptive_child_case()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3});
    const qmomkit::RawMomentTensor moment_tensor{{4, 6}, indexed_values({4, 6})};
    const BranchMomentSliceFixture fixture = make_branch_slice_from_tensor(hierarchy, moment_tensor);
    const qmomkit::internal::BranchMomentSlice& slice = fixture.slice;

    assert(slice.layout);
    assert_vector_equal(slice.layout->extents, {4, 6});
    assert_vector_near(qmomkit::internal::extract_wheeler_moments(slice), {100.0, 106.0, 112.0, 118.0});

    const qmomkit::internal::DenseMatrix fixed_rhs = qmomkit::internal::make_branch_rhs_matrix(slice, 2);
    assert(fixed_rhs.rows() == 2);
    assert(fixed_rhs.cols() == 6);
    assert_matrix_value(fixed_rhs, 0, 5, 105.0);
    assert_matrix_value(fixed_rhs, 1, 5, 111.0);

    const qmomkit::internal::DenseMatrix adaptive_rhs = qmomkit::internal::make_branch_rhs_matrix(slice, 1);
    assert(adaptive_rhs.rows() == 1);
    assert(adaptive_rhs.cols() == 6);
    assert_matrix_value(adaptive_rhs, 0, 0, 100.0);
    assert_matrix_value(adaptive_rhs, 0, 5, 105.0);
    const qmomkit::internal::BranchMomentChildLayout& child_case = qmomkit::internal::child_layout_for_parent_node_count(*slice.layout, 1);
    assert(child_case.child_layout);
    assert_vector_equal(child_case.child_layout->extents, {6});
    assert(child_case.child_layout->indices.size() == 6);
}

void test_moment_data_recursive_rejects_missing_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::CqmomMomentData moment_data = qmomkit::extract_cqmom_moments({{4, 4}, indexed_values({4, 4})}, layout);
    moment_data.values.pop_back();

    const qmomkit::internal::RecursiveQuadratureResult result =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data({hierarchy, moment_data, {}, {}});

    assert(!result.ok());
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(result.message == "CQMOM moment data values must match the layout size.");
}

void test_moment_data_recursive_rejects_non_finite_values()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::CqmomMomentData moment_data = qmomkit::extract_cqmom_moments({{4, 4}, indexed_values({4, 4})}, layout);
    moment_data.values[0] = std::numeric_limits<double>::infinity();

    const qmomkit::internal::RecursiveQuadratureResult result =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data({hierarchy, moment_data, {}, {}});

    assert(!result.ok());
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(result.message == "CQMOM moment data values must be finite.");
}

void test_moment_data_recursive_rejects_incompatible_layout()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});
    const qmomkit::PhaseSpaceHierarchy incompatible_hierarchy({2, 2, 2}, {2, 0, 1});
    const qmomkit::CqmomMomentLayout incompatible_layout = qmomkit::create_cqmom_moment_layout(incompatible_hierarchy);
    const qmomkit::CqmomMomentData moment_data = qmomkit::extract_cqmom_moments({{4, 4, 4}, indexed_values({4, 4, 4})}, incompatible_layout);

    const qmomkit::internal::RecursiveQuadratureResult result =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data({hierarchy, moment_data, {}, {}});

    assert(!result.ok());
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(result.message == "CQMOM moment data layout must match the recursive hierarchy.");
}

void test_recursive_bounded_support_accepts_feasible_branch()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{0.2, 0.2, 0.8, 0.8}, {-1.0, 1.0, -1.0, 1.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(result.quadrature.has_rectangular_storage());
    for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
    {
        const double x = result.quadrature.abscissa(0, node_index);
        assert(x >= -1.0e-12);
        assert(x <= 1.0 + 1.0e-12);
    }
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.front().bounded_support_checked);
    assert(result.diagnostics.front().bounded_candidate_node_count == 2);
}

void test_recursive_shifted_bounded_support_accepts_feasible_fixed_branch()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1});
    const std::vector<std::size_t> extents{4, 2};
    const qmomkit::AbscissaBounds interval{2.0, 5.0};
    const std::vector<double> weights{0.4, 0.6};
    const std::vector<std::vector<double>> abscissas{{2.25, 4.5}, {0.0, 0.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, interval);

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(result.quadrature.has_rectangular_storage());
    assert_terminal_coordinate_inside_interval(result, 0, interval, 1.0e-12);
    assert_terminal_weights_positive(result);
    assert_raw_moments_reconstructed(result, moments, extents, 1.0e-10);

    const std::vector<double> reconstructed_prefix =
        raw_moments_from_terminal_quadrature({result.quadrature.abscissas()[0]}, result.quadrature.weights(), {4});
    const std::vector<double> expected_prefix = raw_moments_from_terminal_quadrature({abscissas[0]}, weights, {4});
    for (std::size_t order = 0; order < expected_prefix.size(); ++order)
    {
        assert_near(reconstructed_prefix[order], expected_prefix[order], 1.0e-10);
    }
}

void test_recursive_shifted_bounded_support_rejects_fixed_and_reduces_adaptive()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1});
    const std::vector<std::size_t> extents{4, 2};
    const qmomkit::AbscissaBounds interval{2.0, 5.0};
    const std::vector<double> weights{0.5, 0.5};
    const std::vector<std::vector<double>> abscissas{{3.0, 7.0}, {0.0, 0.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, interval);

    const qmomkit::internal::RecursiveQuadratureResult fixed = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));
    assert(!fixed.ok());
    assert(fixed.failed_conditioning_level == 0);
    assert(!fixed.diagnostics.empty());
    assert(fixed.diagnostics.front().bounded_support_checked);
    assert(fixed.diagnostics.front().bounded_returned_nodes.size() == 2);
    assert(std::any_of(fixed.diagnostics.front().bounded_returned_nodes.begin(), fixed.diagnostics.front().bounded_returned_nodes.end(),
                       [interval](const double node) { return node > interval.upper; }));
    assert(fixed.message.find("returned nodes outside") != std::string::npos);

    const qmomkit::WheelerOptions adaptive_wheeler{true, 1.0e-10, 1.0e-10, 1.0e-12};
    const qmomkit::internal::RecursiveQuadratureResult adaptive = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, adaptive_wheeler, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));
    assert(adaptive.ok());
    assert(adaptive.quadrature.total_nodes() == 1);
    assert_terminal_coordinate_inside_interval(adaptive, 0, interval, 1.0e-12);
    assert(!adaptive.diagnostics.empty());
    assert(adaptive.diagnostics.front().bounded_candidate_node_count == 2);
    assert(adaptive.diagnostics.front().bounded_accepted_fallback_node_count == 1);
    assert(adaptive.diagnostics.front().adaptive_node_count_reduced);
}

// Given prepared metadata is used, so it must have been prepared for the
// adaptivity of the request; metadata of the other adaptivity is invalid input
// instead of being replaced by layouts built for the call.
void test_recursive_rejects_prepared_metadata_of_the_other_adaptivity()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{2.0, 2.0, 3.0, 3.0}, {-1.0, 1.0, -1.0, 1.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> fixed_metadata =
        qmomkit::internal::create_prepared_cqmom_metadata(layout, false);

    qmomkit::internal::RecursiveQuadratureMomentDataRequest fixed_request = moment_data_request(hierarchy, {extents, moments});
    fixed_request.prepared_metadata = fixed_metadata.get();
    assert(qmomkit::internal::compute_recursive_quadrature_from_moment_data(fixed_request).ok());

    qmomkit::internal::RecursiveQuadratureMomentDataRequest adaptive_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true});
    adaptive_request.prepared_metadata = fixed_metadata.get();
    const qmomkit::internal::RecursiveQuadratureResult rejected = qmomkit::internal::compute_recursive_quadrature_from_moment_data(adaptive_request);
    assert(rejected.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(rejected.message == "Prepared CQMOM metadata does not match the adaptivity of the reconstruction.");
}

void test_recursive_bounded_support_rejects_fixed_infeasible_count()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{2.0, 2.0, 3.0, 3.0}, {-1.0, 1.0, -1.0, 1.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));

    assert(!result.ok());
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
    assert(result.failed_conditioning_level == 0);
    assert(result.diagnostics.size() == 1);
    assert(result.diagnostics.front().bounded_support_checked);
    assert(result.diagnostics.front().bounded_candidate_attempt_type == "fixed");
    assert(result.diagnostics.front().bounded_candidate_node_count == 2);
    assert(result.diagnostics.front().bounded_returned_nodes.size() == 2);
    assert(std::all_of(result.diagnostics.front().bounded_returned_nodes.begin(), result.diagnostics.front().bounded_returned_nodes.end(),
                       [](const double node) { return node > 1.0; }));
    assert(result.message.find("returned nodes outside") != std::string::npos);
}

void test_recursive_bounded_support_adaptive_falls_back_to_supported_count()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({3, 1});
    const std::vector<std::size_t> extents{6, 2};
    const std::vector<double> valid_prefix{1.0, 0.5, 0.3125, 0.21875};
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    for (std::size_t order = 0; order < valid_prefix.size(); ++order)
    {
        moments[qmomkit::flatten_multi_index({order, 0}, extents)] = valid_prefix[order];
    }
    moments[qmomkit::flatten_multi_index({4, 0}, extents)] = 10.0;
    moments[qmomkit::flatten_multi_index({5, 0}, extents)] = 10.0;
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 2);
    assert(!result.diagnostics.empty());
    const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostic = result.diagnostics.front();
    assert(diagnostic.bounded_support_checked);
    assert(diagnostic.bounded_candidate_node_count == 3);
    assert(diagnostic.bounded_accepted_fallback_node_count == 2);
    assert(diagnostic.adaptive_node_count_reduced);
}

void test_recursive_bounded_support_adaptive_two_node_uses_span_separation()
{
    // Per docs/developer/qmom.md, the two-node separation ratio is the
    // node distance divided by the larger abscissa magnitude: 0.01 / 1.01 ~
    // 0.0099. That is below eabs = 0.1, so this candidate is correctly reduced
    // to one node instead of being kept at two.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1});
    const std::vector<std::size_t> extents{4, 2};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature({{1.0, 1.01}, {0.0, 0.0}}, {0.5, 0.5}, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 0.1, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 2.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 1);
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.front().bounded_candidate_node_count == 2);
    assert(result.diagnostics.front().bounded_accepted_fallback_node_count == 1);
    assert(result.diagnostics.front().adaptive_node_count_reduced);
}

void test_recursive_bounded_support_adaptive_applies_relative_weight_check()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1});
    const std::vector<std::size_t> extents{4, 2};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature({{0.2, 0.8}, {0.0, 0.0}}, {0.99, 0.01}, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 0.1, 1.0e-10, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 1);
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.front().bounded_candidate_node_count == 2);
    assert(result.diagnostics.front().bounded_accepted_fallback_node_count == 1);
    assert(result.diagnostics.front().adaptive_node_count_reduced);
}

void test_recursive_bounded_support_rejects_growth_and_preserves_current_count()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({3, 1});
    const std::vector<std::size_t> extents{6, 2};
    const std::vector<double> valid_prefix{1.0, 0.5, 0.3125, 0.21875};
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    for (std::size_t order = 0; order < valid_prefix.size(); ++order)
    {
        moments[qmomkit::flatten_multi_index({order, 0}, extents)] = valid_prefix[order];
    }
    moments[qmomkit::flatten_multi_index({4, 0}, extents)] = 10.0;
    moments[qmomkit::flatten_multi_index({5, 0}, extents)] = 10.0;
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::CqmomMomentData moment_data = qmomkit::extract_cqmom_moments({extents, moments}, layout);
    const std::vector<qmomkit::CqmomActiveBranchCount> active_counts{
        {0, {}, 0, 3, 2}, {1, qmomkit::ConditioningPath({0}), 1, 1, 1}, {1, qmomkit::ConditioningPath({1}), 1, 1, 1}};
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data({hierarchy,
                                                                          moment_data,
                                                                          {},
                                                                          wheeler_options,
                                                                          qmomkit::CqmomDiagnosticLevel::detailed,
                                                                          qmomkit::VandermondeSolver::dense,
                                                                          active_counts,
                                                                          true,
                                                                          support});

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 2);
    const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostic = result.diagnostics.front();
    assert(diagnostic.bounded_support_checked);
    assert(diagnostic.bounded_candidate_attempt_type == "growth");
    assert(diagnostic.bounded_candidate_node_count == 3);
    assert(diagnostic.bounded_accepted_fallback_node_count == 2);
    assert(!diagnostic.adaptive_node_count_reduced);
}

void test_recursive_bounded_support_reports_the_count_tried_for_a_rule_of_fewer_points()
{
    // Six moments of the first coordinate carry the two points 0.25 and 0.75,
    // inside [0, 1]. The inversion at the configured three nodes gives their
    // rule, which the bounds accept at once. The branch reports the count it
    // tried, three, with two nodes, as the unbounded branch does, and the
    // nodes are those of the unbounded reconstruction.
    const qmomkit::PhaseSpaceHierarchy hierarchy({3, 1});
    const std::vector<std::size_t> extents{6, 2};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature({{0.25, 0.75}, {0.0, 0.0}}, {0.4, 0.6}, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult bounded = qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::basic, qmomkit::VandermondeSolver::dense, support));
    const qmomkit::internal::RecursiveQuadratureResult unbounded =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
            hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::basic, qmomkit::VandermondeSolver::dense));

    assert(bounded.ok());
    assert(unbounded.ok());
    assert(bounded.quadrature.weights() == unbounded.quadrature.weights());
    assert(bounded.quadrature.abscissas() == unbounded.quadrature.abscissas());
    const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostic = bounded.diagnostics.front();
    assert(diagnostic.requested_node_count == 3);
    assert(diagnostic.requested_node_count == unbounded.diagnostics.front().requested_node_count);
    assert(diagnostic.actual_node_count == 2);
    assert(diagnostic.adaptive_node_count_reduced);
    assert(diagnostic.bounded_candidate_node_count == 3);
    assert(diagnostic.bounded_accepted_fallback_node_count == 2);
}

void test_recursive_bounded_support_growth_counts_only_with_one_node_more()
{
    // A branch held at two of its three nodes tries one node more. Its
    // moments carry only the two points 0.25 and 0.75, so the trial gives
    // their rule again, within the bounds, which is no growth: the branch
    // keeps two nodes at the count it holds, without a reduction.
    const qmomkit::PhaseSpaceHierarchy hierarchy({3, 1});
    const std::vector<std::size_t> extents{6, 2};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature({{0.25, 0.75}, {0.0, 0.0}}, {0.4, 0.6}, extents);
    const qmomkit::CqmomMomentData moment_data = qmomkit::extract_cqmom_moments({extents, moments}, qmomkit::create_cqmom_moment_layout(hierarchy));
    const std::vector<qmomkit::CqmomActiveBranchCount> active_counts{
        {0, {}, 0, 3, 2}, {1, qmomkit::ConditioningPath({0}), 1, 1, 1}, {1, qmomkit::ConditioningPath({1}), 1, 1, 1}};
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-12};
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 0, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data({hierarchy,
                                                                          moment_data,
                                                                          {},
                                                                          wheeler_options,
                                                                          qmomkit::CqmomDiagnosticLevel::basic,
                                                                          qmomkit::VandermondeSolver::dense,
                                                                          active_counts,
                                                                          true,
                                                                          support});

    assert(result.ok());
    assert(result.quadrature.total_nodes() == 2);
    const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostic = result.diagnostics.front();
    assert(diagnostic.bounded_candidate_attempt_type == "growth");
    assert(diagnostic.bounded_candidate_node_count == 3);
    assert(diagnostic.requested_node_count == 2);
    assert(diagnostic.bounded_accepted_fallback_node_count == 2);
    assert(!diagnostic.adaptive_node_count_reduced);
}

void test_recursive_bounded_support_uses_phase_space_coordinate_index()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{-1.0, 1.0, -1.0, 1.0}, {0.2, 0.2, 0.8, 0.8}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 1, {0.0, 1.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.front().conditioning_level == 0);
    assert(result.diagnostics.front().phase_space_dimension == 1);
    assert(result.diagnostics.front().bounded_support_checked);
}

void test_fixed_public_terminal_paths_align_with_physical_storage()
{
    // The manufactured terminals are deliberately distinct.  The vectors are
    // in physical row-major order: (x, y) = 00, 01, 10, 11.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 2.0, 2.0}, {-0.5, 1.5, -0.5, 1.5}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const std::vector<qmomkit::ConditioningPath> identity_paths{qmomkit::ConditioningPath({0, 0}), qmomkit::ConditioningPath({0, 1}),
                                                                qmomkit::ConditioningPath({1, 0}), qmomkit::ConditioningPath({1, 1})};
    const qmomkit::PhaseSpaceHierarchy identity_hierarchy({2, 2});
    const qmomkit::CqmomResult identity = qmomkit::compute_cqmom(
        qmomkit::CqmomCase{qmomkit::extract_cqmom_moments({extents, moments}, qmomkit::create_cqmom_moment_layout(identity_hierarchy)),
                           {},
                           qmomkit::QmomOptions{false}});
    assert(identity.ok());
    assert(identity.quadrature.terminal_paths().to_conditioning_paths() == identity_paths);

    const qmomkit::CqmomCase cqmom_case{
        qmomkit::extract_cqmom_moments({extents, moments}, qmomkit::create_cqmom_moment_layout(hierarchy)), {}, qmomkit::QmomOptions{false}};
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(cqmom_case);
    assert(result.ok());
    assert(result.quadrature.has_rectangular_storage());

    // Row-major storage requires paths in conditioning-level order (y, x):
    // physical 00, 01, 10, 11 map to paths 00, 10, 01, 11.
    const std::vector<qmomkit::ConditioningPath> expected_paths{qmomkit::ConditioningPath({0, 0}), qmomkit::ConditioningPath({1, 0}),
                                                                qmomkit::ConditioningPath({0, 1}), qmomkit::ConditioningPath({1, 1})};

    // The quadrature values themselves retain their independently supplied
    // physical-node identities and reconstruct every input raw moment.
    for (std::size_t node = 0; node < weights.size(); ++node)
    {
        assert_near(result.quadrature.weights()[node], weights[node], 1.0e-12);
        assert_near(result.quadrature.abscissas()[0][node], abscissas[0][node], 1.0e-12);
        assert_near(result.quadrature.abscissas()[1][node], abscissas[1][node], 1.0e-12);
    }
    const qmomkit::RawMomentTensor reconstructed = qmomkit::reconstruct_raw_moments(result.quadrature, extents);
    for (std::size_t moment = 0; moment < moments.size(); ++moment)
    {
        assert_near(reconstructed.values[moment], moments[moment], 1.0e-12);
    }

    assert(result.quadrature.terminal_paths().to_conditioning_paths() == expected_paths);
}

void test_recursive_bounded_support_applies_to_conditional_phase_space_dimension()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1});
    const std::vector<std::size_t> extents{4, 4};
    const qmomkit::AbscissaBounds interval{2.0, 5.0};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    const std::vector<std::vector<double>> abscissas{{-3.0, -3.0, 8.0, 8.0}, {2.25, 4.5, 2.5, 4.75}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(2, 1, interval);

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense, support));

    assert(result.ok());
    assert_terminal_coordinate_inside_interval(result, 1, interval, 1.0e-12);
    assert(result.quadrature.abscissas()[0].front() < interval.lower);
    assert(result.quadrature.abscissas()[0].back() > interval.upper);
    assert_raw_moments_reconstructed(result, moments, extents, 1.0e-9);

    bool checked_conditional_dimension = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostic : result.diagnostics)
    {
        if (diagnostic.conditioning_level == 1 && diagnostic.phase_space_dimension == 1)
        {
            assert(diagnostic.bounded_support_checked);
            checked_conditional_dimension = true;
        }
        if (diagnostic.phase_space_dimension == 0)
        {
            assert(!diagnostic.bounded_support_checked);
        }
    }
    assert(checked_conditional_dimension);
}

void test_recursive_bounded_support_returned_node_tolerance_and_no_clipping()
{
    const qmomkit::AbscissaBounds interval{2.0, 5.0};
    // The acceptance margin is relative to the largest node magnitude, which
    // for the single node here is the magnitude of the bound it lies at.
    const double lower_tolerance = 1.0e-12 * std::abs(interval.lower);
    const double upper_tolerance = 1.0e-12 * std::abs(interval.upper);
    const double weight = 0.01;
    const qmomkit::PhaseSpaceHierarchy hierarchy({1});
    const qmomkit::CqmomAbscissaBounds support = bounded_support_for_dimension(1, 0, interval);

    const auto run = [&](const double node, const double node_weight)
    {
        const std::vector<std::size_t> extents{2};
        const std::vector<double> moments = raw_moments_from_terminal_quadrature({{node}}, {node_weight}, extents);
        return qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                                qmomkit::VandermondeSolver::dense, support));
    };

    for (const double node : {interval.lower, interval.upper, interval.lower - 0.5 * lower_tolerance, interval.upper + 0.5 * upper_tolerance})
    {
        const qmomkit::internal::RecursiveQuadratureResult result = run(node, weight);
        assert(result.ok());
        assert(result.quadrature.weights().size() == 1);
        assert(result.quadrature.abscissas()[0].size() == 1);
        assert(std::isfinite(result.quadrature.weights()[0]));
        assert(std::isfinite(result.quadrature.abscissas()[0][0]));
        assert_near(result.quadrature.weights()[0], weight, 0.0);
        assert_near(result.quadrature.abscissas()[0][0], node, 0.01 * 1.0e-12 * std::abs(node));
        if (node < interval.lower)
        {
            assert(result.quadrature.abscissas()[0][0] < interval.lower);
            assert(interval.lower - result.quadrature.abscissas()[0][0] <= lower_tolerance);
        }
        if (node > interval.upper)
        {
            assert(result.quadrature.abscissas()[0][0] > interval.upper);
            assert(result.quadrature.abscissas()[0][0] - interval.upper <= upper_tolerance);
        }
    }

    const qmomkit::internal::RecursiveQuadratureResult lower_rejected = run(interval.lower - 2.0 * lower_tolerance, weight);
    const qmomkit::internal::RecursiveQuadratureResult upper_rejected = run(interval.upper + 2.0 * upper_tolerance, weight);
    assert(!lower_rejected.ok());
    assert(!upper_rejected.ok());
    assert(!lower_rejected.diagnostics.empty());
    assert(!upper_rejected.diagnostics.empty());
    assert(lower_rejected.diagnostics.front().bounded_support_checked);
    assert(upper_rejected.diagnostics.front().bounded_support_checked);
    assert(lower_rejected.diagnostics.front().bounded_returned_nodes.size() == 1);
    assert(upper_rejected.diagnostics.front().bounded_returned_nodes.size() == 1);
    assert(lower_rejected.message.find("returned nodes outside") != std::string::npos);
    assert(upper_rejected.message.find("returned nodes outside") != std::string::npos);
}

void test_one_dimensional_hierarchy_reduces_to_stage_1_ordering()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({3});

    assert(hierarchy.number_of_dimensions() == 1);
    assert(hierarchy.total_nodes() == 3);
    assert_vector_equal(hierarchy.node_counts(), {3});
    assert_vector_equal(hierarchy.conditioning_order(), {0});
    assert_vector_equal(hierarchy.moment_extents(), {6});

    const std::vector<qmomkit::MultiIndex> moment_indices = qmomkit::enumerate_multi_indices(hierarchy.moment_extents());
    const std::vector<qmomkit::MultiIndex> node_indices = qmomkit::enumerate_quadrature_node_multi_indices(hierarchy);

    assert(moment_indices.size() == 6);
    assert(node_indices.size() == 3);
    assert_vector_equal(moment_indices[0], {0});
    assert_vector_equal(moment_indices[5], {5});
    assert_vector_equal(node_indices[0], {0});
    assert_vector_equal(node_indices[2], {2});

    qmomkit::internal::RecursiveQuadrature quadrature(hierarchy);
    quadrature.set_weight({0}, 0.25);
    quadrature.set_abscissa(0, {0}, -1.0);
    quadrature.set_weight({1}, 0.75);
    quadrature.set_abscissa(0, {1}, 2.0);
    quadrature.set_weight({2}, 0.5);
    quadrature.set_abscissa(0, {2}, 3.5);

    assert(quadrature.weight({0}) == 0.25);
    assert(quadrature.abscissa(0, {1}) == 2.0);
    assert_vector_near(quadrature.node({2}), {3.5});
}

void test_two_dimensional_hierarchy_indexing()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3});

    assert(hierarchy.total_nodes() == 6);
    assert_vector_equal(hierarchy.moment_extents(), {4, 6});
    assert(hierarchy.flatten_node_index({0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 1}) == 1);
    assert(hierarchy.flatten_node_index({0, 2}) == 2);
    assert(hierarchy.flatten_node_index({1, 0}) == 3);
    assert(hierarchy.flatten_node_index({1, 2}) == 5);
    assert_vector_equal(hierarchy.unflatten_node_index(4), {1, 1});

    const std::vector<qmomkit::MultiIndex> node_indices = qmomkit::enumerate_quadrature_node_multi_indices(hierarchy);
    assert(node_indices.size() == 6);
    assert_vector_equal(node_indices[0], {0, 0});
    assert_vector_equal(node_indices[5], {1, 2});

    const std::vector<qmomkit::MultiIndex> moment_indices = qmomkit::enumerate_multi_indices(hierarchy.moment_extents());
    assert(moment_indices.size() == 24);
    assert_vector_equal(moment_indices[0], {0, 0});
    assert_vector_equal(moment_indices[23], {3, 5});
}

void test_three_dimensional_hierarchy_indexing()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});

    assert(hierarchy.total_nodes() == 8);
    assert(hierarchy.flatten_node_index({0, 0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 0, 1}) == 1);
    assert(hierarchy.flatten_node_index({0, 1, 0}) == 2);
    assert(hierarchy.flatten_node_index({1, 0, 0}) == 4);
    assert(hierarchy.flatten_node_index({1, 1, 1}) == 7);
    assert_vector_equal(hierarchy.unflatten_node_index(6), {1, 1, 0});

    const std::vector<qmomkit::MultiIndex> moment_indices = qmomkit::enumerate_multi_indices(hierarchy.moment_extents());
    assert(moment_indices.size() == 64);
    assert_vector_equal(moment_indices.front(), {0, 0, 0});
    assert_vector_equal(moment_indices.back(), {3, 3, 3});
}

void test_non_uniform_node_counts()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 2});

    assert(hierarchy.number_of_dimensions() == 3);
    assert(hierarchy.total_nodes() == 12);
    assert_vector_equal(hierarchy.moment_extents(), {4, 6, 4});
    assert(hierarchy.flatten_node_index({0, 0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 1, 0}) == 2);
    assert(hierarchy.flatten_node_index({1, 0, 0}) == 6);
    assert(hierarchy.flatten_node_index({1, 2, 1}) == 11);

    qmomkit::internal::RecursiveQuadrature quadrature(hierarchy);
    for (const qmomkit::MultiIndex& node_index : qmomkit::enumerate_quadrature_node_multi_indices(hierarchy))
    {
        const double flat = static_cast<double>(hierarchy.flatten_node_index(node_index));
        quadrature.set_weight(node_index, flat + 1.0);
        quadrature.set_abscissa(0, node_index, 10.0 + flat);
        quadrature.set_abscissa(1, node_index, 20.0 + flat);
        quadrature.set_abscissa(2, node_index, 30.0 + flat);
    }

    assert(quadrature.weight({1, 2, 1}) == 12.0);
    assert_vector_near(quadrature.node({1, 2, 1}), {21.0, 31.0, 41.0});
}

void test_identity_conditioning_order_matches_phase_space_order()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 2}, {0, 1, 2});

    assert_vector_equal(hierarchy.conditioning_order(), {0, 1, 2});
    assert(hierarchy.flatten_node_index({0, 0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 0, 1}) == 1);
    assert(hierarchy.flatten_node_index({0, 1, 0}) == 2);
    assert(hierarchy.flatten_node_index({1, 0, 0}) == 6);
    assert_vector_equal(hierarchy.unflatten_node_index(11), {1, 2, 1});

    const std::vector<qmomkit::MultiIndex> node_indices = qmomkit::enumerate_quadrature_node_multi_indices(hierarchy);
    assert_vector_equal(node_indices[0], {0, 0, 0});
    assert_vector_equal(node_indices[1], {0, 0, 1});
    assert_vector_equal(node_indices[2], {0, 1, 0});
    assert_vector_equal(node_indices[11], {1, 2, 1});
}

void test_non_identity_conditioning_order_controls_recursive_traversal()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 2}, {2, 0, 1});

    assert_vector_equal(hierarchy.conditioning_order(), {2, 0, 1});
    // Flat node indexing remains in phase-space dimension order.
    assert(hierarchy.flatten_node_index({0, 0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 0, 1}) == 1);
    assert(hierarchy.flatten_node_index({0, 1, 0}) == 2);
    assert(hierarchy.flatten_node_index({1, 0, 0}) == 6);
    assert_vector_equal(hierarchy.unflatten_node_index(2), {0, 1, 0});

    // Recursive traversal follows conditioning levels: phase-space dimension 2,
    // then 0, then 1.
    const std::vector<qmomkit::MultiIndex> node_indices = qmomkit::enumerate_quadrature_node_multi_indices(hierarchy);
    assert_vector_equal(node_indices[0], {0, 0, 0});
    assert_vector_equal(node_indices[1], {0, 1, 0});
    assert_vector_equal(node_indices[2], {0, 2, 0});
    assert_vector_equal(node_indices[3], {1, 0, 0});
    assert_vector_equal(node_indices[6], {0, 0, 1});
    assert_vector_equal(node_indices[11], {1, 2, 1});
}

void test_reversed_conditioning_order_controls_recursive_traversal()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 2}, {2, 1, 0});

    assert_vector_equal(hierarchy.conditioning_order(), {2, 1, 0});
    // Flat node indexing remains in phase-space dimension order.
    assert(hierarchy.flatten_node_index({0, 0, 0}) == 0);
    assert(hierarchy.flatten_node_index({0, 0, 1}) == 1);
    assert(hierarchy.flatten_node_index({0, 1, 0}) == 2);
    assert(hierarchy.flatten_node_index({1, 0, 0}) == 6);
    assert(hierarchy.flatten_node_index({1, 2, 1}) == 11);
    assert_vector_equal(hierarchy.unflatten_node_index(1), {0, 0, 1});
    assert_vector_equal(hierarchy.unflatten_node_index(6), {1, 0, 0});

    const std::vector<qmomkit::MultiIndex> node_indices = qmomkit::enumerate_quadrature_node_multi_indices(hierarchy);
    assert_vector_equal(node_indices[0], {0, 0, 0});
    assert_vector_equal(node_indices[1], {1, 0, 0});
    assert_vector_equal(node_indices[2], {0, 1, 0});
    assert_vector_equal(node_indices[6], {0, 0, 1});
    assert_vector_equal(node_indices[11], {1, 2, 1});
}

// Terminal paths all reach the deepest conditioning level, so they are stored
// contiguously: one allocation per table instead of one per path, and one
// allocation when a quadrature carries them through node advection.
void test_conditioning_path_table_round_trips_and_views_rows()
{
    const std::vector<qmomkit::ConditioningPath> paths{qmomkit::ConditioningPath({0, 1}), qmomkit::ConditioningPath({1, 0}),
                                                       qmomkit::ConditioningPath({1, 1})};
    const qmomkit::ConditioningPathTable table(paths);

    assert(table.size() == 3);
    assert(table.levels() == 2);
    assert(!table.empty());
    assert(table.node_indices() == std::vector<std::size_t>({0, 1, 1, 0, 1, 1}));

    for (std::size_t path = 0; path < paths.size(); ++path)
    {
        const qmomkit::ConditioningPathView view = table[path];
        assert(view.size() == 2);
        assert(view == qmomkit::ConditioningPathView(paths[path]));
        assert(view.to_conditioning_path() == paths[path]);
        for (std::size_t level = 0; level < view.size(); ++level)
        {
            assert(view.node_index_at_level(level) == paths[path].node_index_at_level(level));
        }
    }
    assert(table.to_conditioning_paths() == paths);

    // Rows are adjacent in memory: this is what removes the per-path allocation.
    assert(table[1].data() == table[0].data() + table.levels());
}

void test_conditioning_path_table_rejects_uneven_depth_and_checks_bounds()
{
    const qmomkit::ConditioningPathTable flat(2, std::vector<std::size_t>{1, 2, 3, 4});
    assert(flat.size() == 2);
    assert(flat[1] == qmomkit::ConditioningPathView(qmomkit::ConditioningPath({3, 4})));

    assert_throws_invalid_argument([] { (void)qmomkit::ConditioningPathTable(2, std::vector<std::size_t>{1, 2, 3}); });
    assert_throws_invalid_argument([] { (void)qmomkit::ConditioningPathTable(0, std::vector<std::size_t>{1}); });
    assert_throws_invalid_argument([] { (void)qmomkit::ConditioningPathTable({qmomkit::ConditioningPath({0, 1}), qmomkit::ConditioningPath({0})}); });

    assert_throws_out_of_range([&flat] { (void)flat.at(2); });
    assert_throws_out_of_range([&flat] { (void)flat[0].node_index_at_level(2); });
}

void test_conditioning_path_table_grows_iterates_and_compares()
{
    qmomkit::ConditioningPathTable table;
    assert(table.empty());
    assert(table.levels() == 0);
    assert(table.begin() == table.end());

    table.reserve(2);
    table.push_back(qmomkit::ConditioningPath({2, 3}));
    assert(table.levels() == 2);
    const qmomkit::ConditioningPathTable source({qmomkit::ConditioningPath({4, 5})});
    table.push_back(source[0]);
    assert(table.size() == 2);
    assert_throws_invalid_argument([&table] { table.push_back(qmomkit::ConditioningPath({1, 2, 3})); });

    std::size_t visited = 0;
    for (const qmomkit::ConditioningPathView row : table)
    {
        assert(row.size() == 2);
        ++visited;
    }
    assert(visited == 2);

    assert(table == qmomkit::ConditioningPathTable({qmomkit::ConditioningPath({2, 3}), qmomkit::ConditioningPath({4, 5})}));
    assert(table != qmomkit::ConditioningPathTable({qmomkit::ConditioningPath({2, 3})}));

    // clear() keeps the depth so the table can be refilled with the same shape.
    table.clear();
    assert(table.empty());
    assert(table.levels() == 2);
}

// A view of a table row maps to phase-space order as the owning path does.
// Level l of the path selects a node of dimension conditioning_order[l]: node
// 3 of dimension 2, node 1 of dimension 0 and node 2 of dimension 1.
void test_conditioning_path_view_maps_to_phase_space_node_index()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 4}, {2, 0, 1});
    const qmomkit::ConditioningPath path({3, 1, 2});
    const qmomkit::ConditioningPathTable table({path});

    assert_vector_equal(table[0].phase_space_node_index(hierarchy), {1, 2, 3});
    assert_vector_equal(path.phase_space_node_index(hierarchy), {1, 2, 3});
    assert_vector_equal(qmomkit::recursive_path_to_node_index(hierarchy, table[0]), {1, 2, 3});
}

void test_conditioning_path_maps_to_phase_space_node_index()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3, 2}, {2, 0, 1});
    const qmomkit::ConditioningPath partial_path({1, 0});
    const qmomkit::ConditioningPath full_path({1, 0, 2});

    assert(partial_path.size() == 2);
    assert(partial_path.node_index_at_level(0) == 1);
    assert(partial_path.node_index_at_level(1) == 0);
    assert_vector_equal(partial_path.phase_space_node_index(hierarchy), {0, 0, 1});
    assert_vector_equal(full_path.phase_space_node_index(hierarchy), {0, 2, 1});
    assert_vector_equal(qmomkit::recursive_path_to_node_index(hierarchy, full_path), {0, 2, 1});
    assert(hierarchy.flatten_node_index(qmomkit::recursive_path_to_node_index(hierarchy, full_path)) == hierarchy.flatten_node_index({0, 2, 1}));
    assert(partial_path.with_child(2) == full_path);
    assert(qmomkit::ConditioningPath({0, 2}) < qmomkit::ConditioningPath({1, 0}));
    assert(!partial_path.to_string().empty());
    assert(!partial_path.describe(hierarchy).empty());
}

void test_invalid_hierarchy_inputs()
{
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({2, 0}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({2, 3, 2}, {0, 0, 1}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({2, 3, 2}, {0, 1, 1}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({2, 3, 2}, {0, 1, 3}); });
}

void test_all_classical_hierarchies_hold_empty_families()
{
    // A hierarchy whose coordinates are all classical holds empty families,
    // whether it was built without families, with empty families or with
    // classical entries, and its maximum node counts are its node counts.
    const qmomkit::PhaseSpaceHierarchy one_argument({3, 2});
    const qmomkit::PhaseSpaceHierarchy two_arguments({3, 2}, {1, 0});
    const qmomkit::PhaseSpaceHierarchy empty_families({3, 2}, {1, 0}, qmomkit::HierarchyFamilies{});
    const qmomkit::PhaseSpaceHierarchy classical_entries({3, 2}, {1, 0}, qmomkit::HierarchyFamilies{std::vector<qmomkit::CoordinateFamily>(2)});

    for (const qmomkit::PhaseSpaceHierarchy* hierarchy : {&one_argument, &two_arguments, &empty_families, &classical_entries})
    {
        assert(hierarchy->families().coordinates.empty());
        assert(hierarchy->maximum_node_counts() == hierarchy->node_counts());
    }

    assert(qmomkit::internal::same_hierarchy(classical_entries, two_arguments));
    assert(qmomkit::internal::same_hierarchy(empty_families, two_arguments));
    assert(empty_families.node_counts() == two_arguments.node_counts());
    assert(empty_families.maximum_node_counts() == two_arguments.maximum_node_counts());
    assert(empty_families.conditioning_order() == two_arguments.conditioning_order());
    assert(empty_families.total_nodes() == two_arguments.total_nodes());
    assert(empty_families.moment_extents() == two_arguments.moment_extents());
}

void test_maximum_node_counts_of_classical_coordinates_are_the_node_counts()
{
    // Unequal node counts and a non-default conditioning order, with explicit
    // classical entries. The node structure follows the node counts, as the
    // multi-index functions over those counts give it.
    const std::vector<std::vector<std::size_t>> node_counts{{3}, {2, 3}, {2, 3, 4}};
    const std::vector<std::vector<std::size_t>> conditioning_orders{{0}, {1, 0}, {2, 0, 1}};
    for (std::size_t test_case = 0; test_case < node_counts.size(); ++test_case)
    {
        const std::vector<std::size_t>& counts = node_counts[test_case];
        const qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(counts.size())};
        const qmomkit::PhaseSpaceHierarchy hierarchy(counts, conditioning_orders[test_case], families);
        const qmomkit::PhaseSpaceHierarchy without_families(counts, conditioning_orders[test_case]);

        assert(hierarchy.maximum_node_counts() == counts);
        assert(hierarchy.total_nodes() == qmomkit::product_extents(counts));
        for (std::size_t flat_index = 0; flat_index < hierarchy.total_nodes(); ++flat_index)
        {
            const qmomkit::MultiIndex node_index = qmomkit::unflatten_multi_index(flat_index, counts);
            assert(hierarchy.flatten_node_index(node_index) == flat_index);
            assert_vector_equal(hierarchy.unflatten_node_index(flat_index), node_index);
        }
        assert(qmomkit::enumerate_quadrature_node_multi_indices(hierarchy) == qmomkit::enumerate_quadrature_node_multi_indices(without_families));
    }
}

void test_hierarchy_families_of_the_wrong_length_are_rejected()
{
    const std::string message = "Hierarchy families must be empty or contain one entry per phase-space dimension.";
    assert_throws_invalid_argument_with_message(
        [] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, qmomkit::HierarchyFamilies{{qmomkit::CoordinateFamily{}}}); }, message);
    assert_throws_invalid_argument_with_message(
        [] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, qmomkit::HierarchyFamilies{std::vector<qmomkit::CoordinateFamily>(3)}); }, message);
}

qmomkit::HierarchyFamilies families_of(const std::vector<qmomkit::QmomFamily>& families)
{
    qmomkit::HierarchyFamilies result{std::vector<qmomkit::CoordinateFamily>(families.size())};
    for (std::size_t dimension = 0; dimension < families.size(); ++dimension)
    {
        result.coordinates[dimension].family = families[dimension];
    }
    return result;
}

void test_hyperbolic_coordinates_hold_one_node_more()
{
    // A hyperbolic coordinate with node count n holds up to n + 1 nodes and
    // reads 2n + 1 moments. The node count keeps its value.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3}, {1, 0}, families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}));

    assert_vector_equal(hierarchy.node_counts(), {2, 3});
    assert_vector_equal(hierarchy.maximum_node_counts(), {2, 4});
    assert_vector_equal(hierarchy.moment_extents(), {4, 7});
    assert(hierarchy.total_nodes() == 8);
    for (std::size_t flat_index = 0; flat_index < hierarchy.total_nodes(); ++flat_index)
    {
        const qmomkit::MultiIndex node_index = qmomkit::unflatten_multi_index(flat_index, {2, 4});
        assert(hierarchy.flatten_node_index(node_index) == flat_index);
        assert_vector_equal(hierarchy.unflatten_node_index(flat_index), node_index);
    }
    assert(qmomkit::enumerate_quadrature_node_multi_indices(hierarchy).size() == 8);
}

void test_same_hierarchy_compares_families()
{
    const qmomkit::PhaseSpaceHierarchy classical({2, 3}, {0, 1});
    const qmomkit::PhaseSpaceHierarchy hyperbolic({2, 3}, {0, 1}, families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}));

    assert(!qmomkit::internal::same_hierarchy(classical, hyperbolic));
    assert(qmomkit::internal::same_hierarchy(
        hyperbolic, qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}))));
}

// A classical parent with node count 2 and a generalized last coordinate with
// the given continuation and nu = 1.
qmomkit::PhaseSpaceHierarchy
generalized_last_hierarchy(const std::size_t node_count, const std::size_t generalized_node_count,
                           const qmomkit::GeneralizedContinuation continuation = qmomkit::GeneralizedContinuation::normal)
{
    qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::generalized});
    families.coordinates[1].generalized_options = {generalized_node_count, continuation, 1.0};
    return qmomkit::PhaseSpaceHierarchy({2, node_count}, {0, 1}, families);
}

void test_hierarchy_accepts_a_generalized_coordinate()
{
    // A generalized coordinate with node count n holds up to its N_G nodes and
    // reads 2n + 1 moments. The node count keeps its value.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_last_hierarchy(3, 7);

    assert_vector_equal(hierarchy.node_counts(), {2, 3});
    assert_vector_equal(hierarchy.maximum_node_counts(), {2, 7});
    assert_vector_equal(hierarchy.moment_extents(), {4, 7});
    assert(hierarchy.total_nodes() == 14);
    for (std::size_t flat_index = 0; flat_index < hierarchy.total_nodes(); ++flat_index)
    {
        const qmomkit::MultiIndex node_index = qmomkit::unflatten_multi_index(flat_index, {2, 7});
        assert(hierarchy.flatten_node_index(node_index) == flat_index);
        assert_vector_equal(hierarchy.unflatten_node_index(flat_index), node_index);
    }
    assert(qmomkit::enumerate_quadrature_node_multi_indices(hierarchy).size() == 14);

    // The coordinate holds its N_G nodes anywhere in the conditioning order:
    // last in conditioning order as the first phase-space dimension, first in
    // conditioning order, and in the middle of three coordinates.
    qmomkit::HierarchyFamilies first_dimension = families_of({qmomkit::QmomFamily::generalized, qmomkit::QmomFamily::classical});
    first_dimension.coordinates[0].generalized_options.node_count = 7;
    assert_vector_equal(qmomkit::PhaseSpaceHierarchy({3, 2}, {1, 0}, first_dimension).maximum_node_counts(), {7, 2});
    assert_vector_equal(qmomkit::PhaseSpaceHierarchy({3, 2}, {0, 1}, first_dimension).maximum_node_counts(), {7, 2});
    qmomkit::HierarchyFamilies middle =
        families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::generalized, qmomkit::QmomFamily::hyperbolic});
    middle.coordinates[1].generalized_options.node_count = 6;
    const qmomkit::PhaseSpaceHierarchy middle_hierarchy({2, 2, 2}, {0, 1, 2}, middle);
    assert_vector_equal(middle_hierarchy.maximum_node_counts(), {2, 6, 3});
    assert(middle_hierarchy.total_nodes() == 36);
}

// A hierarchy whose first coordinate, x, is generalized with node count 2 and
// N_G = 6 and the normal continuation, and whose second coordinate, y, is
// classical with node count 2.
qmomkit::PhaseSpaceHierarchy generalized_parent_hierarchy()
{
    qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::generalized, qmomkit::QmomFamily::classical});
    families.coordinates[0].generalized_options.node_count = 6;
    return qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families);
}

void test_generalized_parent_layout_holds_the_parent_orders_below_its_node_count()
{
    // GCQMOM uses the joint moments of classical CQMOM, so the mixed moments of
    // a generalized parent with node count 2 have the parent orders 0 and 1,
    // not those below N_G = 6. The layout holds the S_0 = 5 moments of x and
    // 2 (S_1 - 1) = 6 mixed moments, as the formula of docs/developer/cqmom.md
    // gives with 2 parent orders.
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(generalized_parent_hierarchy());
    assert(layout.required_indices.size() == 11);
    std::size_t mixed = 0;
    for (const qmomkit::MultiIndexView index : layout.required_indices)
    {
        if (index[1] > 0)
        {
            assert(index[0] < 2);
            ++mixed;
        }
    }
    assert(mixed == 6);
}

void test_generalized_parent_has_child_cases_for_one_to_its_node_count()
{
    // The children of a generalized parent are solved with at most its node
    // count of parent orders: one to two in adaptive mode, and two only in
    // fixed mode.
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(generalized_parent_hierarchy());
    const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> adaptive = qmomkit::internal::create_prepared_cqmom_metadata(layout, true);
    const std::vector<qmomkit::internal::BranchMomentChildLayout>& adaptive_cases = adaptive->root_branch_layout->child_layouts_by_parent_node_count;
    assert(adaptive_cases.size() == 3 && adaptive_cases[1].parent_node_count == 1 && adaptive_cases[2].parent_node_count == 2);
    const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> fixed = qmomkit::internal::create_prepared_cqmom_metadata(layout, false);
    const std::vector<qmomkit::internal::BranchMomentChildLayout>& fixed_cases = fixed->root_branch_layout->child_layouts_by_parent_node_count;
    assert(fixed_cases.size() == 3 && fixed_cases[1].parent_node_count == 0 && fixed_cases[2].parent_node_count == 2);
}

void test_children_of_a_continued_generalized_branch_come_from_the_gcqmom_solve()
{
    // In adaptive mode with the Bjorck-Pereyra solver requested, a generalized
    // parent at four points holds the continued GQMOM quadrature of 6 nodes,
    // whose 6 children come from the GCQMOM solve: the branch keeps the
    // requested solver, reports the pivoted QR as the selected one, and carries
    // the detailed diagnostics of the solve. At two points, on the boundary,
    // the parent holds its classical quadrature of 2 nodes, whose 2 children
    // come from the requested Vandermonde solver. In both cases the terminal
    // quadrature reproduces every moment of the layout, which for the GCQMOM
    // solve holds only if each child receives the moments interpolated at its
    // own parent node. The largest error observed is 1.3e-15.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy();
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    struct Case
    {
        std::vector<std::vector<double>> abscissas;
        std::vector<double> weights;
        std::size_t children;
        qmomkit::VandermondeSolver selected_solver;
    };
    const std::vector<Case> cases{
        {{{-1.0, -1.0, -0.5, -0.5, 0.5, 0.5, 1.25, 1.25}, {0.5, 1.0, 0.25, 1.5, 0.75, 1.25, 1.0, 2.0}},
         {0.1, 0.15, 0.1, 0.1, 0.15, 0.1, 0.15, 0.15},
         6,
         qmomkit::VandermondeSolver::pivoted_qr},
        {{{-1.0, -1.0, 0.5, 0.5}, {0.5, 1.0, 0.75, 1.25}}, {0.25, 0.25, 0.3, 0.2}, 2, qmomkit::VandermondeSolver::bjorck_pereyra},
    };
    for (const Case& c : cases)
    {
        const std::vector<double> moments = raw_moments_from_terminal_quadrature(c.abscissas, c.weights, extents);
        const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed,
                                qmomkit::VandermondeSolver::bjorck_pereyra));
        assert(result.ok());
        const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& root = result.diagnostics.front();
        assert(root.conditioning_level == 0 && root.actual_node_count == c.children);
        assert(root.conditional_moment_status == qmomkit::ConditionalMomentStatus::success);
        assert(root.conditional_moment_diagnostics.residual_norm.has_value() && root.conditional_moment_diagnostics.condition_estimate.has_value());
        assert(root.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::bjorck_pereyra);
        assert(root.conditional_vandermonde_selected_solver == c.selected_solver);
        assert(static_cast<std::size_t>(std::count_if(result.diagnostics.begin(), result.diagnostics.end(),
                                                      [](const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record)
                                                      { return record.conditioning_level == 1; })) == c.children);
        const std::vector<double>& weights = result.quadrature.weights();
        const std::vector<std::vector<double>>& abscissas = result.quadrature.abscissas();
        for (const qmomkit::MultiIndexView index : layout.required_indices)
        {
            double reproduced = 0.0;
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                reproduced += weights[node] * std::pow(abscissas[0][node], static_cast<int>(index[0])) *
                              std::pow(abscissas[1][node], static_cast<int>(index[1]));
            }
            assert(std::abs(reproduced - moments[qmomkit::flatten_multi_index(index.to_multi_index(), extents)]) <= 1.0e-14);
        }
    }
}

void test_generalized_lognormal_parent_with_far_continued_nodes_conditions_its_children()
{
    // A generalized parent with n = 3, N_G = 15 and the lognormal continuation
    // at the six points 1, 2, 4, ..., 32, each with two child points. Its
    // continued nodes reach 3.3e8 with weights down to 1e-134, far beyond the
    // classical abscissas on which the hat functions live. Scaled by the
    // classical abscissas, the GCQMOM matrix has the condition estimate 36, and
    // the children come from the GCQMOM solve in fixed and adaptive mode. Every
    // moment of the layout is reproduced relative to the corresponding absolute
    // moment, with the largest error observed 1.0e-15.
    qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::generalized, qmomkit::QmomFamily::classical});
    families.coordinates[0].generalized_options = {15, qmomkit::GeneralizedContinuation::lognormal, 1.0};
    const qmomkit::PhaseSpaceHierarchy hierarchy({3, 2}, {0, 1}, families);
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<std::vector<double>> points(2);
    for (std::size_t point = 0; point < 6; ++point)
    {
        const double x = std::ldexp(1.0, static_cast<int>(point));
        points[0].insert(points[0].end(), {x, x});
        points[1].insert(points[1].end(), {-0.5 + (0.125 * static_cast<double>(point)), 0.75 - (0.0625 * static_cast<double>(point))});
    }
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(points, std::vector<double>(12, 0.0625), extents);
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    for (const bool adaptive : {false, true})
    {
        const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{adaptive}, qmomkit::CqmomDiagnosticLevel::basic));
        assert(result.ok());
        assert(result.diagnostics.front().conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::pivoted_qr);
        const std::vector<double>& weights = result.quadrature.weights();
        const std::vector<std::vector<double>>& abscissas = result.quadrature.abscissas();
        assert(weights.size() == 30);
        for (const qmomkit::MultiIndexView index : layout.required_indices)
        {
            double reproduced = 0.0;
            double scale = 0.0;
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                const double term = weights[node] * std::pow(abscissas[0][node], static_cast<int>(index[0])) *
                                    std::pow(abscissas[1][node], static_cast<int>(index[1]));
                reproduced += term;
                scale += std::abs(term);
            }
            assert(std::abs(reproduced - moments[qmomkit::flatten_multi_index(index.to_multi_index(), extents)]) <= 1.0e-13 * scale);
        }
    }
}

void test_hierarchy_rejects_a_generalized_node_count_not_above_the_node_count()
{
    qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::generalized});
    families.coordinates[1].generalized_options.node_count = 3;
    assert_throws_invalid_argument_with_message([&families] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, families); },
                                                "The generalized node count of a coordinate must exceed its node count.");
}

void test_same_hierarchy_compares_the_generalized_settings()
{
    // N_G, the continuation and, with the normal continuation, nu fix the
    // quadrature of a generalized coordinate, while a classical coordinate
    // ignores the settings of the generalized family.
    const auto hierarchy = [](const std::size_t generalized_node_count, const qmomkit::GeneralizedContinuation continuation, const double nu,
                              const std::size_t classical_generalized_node_count)
    {
        qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::generalized});
        families.coordinates[0].generalized_options.node_count = classical_generalized_node_count;
        families.coordinates[1].generalized_options = {generalized_node_count, continuation, nu};
        return qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, families);
    };
    const qmomkit::GeneralizedContinuation normal = qmomkit::GeneralizedContinuation::normal;
    const qmomkit::GeneralizedContinuation gamma = qmomkit::GeneralizedContinuation::gamma;
    assert(qmomkit::internal::same_hierarchy(hierarchy(7, normal, 1.0, 0), hierarchy(7, normal, 1.0, 0)));
    assert(!qmomkit::internal::same_hierarchy(hierarchy(7, normal, 1.0, 0), hierarchy(8, normal, 1.0, 0)));
    assert(!qmomkit::internal::same_hierarchy(hierarchy(7, normal, 1.0, 0), hierarchy(7, normal, 2.0, 0)));
    assert(qmomkit::internal::same_hierarchy(hierarchy(7, normal, 1.0, 0), hierarchy(7, normal, 1.0, 9)));
    assert(!qmomkit::internal::same_hierarchy(hierarchy(7, normal, 1.0, 0), hierarchy(7, gamma, 1.0, 0)));
    assert(qmomkit::internal::same_hierarchy(hierarchy(7, gamma, 1.0, 0), hierarchy(7, gamma, 2.0, 0)));
}

void test_hierarchy_accepts_two_chyqmom_coordinates()
{
    // Two chyqmom coordinates with node count 2 form a valid hierarchy in
    // either conditioning order. Each holds up to three nodes and reads moments
    // to fourth order.
    const qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom});
    for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1}, std::vector<std::size_t>{1, 0}})
    {
        const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, order, families);
        assert(hierarchy.node_counts() == (std::vector<std::size_t>{2, 2}));
        assert(hierarchy.maximum_node_counts() == (std::vector<std::size_t>{3, 3}));
        assert(hierarchy.total_nodes() == 9);
        assert(hierarchy.moment_extents() == (std::vector<std::size_t>{5, 5}));
        assert(hierarchy.families().coordinates.size() == 2);
        assert(qmomkit::internal::coordinate_family(hierarchy, 0) == qmomkit::QmomFamily::chyqmom);
        assert(qmomkit::internal::coordinate_family(hierarchy, 1) == qmomkit::QmomFamily::chyqmom);
    }
}

void test_hierarchy_accepts_three_chyqmom_coordinates()
{
    // Three chyqmom coordinates with node count 2 form a valid hierarchy in
    // every conditioning order. Each holds up to three nodes and reads moments
    // to fourth order.
    const qmomkit::HierarchyFamilies families =
        families_of({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom});
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, order, families);
        assert(hierarchy.conditioning_order() == order);
        assert(hierarchy.node_counts() == (std::vector<std::size_t>{2, 2, 2}));
        assert(hierarchy.maximum_node_counts() == (std::vector<std::size_t>{3, 3, 3}));
        assert(hierarchy.total_nodes() == 27);
        assert(hierarchy.moment_extents() == (std::vector<std::size_t>{5, 5, 5}));
    } while (std::next_permutation(order.begin(), order.end()));
}

void test_hierarchy_rejects_invalid_chyqmom_coordinates()
{
    // The chyqmom coordinates are two or three, the last coordinates in
    // conditioning order, each with node count 2.
    using qmomkit::QmomFamily;
    const char* const size_message = "A CQMOM hierarchy must have two or three chyqmom coordinates or none.";
    const char* const last_message = "The chyqmom coordinates must be the last coordinates in conditioning order.";
    const char* const node_count_message = "The node count of a chyqmom coordinate must be 2.";
    assert_throws_invalid_argument_with_message(
        [] { (void)qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families_of({QmomFamily::classical, QmomFamily::chyqmom})); }, size_message);
    assert_throws_invalid_argument_with_message(
        []
        {
            (void)qmomkit::PhaseSpaceHierarchy({2, 2, 2, 2}, {0, 1, 2, 3},
                                               families_of({QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom}));
        },
        size_message);
    assert_throws_invalid_argument_with_message(
        []
        { (void)qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {1, 2, 0}, families_of({QmomFamily::classical, QmomFamily::chyqmom, QmomFamily::chyqmom})); },
        last_message);
    assert_throws_invalid_argument_with_message(
        []
        {
            (void)qmomkit::PhaseSpaceHierarchy({2, 2, 2, 2}, {1, 2, 3, 0},
                                               families_of({QmomFamily::classical, QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom}));
        },
        last_message);
    assert_throws_invalid_argument_with_message(
        [] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1}, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom})); }, node_count_message);
    assert_throws_invalid_argument_with_message(
        []
        { (void)qmomkit::PhaseSpaceHierarchy({2, 2, 3}, {0, 1, 2}, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom})); },
        node_count_message);
}

void test_hierarchy_accepts_chyqmom_coordinates_under_classical_coordinates()
{
    // One or two classical coordinates may come before two or three chyqmom
    // coordinates in conditioning order, with the chyqmom coordinates in any
    // order among themselves and at any phase-space position. Each chyqmom
    // coordinate holds up to three nodes, and each classical one its node
    // count.
    using qmomkit::QmomFamily;
    const QmomFamily classical = QmomFamily::classical;
    const QmomFamily chyqmom = QmomFamily::chyqmom;
    const qmomkit::HierarchyFamilies one_parent_2d = families_of({classical, chyqmom, chyqmom});
    for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1, 2}, std::vector<std::size_t>{0, 2, 1}})
    {
        const qmomkit::PhaseSpaceHierarchy hierarchy({3, 2, 2}, order, one_parent_2d);
        assert(hierarchy.families().coordinates.size() == 3);
        assert(hierarchy.maximum_node_counts() == (std::vector<std::size_t>{3, 3, 3}));
    }
    const qmomkit::PhaseSpaceHierarchy parent_in_the_middle({2, 4, 2}, {1, 2, 0}, families_of({chyqmom, classical, chyqmom}));
    assert(parent_in_the_middle.maximum_node_counts() == (std::vector<std::size_t>{3, 4, 3}));
    std::vector<std::size_t> velocities{1, 2, 3};
    do
    {
        const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2, 2}, {0, velocities[0], velocities[1], velocities[2]},
                                                     families_of({classical, chyqmom, chyqmom, chyqmom}));
        assert(hierarchy.maximum_node_counts() == (std::vector<std::size_t>{2, 3, 3, 3}));
    } while (std::next_permutation(velocities.begin(), velocities.end()));
    const qmomkit::PhaseSpaceHierarchy two_parents_2d({2, 3, 2, 2}, {1, 0, 3, 2}, families_of({classical, classical, chyqmom, chyqmom}));
    assert(two_parents_2d.maximum_node_counts() == (std::vector<std::size_t>{2, 3, 3, 3}));
    const qmomkit::PhaseSpaceHierarchy two_parents_3d({2, 2, 2, 2, 2}, {0, 1, 2, 3, 4},
                                                      families_of({classical, classical, chyqmom, chyqmom, chyqmom}));
    assert(two_parents_3d.maximum_node_counts() == (std::vector<std::size_t>{2, 2, 3, 3, 3}));
}

void test_hierarchy_refuses_chyqmom_coordinates_that_are_not_last()
{
    // The chyqmom coordinates must be the last coordinates in conditioning
    // order: not first, not between classical coordinates and not split by
    // one.
    using qmomkit::QmomFamily;
    const char* const last_message = "The chyqmom coordinates must be the last coordinates in conditioning order.";
    const QmomFamily classical = QmomFamily::classical;
    const QmomFamily chyqmom = QmomFamily::chyqmom;
    const std::vector<std::pair<std::vector<qmomkit::QmomFamily>, std::vector<std::size_t>>> cases{
        {{classical, chyqmom, chyqmom}, {1, 2, 0}},
        {{classical, chyqmom, chyqmom}, {1, 0, 2}},
        {{classical, chyqmom, chyqmom, chyqmom}, {1, 0, 2, 3}},
        {{classical, classical, chyqmom, chyqmom}, {0, 2, 3, 1}},
        {{classical, classical, chyqmom, chyqmom}, {0, 2, 1, 3}},
    };
    for (const std::pair<std::vector<qmomkit::QmomFamily>, std::vector<std::size_t>>& refused : cases)
    {
        const std::vector<std::size_t> node_counts(refused.first.size(), 2);
        assert_throws_invalid_argument_with_message(
            [&] { (void)qmomkit::PhaseSpaceHierarchy(node_counts, refused.second, families_of(refused.first)); }, last_message);
    }
}

void test_hierarchy_refuses_parents_that_are_not_classical()
{
    // Every coordinate before the chyqmom coordinates must be classical, so a
    // hyperbolic or a generalized coordinate there is refused, also beside a
    // classical one.
    using qmomkit::QmomFamily;
    const char* const classical_message = "The coordinates before the chyqmom coordinates must be classical.";
    assert_throws_invalid_argument_with_message(
        []
        {
            (void)qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {0, 1, 2}, families_of({QmomFamily::hyperbolic, QmomFamily::chyqmom, QmomFamily::chyqmom}));
        },
        classical_message);
    assert_throws_invalid_argument_with_message(
        []
        {
            qmomkit::HierarchyFamilies families = families_of({QmomFamily::generalized, QmomFamily::chyqmom, QmomFamily::chyqmom});
            families.coordinates[0].generalized_options.node_count = 6;
            (void)qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {0, 1, 2}, families);
        },
        classical_message);
    assert_throws_invalid_argument_with_message(
        []
        {
            (void)qmomkit::PhaseSpaceHierarchy(
                {2, 2, 2, 2}, {1, 0, 2, 3}, families_of({QmomFamily::classical, QmomFamily::hyperbolic, QmomFamily::chyqmom, QmomFamily::chyqmom}));
        },
        classical_message);
}

void test_same_hierarchy_distinguishes_chyqmom_from_hyperbolic()
{
    // Both families read moments to fourth order and hold up to three nodes per
    // coordinate, but they are different reconstructions.
    using qmomkit::QmomFamily;
    const qmomkit::PhaseSpaceHierarchy chyqmom({2, 2}, {0, 1}, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom}));
    const qmomkit::PhaseSpaceHierarchy hyperbolic({2, 2}, {0, 1}, families_of({QmomFamily::hyperbolic, QmomFamily::hyperbolic}));
    assert(chyqmom.moment_extents() == hyperbolic.moment_extents());
    assert(chyqmom.maximum_node_counts() == hyperbolic.maximum_node_counts());
    assert(!qmomkit::internal::same_hierarchy(chyqmom, hyperbolic));
    assert(qmomkit::internal::same_hierarchy(chyqmom,
                                             qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom}))));
    assert(!qmomkit::internal::same_hierarchy(chyqmom,
                                              qmomkit::PhaseSpaceHierarchy({2, 2}, {1, 0}, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom}))));
}

bool layout_contains(const qmomkit::CqmomMomentLayout& layout, const qmomkit::MultiIndex& index)
{
    return std::find(layout.required_indices.begin(), layout.required_indices.end(), index) != layout.required_indices.end();
}

void test_hyperbolic_coordinates_change_the_required_moments()
{
    // At level l, the earlier axes span the parent orders K_j of their
    // coordinate, n_j for classical and n_j + 1 for hyperbolic, and the active
    // axis the S_l moments its family reads, so the layout holds
    // S_0 + sum over l >= 1 of (K_0 ... K_{l-1}) (S_l - 1) moments.
    const qmomkit::CqmomMomentLayout classical = qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 1}, {0, 1}));
    assert(classical.required_indices.size() == 4 + 2 * 1);
    assert(!layout_contains(classical, {2, 1}));

    // A hyperbolic parent with node count 2 adds the parent order 2 to the
    // mixed moments of its child and its own moment of order 4.
    const qmomkit::CqmomMomentLayout parent = qmomkit::create_cqmom_moment_layout(
        qmomkit::PhaseSpaceHierarchy({2, 1}, {0, 1}, families_of({qmomkit::QmomFamily::hyperbolic, qmomkit::QmomFamily::classical})));
    assert(parent.required_indices.size() == 5 + 3 * 1);
    assert(layout_contains(parent, {4, 0}));
    assert(layout_contains(parent, {2, 1}));

    // A hyperbolic last coordinate with node count 2 reads the conditional
    // moments up to order 4 at each of the classical parent's two nodes.
    const qmomkit::CqmomMomentLayout child = qmomkit::create_cqmom_moment_layout(
        qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic})));
    assert(child.required_indices.size() == 4 + 2 * 4);
    assert(layout_contains(child, {1, 4}));
    assert(!layout_contains(child, {2, 1}));
}

void test_branch_layouts_below_a_hyperbolic_coordinate()
{
    // The children of a hyperbolic coordinate with node count 2 are
    // conditioned on up to three nodes. An adaptive tree therefore holds a
    // child case for every parent node count up to three, and a fixed tree
    // for three only.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1}, {0, 1}, families_of({qmomkit::QmomFamily::hyperbolic, qmomkit::QmomFamily::classical}));
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);

    const auto adaptive = qmomkit::internal::create_prepared_cqmom_metadata(layout, true);
    const std::vector<qmomkit::internal::BranchMomentChildLayout>& adaptive_cases = adaptive->root_branch_layout->child_layouts_by_parent_node_count;
    assert(adaptive_cases.size() == 4);
    for (std::size_t parent_node_count = 1; parent_node_count <= 3; ++parent_node_count)
    {
        assert(adaptive_cases[parent_node_count].child_layout != nullptr);
        assert(adaptive_cases[parent_node_count].parent_node_count == parent_node_count);
    }

    const auto fixed = qmomkit::internal::create_prepared_cqmom_metadata(layout, false);
    const std::vector<qmomkit::internal::BranchMomentChildLayout>& fixed_cases = fixed->root_branch_layout->child_layouts_by_parent_node_count;
    assert(fixed_cases.size() == 4);
    assert(fixed_cases[1].child_layout == nullptr && fixed_cases[2].child_layout == nullptr);
    assert(fixed_cases[3].child_layout != nullptr);
    // One column per child moment, orders 0 and 1, each with the parent
    // orders 0, 1 and 2.
    assert(fixed_cases[3].rhs_columns.size() == 2);
    for (const qmomkit::internal::BranchMomentRhsColumn& column : fixed_cases[3].rhs_columns)
    {
        assert(column.parent_offsets_by_order.size() == 3);
    }
}

void test_chyqmom_layout_holds_the_ten_moments_of_the_block()
{
    // CHyQMOM reconstructs two chyqmom coordinates from ten moments (Fox,
    // Laurent & Vie 2018, eq. 35). The layout holds M0, the moments of orders 1
    // to 4 of the first coordinate in conditioning order, then those of the
    // second, then the cross moment M11. Every index is in phase-space order.
    using qmomkit::MultiIndex;
    using qmomkit::QmomFamily;
    const qmomkit::HierarchyFamilies families = families_of({QmomFamily::chyqmom, QmomFamily::chyqmom});
    assert(qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1}, families)).required_indices ==
           qmomkit::MultiIndexTable(std::vector<MultiIndex>{{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 1}}));
    assert(qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2}, {1, 0}, families)).required_indices ==
           qmomkit::MultiIndexTable(std::vector<MultiIndex>{{0, 0}, {0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {1, 1}}));
}

void test_chyqmom_root_layout_has_no_child_cases()
{
    // CHyQMOM computes the statistics of the second coordinate of the block
    // from the moments of the block, so the root branch layout conditions no
    // children, in adaptive and in fixed mode. The root layout is in
    // conditioning order and therefore holds the same ten moments for either
    // conditioning order. Its Wheeler moments are those of orders 0 to 4 of
    // the first coordinate in conditioning order.
    using qmomkit::QmomFamily;
    const std::vector<qmomkit::MultiIndex> ordered_indices{{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 1}};
    for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1}, std::vector<std::size_t>{1, 0}})
    {
        const qmomkit::CqmomMomentLayout layout =
            qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2}, order, families_of({QmomFamily::chyqmom, QmomFamily::chyqmom})));
        for (const bool adaptive : {true, false})
        {
            const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> metadata =
                qmomkit::internal::create_prepared_cqmom_metadata(layout, adaptive);
            const qmomkit::internal::BranchMomentLayout& root = *metadata->root_branch_layout;
            assert(root.extents == (std::vector<std::size_t>{5, 5}));
            assert(root.indices == ordered_indices);
            assert(root.wheeler_offsets == (std::vector<std::size_t>{0, 1, 2, 3, 4}));
            assert(root.child_layouts_by_parent_node_count.empty());
        }
    }
}

// The sixteen moments of three chyqmom coordinates (Patel, Desjardins & Fox
// 2019, eq. 26) in the order of the layout for the conditioning order 0, 1, 2.
std::vector<qmomkit::MultiIndex> chyqmom_sixteen_moments()
{
    return {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}, {4, 0, 0}, {0, 1, 0}, {0, 2, 0}, {0, 3, 0},
            {0, 4, 0}, {0, 0, 1}, {0, 0, 2}, {0, 0, 3}, {0, 0, 4}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}};
}

void test_chyqmom_layout_holds_the_sixteen_moments()
{
    // CHyQMOM reconstructs three chyqmom coordinates from sixteen moments. The
    // layout holds M0, the moments of orders 1 to 4 of each coordinate, with
    // the coordinates in conditioning order, then the cross moment of every
    // pair of coordinates, with the pairs in conditioning order. Every index
    // is in phase-space order.
    using qmomkit::MultiIndex;
    using qmomkit::QmomFamily;
    const qmomkit::HierarchyFamilies families = families_of({QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom});
    assert(qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {0, 1, 2}, families)).required_indices ==
           qmomkit::MultiIndexTable(chyqmom_sixteen_moments()));
    assert(qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {2, 0, 1}, families)).required_indices ==
           qmomkit::MultiIndexTable(std::vector<MultiIndex>{{0, 0, 0},
                                                            {0, 0, 1},
                                                            {0, 0, 2},
                                                            {0, 0, 3},
                                                            {0, 0, 4},
                                                            {1, 0, 0},
                                                            {2, 0, 0},
                                                            {3, 0, 0},
                                                            {4, 0, 0},
                                                            {0, 1, 0},
                                                            {0, 2, 0},
                                                            {0, 3, 0},
                                                            {0, 4, 0},
                                                            {1, 0, 1},
                                                            {0, 1, 1},
                                                            {1, 1, 0}}));
}

void test_chyqmom_root_layout_of_three_coordinates_has_no_child_cases()
{
    // As for two chyqmom coordinates, the root branch layout of three
    // conditions no children, in adaptive and in fixed mode. It is in
    // conditioning order and therefore holds the same sixteen moments for every
    // conditioning order. Its Wheeler moments are those of orders 0 to 4 of
    // the first coordinate in conditioning order.
    using qmomkit::QmomFamily;
    const qmomkit::HierarchyFamilies families = families_of({QmomFamily::chyqmom, QmomFamily::chyqmom, QmomFamily::chyqmom});
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2, 2}, order, families));
        for (const bool adaptive : {true, false})
        {
            const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> metadata =
                qmomkit::internal::create_prepared_cqmom_metadata(layout, adaptive);
            const qmomkit::internal::BranchMomentLayout& root = *metadata->root_branch_layout;
            assert(root.extents == (std::vector<std::size_t>{5, 5, 5}));
            assert(root.indices == chyqmom_sixteen_moments());
            assert(root.wheeler_offsets == (std::vector<std::size_t>{0, 1, 2, 3, 4}));
            assert(root.child_layouts_by_parent_node_count.empty());
        }
    } while (std::next_permutation(order.begin(), order.end()));
}

// The layout of classical coordinates before chyqmom coordinates, built here
// independently of create_cqmom_moment_layout. The parents are given as
// pairs of phase-space dimension and node count N, in conditioning order, and
// the chyqmom coordinates by their phase-space dimensions in conditioning
// order. The first parent contributes its orders 0 to 2N - 1, a second parent
// its orders 0 to 2N - 1 for every order of the first below its N, and the
// first chyqmom level the moments of CHyQMOM, M0, the orders 1 to 4 of each
// chyqmom coordinate and the cross moment of every pair, for every
// combination of parent orders below their node counts, the last parent
// fastest. Every index appears once, where it first arises.
std::vector<qmomkit::MultiIndex> chyqmom_layout_under_parents(const std::size_t dimensions,
                                                              const std::vector<std::pair<std::size_t, std::size_t>>& parents,
                                                              const std::vector<std::size_t>& chyqmom_dimensions)
{
    std::vector<qmomkit::MultiIndex> indices;
    const auto add = [&indices](const qmomkit::MultiIndex& index)
    {
        if (std::find(indices.begin(), indices.end(), index) == indices.end())
        {
            indices.push_back(index);
        }
    };
    const auto [first, first_count] = parents.front();
    for (std::size_t order = 0; order < 2 * first_count; ++order)
    {
        qmomkit::MultiIndex index(dimensions, 0);
        index[first] = order;
        add(index);
    }
    std::vector<qmomkit::MultiIndex> prefixes;
    for (std::size_t first_order = 0; first_order < first_count; ++first_order)
    {
        qmomkit::MultiIndex prefix(dimensions, 0);
        prefix[first] = first_order;
        if (parents.size() == 1)
        {
            prefixes.push_back(prefix);
            continue;
        }
        const auto [second, second_count] = parents[1];
        for (std::size_t second_order = 0; second_order < 2 * second_count; ++second_order)
        {
            qmomkit::MultiIndex index = prefix;
            index[second] = second_order;
            add(index);
        }
        for (std::size_t second_order = 0; second_order < second_count; ++second_order)
        {
            prefix[second] = second_order;
            prefixes.push_back(prefix);
        }
    }
    for (const qmomkit::MultiIndex& prefix : prefixes)
    {
        add(prefix);
        for (const std::size_t dimension : chyqmom_dimensions)
        {
            for (std::size_t order = 1; order <= 4; ++order)
            {
                qmomkit::MultiIndex index = prefix;
                index[dimension] = order;
                add(index);
            }
        }
        for (std::size_t a = 0; a < chyqmom_dimensions.size(); ++a)
        {
            for (std::size_t b = a + 1; b < chyqmom_dimensions.size(); ++b)
            {
                qmomkit::MultiIndex index = prefix;
                index[chyqmom_dimensions[a]] = 1;
                index[chyqmom_dimensions[b]] = 1;
                add(index);
            }
        }
    }
    return indices;
}

void test_chyqmom_layout_under_classical_coordinates_holds_every_parent_order()
{
    // Under classical coordinates, the layout holds the moments of the
    // classical coordinates as a classical hierarchy does and, at the first
    // chyqmom level, the moments of CHyQMOM for every combination of parent
    // orders below the node counts of the parents, the last parent fastest.
    // With one parent of node count 2 that is 4 + 2 * 9 moments for two
    // chyqmom coordinates and 4 + 2 * 15 for three, and with two such parents
    // 4 + 6 + 4 * 9 and 4 + 6 + 4 * 15.
    using qmomkit::QmomFamily;
    const QmomFamily classical = QmomFamily::classical;
    const QmomFamily chyqmom = QmomFamily::chyqmom;
    struct LayoutCase
    {
        std::vector<QmomFamily> families;
        std::vector<std::size_t> order;
        std::vector<std::pair<std::size_t, std::size_t>> parents;
        std::vector<std::size_t> chyqmom_dimensions;
        std::size_t size;
    };
    const std::vector<LayoutCase> cases{
        {{classical, chyqmom, chyqmom}, {0, 1, 2}, {{0, 2}}, {1, 2}, 22},
        {{classical, chyqmom, chyqmom}, {0, 2, 1}, {{0, 2}}, {2, 1}, 22},
        {{chyqmom, classical, chyqmom}, {1, 2, 0}, {{1, 2}}, {2, 0}, 22},
        {{classical, chyqmom, chyqmom, chyqmom}, {0, 1, 2, 3}, {{0, 2}}, {1, 2, 3}, 34},
        {{classical, chyqmom, chyqmom, chyqmom}, {0, 3, 1, 2}, {{0, 2}}, {3, 1, 2}, 34},
        {{classical, classical, chyqmom, chyqmom}, {0, 1, 2, 3}, {{0, 2}, {1, 2}}, {2, 3}, 46},
        {{classical, classical, chyqmom, chyqmom}, {1, 0, 3, 2}, {{1, 2}, {0, 2}}, {3, 2}, 46},
        {{classical, classical, chyqmom, chyqmom, chyqmom}, {0, 1, 2, 3, 4}, {{0, 2}, {1, 2}}, {2, 3, 4}, 70},
    };
    for (const LayoutCase& layout_case : cases)
    {
        const std::vector<std::size_t> node_counts(layout_case.families.size(), 2);
        const qmomkit::CqmomMomentLayout layout =
            qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy(node_counts, layout_case.order, families_of(layout_case.families)));
        const std::vector<qmomkit::MultiIndex> expected =
            chyqmom_layout_under_parents(layout_case.families.size(), layout_case.parents, layout_case.chyqmom_dimensions);
        assert(expected.size() == layout_case.size);
        assert(layout.required_indices == qmomkit::MultiIndexTable(expected));
    }
}

void test_chyqmom_root_layout_under_a_classical_parent_conditions_the_chyqmom_moments()
{
    // The root branch of a classical parent of node count 2 before two chyqmom
    // coordinates inverts the parent's moments of orders 0 to 3 and solves for
    // its children with the ten moments of CHyQMOM as right-hand-side columns,
    // for each number of nodes it can return. The layout of the children holds
    // the ten moments in branch-local order and conditions no children of its
    // own. The cases are held at the index of their parent node count, with
    // empty entries for counts that cannot occur. Adaptive mode builds the
    // cases of one and of two parent nodes, and fixed mode only that of two.
    using qmomkit::QmomFamily;
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(
        qmomkit::PhaseSpaceHierarchy({2, 2, 2}, {0, 1, 2}, families_of({QmomFamily::classical, QmomFamily::chyqmom, QmomFamily::chyqmom})));
    const std::vector<qmomkit::MultiIndex> ten{{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 1}};
    for (const bool adaptive : {true, false})
    {
        const std::shared_ptr<const qmomkit::internal::PreparedCqmomMetadata> metadata =
            qmomkit::internal::create_prepared_cqmom_metadata(layout, adaptive);
        const qmomkit::internal::BranchMomentLayout& root = *metadata->root_branch_layout;
        assert(root.extents == (std::vector<std::size_t>{4, 5, 5}));
        assert(root.indices == chyqmom_layout_under_parents(3, {{0, 2}}, {1, 2}));
        assert(root.wheeler_offsets == (std::vector<std::size_t>{0, 1, 2, 3}));
        std::vector<std::size_t> built_cases;
        for (const qmomkit::internal::BranchMomentChildLayout& child_case : root.child_layouts_by_parent_node_count)
        {
            if (child_case.rhs_columns.empty())
            {
                assert(child_case.parent_node_count == 0 && !child_case.child_layout);
                continue;
            }
            built_cases.push_back(child_case.parent_node_count);
            assert(child_case.rhs_columns.size() == ten.size());
            for (std::size_t column = 0; column < ten.size(); ++column)
            {
                assert(child_case.rhs_columns[column].child_index == ten[column]);
                assert(child_case.rhs_columns[column].parent_offsets_by_order.size() == child_case.parent_node_count);
            }
            const qmomkit::internal::BranchMomentLayout& child = *child_case.child_layout;
            assert(child.extents == (std::vector<std::size_t>{5, 5}));
            assert(child.indices == ten);
            assert(child.wheeler_offsets == (std::vector<std::size_t>{0, 1, 2, 3, 4}));
            assert(child.child_layouts_by_parent_node_count.empty());
        }
        assert(built_cases == (adaptive ? std::vector<std::size_t>{1, 2} : std::vector<std::size_t>{2}));
    }
}

qmomkit::PhaseSpaceHierarchy chyqmom_hierarchy(const std::vector<std::size_t>& order = {0, 1})
{
    return qmomkit::PhaseSpaceHierarchy({2, 2}, order, families_of({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom}));
}

std::vector<double> chyqmom_block_moments(const std::vector<std::size_t>& extents)
{
    return raw_moments_from_terminal_quadrature({{-1.0, -0.5, 0.5, 2.0}, {0.5, -1.5, 1.0, 0.25}}, {0.25, 0.25, 0.25, 0.25}, extents);
}

void test_chyqmom_block_requires_adaptive_node_counts()
{
    // A branch of a chyqmom coordinate holds one to three nodes, which fixed
    // node counts cannot store, so fixed mode is invalid input before any
    // reconstruction.
    const qmomkit::PhaseSpaceHierarchy hierarchy = chyqmom_hierarchy();
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, chyqmom_block_moments(extents)}, {}, qmomkit::WheelerOptions{false}));
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(result.message == "The chyqmom family requires adaptive node counts.");
}

void test_chyqmom_coordinates_take_no_abscissa_bounds()
{
    // Bounds on either chyqmom coordinate are invalid input before any
    // reconstruction.
    const qmomkit::PhaseSpaceHierarchy hierarchy = chyqmom_hierarchy();
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const qmomkit::AbscissaBounds bounds{-2.0, 3.0};
    for (const qmomkit::CqmomAbscissaBounds& support :
         {qmomkit::CqmomAbscissaBounds{bounds, std::nullopt}, qmomkit::CqmomAbscissaBounds{std::nullopt, bounds}})
    {
        const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, chyqmom_block_moments(extents)}, {}, qmomkit::WheelerOptions{true},
                                qmomkit::CqmomDiagnosticLevel::none, qmomkit::VandermondeSolver::automatic, support));
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
        assert(result.message == "The chyqmom family takes no abscissa bounds.");
    }
}

void test_recursive_adaptive_reduces_roundoff_deterministic_hyperbolic_branch()
{
    // The rule of test_recursive_adaptive_reduces_roundoff_deterministic_mixed_affine_branch
    // with phase-space dimension 1 hyperbolic. The branch of dimension 1 at
    // path {0, 0} holds a single point, so its conditional moments lie on the
    // boundary up to the rounding of the conditional solve. With the scale of
    // its coordinate in the rounding test, HyQMOM reduces the branch to one
    // node.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2, 2}, {0, 2, 1, 3},
                                                 families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic,
                                                              qmomkit::QmomFamily::classical, qmomkit::QmomFamily::classical}));
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<double> weights{0.45 * 0.3, 0.45 * 0.7, 0.55 * 0.3, 0.55 * 0.7};
    const std::vector<std::vector<double>> abscissas{{-0.5, -0.5, 1.0, 1.0}, {0.0, 0.0, 3.0, 3.0}, {-1.0, 2.0, -1.0, 2.0}, {-0.5, 1.0, -3.5, -2.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed));
    assert(result.ok());
    bool found_branch = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : result.diagnostics)
    {
        if (diagnostics.conditioning_level == 2 && diagnostics.path == qmomkit::ConditioningPath({0, 0}))
        {
            found_branch = true;
            assert(diagnostics.phase_space_dimension == 1);
            assert(diagnostics.requested_node_count == 3);
            assert(diagnostics.actual_node_count == 1);
            assert(diagnostics.adaptive_node_count_reduced);
        }
    }
    assert(found_branch);
}

// The adaptive reconstruction of the moments of weighted points, with detailed
// diagnostics and the active branch counts recorded, constrained by the given
// active branch counts if there are any, within the given abscissa bounds, and
// with growth of the branches if allowed.
qmomkit::internal::RecursiveQuadratureResult
adaptive_reconstruction(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<std::vector<double>>& abscissas,
                        const std::vector<double>& weights, std::vector<qmomkit::CqmomActiveBranchCount> active_branch_counts = {},
                        const qmomkit::CqmomAbscissaBounds& coordinate_support = {}, const bool allow_growth = false)
{
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::automatic, coordinate_support);
    request.record_active_branch_counts = true;
    request.active_branch_counts = std::move(active_branch_counts);
    request.allow_active_branch_count_growth = allow_growth;
    return qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
}

// A generalized y with n = 1 and N_G = 3 under x at -1 and 1. Where x = -1, y
// lies at +-2^-24, so its conditional variance 2^-48 lies below the rounding
// bound 100 eps m_0 s^2 of conditional moments at the coordinate scale
// s = sqrt(2.5) of y, but far above the rounding bound of the same moments
// taken as data. Where x = 1, y lies at 1 and 3. The continuation of y is
// normal unless given, with abscissa bounds if given.
qmomkit::internal::RecursiveQuadratureResult
rounding_at_the_coordinate_scale(const qmomkit::GeneralizedContinuation continuation = qmomkit::GeneralizedContinuation::normal,
                                 const qmomkit::CqmomAbscissaBounds& coordinate_support = {})
{
    const double small = std::ldexp(1.0, -24);
    return adaptive_reconstruction(generalized_last_hierarchy(1, 3, continuation), {{-1.0, -1.0, 1.0, 1.0}, {-small, small, 1.0, 3.0}},
                                   {0.25, 0.25, 0.25, 0.25}, {}, coordinate_support);
}

// A generalized y with n = 2 and N_G = 5 under x at -1 and 1. Where x = -1, y
// lies at 0 with weight 0.5 and at 1 and 2 with weight 5e-13 each, so the
// two-node rule of y has a weight below rmin and the adaptive selection keeps
// one base node. Where x = 1, y lies at 0, 1 and 2.
qmomkit::internal::RecursiveQuadratureResult small_weight_base_reduction(std::vector<qmomkit::CqmomActiveBranchCount> active_branch_counts = {},
                                                                         const bool allow_growth = false)
{
    return adaptive_reconstruction(generalized_last_hierarchy(2, 5), {{-1.0, -1.0, -1.0, 1.0, 1.0, 1.0}, {0.0, 1.0, 2.0, 0.0, 1.0, 2.0}},
                                   {0.5, 5.0e-13, 5.0e-13, 0.2, 0.15, 0.15}, std::move(active_branch_counts), {}, allow_growth);
}

// The number of terminal nodes of a two-dimensional quadrature under each node
// of its root.
std::vector<std::size_t> terminal_counts_by_root_node(const qmomkit::internal::RecursiveQuadrature& quadrature, const std::size_t root_nodes)
{
    std::vector<std::size_t> counts(root_nodes, 0);
    for (std::size_t terminal = 0; terminal < quadrature.terminal_paths().size(); ++terminal)
    {
        ++counts[quadrature.terminal_paths()[terminal].node_index_at_level(0)];
    }
    return counts;
}

void test_generalized_branch_inverts_at_its_coordinate_scale()
{
    // At its coordinate scale, the branch where x = -1 lies on the boundary and
    // holds the one-node rule, while the branch where x = 1 holds N_G = 3
    // nodes. The same holds with the gamma continuation on bounds below the
    // points, which goes through the bounded reconstruction.
    const qmomkit::internal::RecursiveQuadratureResult result = rounding_at_the_coordinate_scale();
    assert(result.ok());
    assert(terminal_counts_by_root_node(result.quadrature, 2) == std::vector<std::size_t>({1, 3}));

    const qmomkit::internal::RecursiveQuadratureResult bounded = rounding_at_the_coordinate_scale(
        qmomkit::GeneralizedContinuation::gamma, {std::nullopt, qmomkit::AbscissaBounds{-1.0, std::numeric_limits<double>::max()}});
    assert(bounded.ok());
    assert(terminal_counts_by_root_node(bounded.quadrature, 2) == std::vector<std::size_t>({1, 3}));
}

void test_one_dimensional_generalized_hierarchy_returns_the_quadrature_of_compute_qmom()
{
    // The root of a hierarchy inverts given moments at coordinate scale zero,
    // so a one-dimensional generalized hierarchy returns the GQMOM quadrature
    // of compute_qmom for the same settings, bit for bit, in fixed and in
    // adaptive mode. The cases are the normal continuation, gamma on given
    // bounds, and lognormal and beta on their default supports.
    struct Case
    {
        qmomkit::GeneralizedOptions generalized;
        std::optional<qmomkit::AbscissaBounds> bounds;
        std::vector<double> points;
    };
    const std::vector<double> positive{0.25, 0.5, 1.0, 2.75, 4.0};
    const std::vector<Case> cases{
        {{7, qmomkit::GeneralizedContinuation::normal, 1.0}, std::nullopt, {-1.25, 0.5, 1.0, 2.75, 4.0}},
        {{7, qmomkit::GeneralizedContinuation::gamma, 1.0}, qmomkit::AbscissaBounds{0.125, std::numeric_limits<double>::max()}, positive},
        {{7, qmomkit::GeneralizedContinuation::lognormal, 1.0}, std::nullopt, positive},
        {{7, qmomkit::GeneralizedContinuation::beta, 1.0}, std::nullopt, {0.125, 0.25, 0.5, 0.75, 0.875}}};
    for (const Case& test_case : cases)
    {
        qmomkit::HierarchyFamilies families = families_of({qmomkit::QmomFamily::generalized});
        families.coordinates[0].generalized_options = test_case.generalized;
        const qmomkit::PhaseSpaceHierarchy hierarchy({3}, {0}, families);
        const std::vector<std::size_t> extents = hierarchy.moment_extents();
        const std::vector<double> moments = raw_moments_from_terminal_quadrature({test_case.points}, {0.2, 0.3, 0.1, 0.25, 0.15}, extents);
        const qmomkit::CqmomAbscissaBounds support =
            test_case.bounds.has_value() ? qmomkit::CqmomAbscissaBounds{test_case.bounds} : qmomkit::CqmomAbscissaBounds{};
        for (const bool adaptive : {false, true})
        {
            const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
                moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{adaptive}, qmomkit::CqmomDiagnosticLevel::none,
                                    qmomkit::VandermondeSolver::automatic, support));
            const qmomkit::QmomResult expected =
                qmomkit::compute_qmom(qmomkit::QmomCase{qmomkit::MomentSet(moments), 3, qmomkit::QmomOptions{adaptive}, test_case.bounds,
                                                        qmomkit::QmomFamily::generalized, test_case.generalized});
            assert(result.ok() && expected.ok() && expected.weights.size() == 7);
            assert(result.quadrature.weights() == expected.weights);
            assert(result.quadrature.abscissas()[0] == expected.abscissas);
        }
    }
}

void test_generalized_branch_reports_its_abscissa_bounds()
{
    // A generalized branch reports the abscissa bounds of its coordinate, as a
    // classical branch does, and no bounds on the default support of its
    // continuation, which is the same interval here. The candidate fields
    // describe the classical bounded selection and keep their defaults.
    const qmomkit::AbscissaBounds support{0.0, std::numeric_limits<double>::max()};
    const auto reconstruction = [](const qmomkit::CqmomAbscissaBounds& bounds)
    {
        return adaptive_reconstruction(generalized_last_hierarchy(1, 3, qmomkit::GeneralizedContinuation::gamma),
                                       {{-1.0, -1.0, 1.0, 1.0}, {1.0, 3.0, 2.0, 5.0}}, {0.25, 0.25, 0.25, 0.25}, {}, bounds);
    };
    const qmomkit::internal::RecursiveQuadratureResult given = reconstruction({std::nullopt, support});
    const qmomkit::internal::RecursiveQuadratureResult default_support = reconstruction({});
    assert(given.ok() && default_support.ok());
    std::size_t branches = 0;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : given.diagnostics)
    {
        if (diagnostics.conditioning_level == 1)
        {
            ++branches;
            assert(diagnostics.bounded_support_checked && diagnostics.bounded_support_interval_present);
            assert(diagnostics.bounded_support_interval.lower == support.lower && diagnostics.bounded_support_interval.upper == support.upper);
            assert(!diagnostics.bounded_previous_active_node_count.has_value() && diagnostics.bounded_candidate_node_count == 0);
            assert(diagnostics.bounded_candidate_attempt_type.empty() && diagnostics.bounded_accepted_fallback_node_count == 0);
            assert(diagnostics.bounded_returned_nodes.empty() && diagnostics.bounded_returned_weights.empty());
        }
    }
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : default_support.diagnostics)
    {
        if (diagnostics.conditioning_level == 1)
        {
            ++branches;
            assert(!diagnostics.bounded_support_checked && !diagnostics.bounded_support_interval_present);
        }
    }
    assert(branches == 4);
}

void test_fixed_generalized_branch_on_the_boundary_fails()
{
    // Fixed mode holds N_G = 6 nodes in every branch of a generalized y with
    // n = 2. Where x = -1, y lies at exactly two points, so the moments of
    // that branch lie on the boundary of moment space and fixed mode fails
    // there, as for a hyperbolic branch. Adaptive mode holds the two points in
    // that branch and, where x = 1, the GQMOM rule that compute_qmom gives for
    // the four points of y.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_last_hierarchy(2, 6);
    const std::vector<double> child_points{-1.0, 0.25, 1.0, 2.5};
    const std::vector<double> child_weights{0.1, 0.15, 0.15, 0.1};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 1.0, 1.0, 1.0, 1.0}, {-0.5, 1.5, -1.0, 0.25, 1.0, 2.5}};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.15, 0.15, 0.1};
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const auto reconstruction = [&hierarchy, &extents, &moments](const bool adaptive)
    {
        return qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{adaptive}, qmomkit::CqmomDiagnosticLevel::detailed));
    };

    const qmomkit::internal::RecursiveQuadratureResult fixed = reconstruction(false);
    assert(fixed.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
    assert(fixed.message == "The moments of a fixed generalized branch lie on the boundary of moment space, where its quadrature cannot be "
                            "continued to the generalized node count.");
    bool found_branch = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : fixed.diagnostics)
    {
        if (diagnostics.conditioning_level == 1 && diagnostics.path == qmomkit::ConditioningPath({0}))
        {
            found_branch = true;
            assert(diagnostics.wheeler_status == qmomkit::QuadratureStatus::not_realizable);
        }
    }
    assert(found_branch);

    const qmomkit::internal::RecursiveQuadratureResult adaptive = reconstruction(true);
    assert(adaptive.ok());
    assert(terminal_counts_by_root_node(adaptive.quadrature, 2) == std::vector<std::size_t>({2, 6}));
    const std::vector<double>& terminal_weights = adaptive.quadrature.weights();
    const std::vector<double>& terminal_y = adaptive.quadrature.abscissas()[1];
    assert_near(terminal_y[0], -0.5, 1.0e-12 * 2.5);
    assert_near(terminal_y[1], 1.5, 1.0e-12 * 2.5);
    assert_near(terminal_weights[0], 0.2, 1.0e-12);
    assert_near(terminal_weights[1], 0.3, 1.0e-12);

    std::vector<double> child_moments(5, 0.0);
    for (std::size_t order = 0; order < child_moments.size(); ++order)
    {
        for (std::size_t point = 0; point < child_points.size(); ++point)
        {
            child_moments[order] += child_weights[point] * std::pow(child_points[point], static_cast<int>(order));
        }
    }
    qmomkit::QmomCase child_case{qmomkit::MomentSet(child_moments), 2};
    child_case.family = qmomkit::QmomFamily::generalized;
    child_case.generalized_options = {6, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::QmomResult expected = qmomkit::compute_qmom(child_case);
    assert(expected.ok() && expected.weights.size() == 6);
    for (std::size_t node = 0; node < 6; ++node)
    {
        assert_near(terminal_y[2 + node], expected.abscissas[node], 1.0e-12 * 2.5);
        assert_near(terminal_weights[2 + node], expected.weights[node], 1.0e-12);
    }
}

void test_generalized_branch_is_reduced_unless_it_holds_the_rule_of_its_requested_base()
{
    // A generalized branch requests base node count n and up to N_G nodes. It
    // is reduced when it holds the classical rule, as where x = -1 at the
    // coordinate scale, or a rule continued from fewer base nodes, as where
    // x = -1 with the small weight. The branches where x = 1 hold the rules of
    // their requested base node counts.
    struct Expected
    {
        std::size_t requested;
        std::size_t actual;
        bool reduced;
    };
    const auto check = [](const qmomkit::internal::RecursiveQuadratureResult& result, const std::vector<Expected>& expected)
    {
        assert(result.ok());
        std::size_t branch = 0;
        for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : result.diagnostics)
        {
            if (diagnostics.conditioning_level == 1)
            {
                assert(branch < expected.size());
                assert(diagnostics.requested_node_count == expected[branch].requested);
                assert(diagnostics.actual_node_count == expected[branch].actual);
                assert(diagnostics.adaptive_node_count_reduced == expected[branch].reduced);
                ++branch;
            }
        }
        assert(branch == expected.size());
    };
    check(rounding_at_the_coordinate_scale(), {{3, 1, true}, {3, 3, false}});
    check(small_weight_base_reduction(), {{5, 5, true}, {5, 5, false}});
}

void test_normal_generalized_coordinate_takes_no_abscissa_bounds()
{
    // As for QMOM, bounds on a generalized coordinate with the normal
    // continuation are invalid input before any reconstruction.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_last_hierarchy(1, 3);
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<double> moments =
        raw_moments_from_terminal_quadrature({{-1.0, -1.0, 1.0, 1.0}, {0.0, 1.0, 1.0, 3.0}}, {0.25, 0.25, 0.25, 0.25}, extents);
    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::none,
                            qmomkit::VandermondeSolver::automatic, qmomkit::CqmomAbscissaBounds{std::nullopt, qmomkit::AbscissaBounds{-2.0, 3.0}}));
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
    assert(result.message == "The normal continuation of the generalized QMOM family takes no abscissa bounds.");
}

void test_generalized_branch_requests_its_recorded_base_node_count()
{
    // Unconstrained, the branch where x = 1 continues the rule of n = 2 base
    // nodes. With its record set to base node count 1, it requests one base node
    // and continues that rule to N_G = 5 nodes.
    const qmomkit::internal::RecursiveQuadratureResult unconstrained = small_weight_base_reduction();
    assert(unconstrained.ok() && unconstrained.active_branch_counts.size() == 3);
    assert(unconstrained.active_branch_counts[2].base_node_count == 2);

    std::vector<qmomkit::CqmomActiveBranchCount> counts = unconstrained.active_branch_counts;
    counts[2].base_node_count = 1;
    const qmomkit::internal::RecursiveQuadratureResult constrained = small_weight_base_reduction(counts);
    assert(constrained.ok() && constrained.active_branch_counts.size() == 3);
    assert(constrained.active_branch_counts[2].active_node_count == 5 && constrained.active_branch_counts[2].base_node_count == 1);
}

void test_generalized_branch_grows_one_base_node_at_a_time()
{
    // A generalized y with n = 3 and N_G = 7 lies at four points in each
    // branch, so without records both branches rest on base node count 3.
    // Where growth is allowed, a branch recorded with base node count 1 grows
    // to 2, not to 3, and one recorded with 2 grows to 3.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_last_hierarchy(3, 7);
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0}, {-1.0, 0.0, 1.0, 2.5, -0.5, 0.5, 1.5, 3.0}};
    const std::vector<double> weights{0.1, 0.15, 0.15, 0.1, 0.1, 0.15, 0.15, 0.1};
    const qmomkit::internal::RecursiveQuadratureResult unconstrained = adaptive_reconstruction(hierarchy, abscissas, weights);
    assert(unconstrained.ok() && unconstrained.active_branch_counts.size() == 3);
    assert(unconstrained.active_branch_counts[2].active_node_count == 7 && unconstrained.active_branch_counts[2].base_node_count == 3);

    for (const std::size_t recorded_base_node_count : {std::size_t{1}, std::size_t{2}})
    {
        std::vector<qmomkit::CqmomActiveBranchCount> counts = unconstrained.active_branch_counts;
        counts[2].base_node_count = recorded_base_node_count;
        const qmomkit::internal::RecursiveQuadratureResult grown = adaptive_reconstruction(hierarchy, abscissas, weights, counts, {}, true);
        assert(grown.ok() && grown.active_branch_counts.size() == 3);
        assert(grown.active_branch_counts[2].active_node_count == 7);
        assert(grown.active_branch_counts[2].base_node_count == recorded_base_node_count + 1);
    }
}

void test_generalized_branch_keeps_its_reconstruction_when_growth_fails()
{
    // Where x = -1, the small weight leaves y one base node, continued to
    // N_G = 5 nodes. With growth allowed, the trial at base node count 2 fails,
    // and the branch keeps its reconstruction from one base node.
    const qmomkit::internal::RecursiveQuadratureResult recorded = small_weight_base_reduction();
    assert(recorded.ok() && recorded.active_branch_counts.size() == 3);
    const qmomkit::internal::RecursiveQuadratureResult grown = small_weight_base_reduction(recorded.active_branch_counts, true);
    assert(grown.ok() && grown.active_branch_counts.size() == 3);
    assert(grown.active_branch_counts[1].active_node_count == 5 && grown.active_branch_counts[1].base_node_count == 1);
}

void test_recursive_adaptive_validates_the_base_node_counts_of_generalized_records()
{
    // The record of a generalized branch needs a base node count from 1 to
    // n = 2, and either N_G = 5 nodes or the classical rule of its base node
    // count.
    const qmomkit::internal::RecursiveQuadratureResult recorded = small_weight_base_reduction();
    assert(recorded.ok() && recorded.active_branch_counts.size() == 3);
    const auto with_branch_record = [&recorded](const std::size_t active_node_count, const std::size_t base_node_count)
    {
        std::vector<qmomkit::CqmomActiveBranchCount> counts = recorded.active_branch_counts;
        counts[2].active_node_count = active_node_count;
        counts[2].base_node_count = base_node_count;
        return small_weight_base_reduction(counts);
    };
    const std::string message = "CQMOM active branch count metadata of a generalized coordinate has an invalid base node count.";
    for (const std::pair<std::size_t, std::size_t>& invalid : {std::pair<std::size_t, std::size_t>{5, 0}, {5, 3}, {3, 2}})
    {
        const qmomkit::internal::RecursiveQuadratureResult result = with_branch_record(invalid.first, invalid.second);
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
        assert(result.message == message);
    }
    assert(with_branch_record(2, 2).ok());
}

void test_generalized_options_of_classical_coordinates_are_accepted()
{
    // A classical coordinate ignores the settings of the generalized family, as
    // QmomCase does, so settings that a generalized coordinate would refuse, a
    // node count not above its own and an infinite nu, do not reject it.
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].generalized_options = {1, qmomkit::GeneralizedContinuation::normal, std::numeric_limits<double>::infinity()};
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3}, {0, 1}, families);

    assert(hierarchy.families().coordinates.empty());
    assert(hierarchy.maximum_node_counts() == std::vector<std::size_t>({2, 3}));
}

void test_hierarchy_with_families_validates_node_counts_and_conditioning_order()
{
    const qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    assert_throws_invalid_argument([&families] { (void)qmomkit::PhaseSpaceHierarchy({2, 0}, {0, 1}, families); });
    assert_throws_invalid_argument_with_message([&families] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 0}, families); },
                                                "Conditioning order must not contain duplicate dimensions.");
    assert_throws_invalid_argument_with_message([&families] { (void)qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 2}, families); },
                                                "Conditioning order contains an out-of-range dimension.");
}

void test_same_hierarchy_compares_node_counts_and_conditioning_order()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3}, {0, 1});

    assert(qmomkit::internal::same_hierarchy(hierarchy, qmomkit::PhaseSpaceHierarchy({2, 3}, {0, 1})));
    assert(!qmomkit::internal::same_hierarchy(hierarchy, qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1})));
    assert(!qmomkit::internal::same_hierarchy(hierarchy, qmomkit::PhaseSpaceHierarchy({2, 3}, {1, 0})));
}

void test_invalid_index_inputs()
{
    assert_throws_invalid_argument([] { (void)qmomkit::flatten_multi_index({0}, {2, 3}); });
    assert_throws_out_of_range([] { (void)qmomkit::flatten_multi_index({2, 0}, {2, 3}); });
    assert_throws_out_of_range([] { (void)qmomkit::unflatten_multi_index(6, {2, 3}); });
    assert_throws_invalid_argument([] { (void)qmomkit::product_extents({std::numeric_limits<std::size_t>::max(), std::size_t{2}}); });
    assert_throws_invalid_argument([] { (void)qmomkit::flatten_multi_index({0, 0}, {std::numeric_limits<std::size_t>::max(), std::size_t{2}}); });
    assert_throws_invalid_argument([] { (void)qmomkit::PhaseSpaceHierarchy({std::numeric_limits<std::size_t>::max()}).moment_extents(); });

    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 3});
    assert_throws_invalid_argument([&hierarchy] { (void)hierarchy.flatten_node_index({0}); });
    assert_throws_out_of_range([&hierarchy] { (void)hierarchy.flatten_node_index({0, 3}); });
    assert_throws_out_of_range([&hierarchy] { (void)hierarchy.unflatten_node_index(6); });

    qmomkit::internal::RecursiveQuadrature quadrature(hierarchy);
    assert_throws_out_of_range([&quadrature] { (void)quadrature.abscissa(2, {0, 0}); });
    assert_throws_out_of_range([&quadrature] { quadrature.set_abscissa(2, {0, 0}, 0.0); });
    assert_throws_invalid_argument([&hierarchy] { (void)qmomkit::internal::RecursiveQuadrature(hierarchy, {1.0}, {{0.0}}); });
    assert_throws_invalid_argument([&hierarchy] { (void)qmomkit::recursive_path_to_node_index(hierarchy, qmomkit::ConditioningPath({1})); });
    assert_throws_out_of_range([&hierarchy] { (void)qmomkit::ConditioningPath({3, 0}).phase_space_node_index(hierarchy); });
}

void test_recursive_failure_diagnostics_identify_failing_branch()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<double> parent_abscissas{-1.0, 1.0};
    const std::vector<double> parent_weights{0.5, 0.5};
    const std::vector<std::size_t> extents{4, 4};
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    const std::vector<std::vector<double>> conditional_moments{{1.0, 0.0, 1.0, 0.0}, {1.0, 0.0, -1.0, 0.0}};
    for (std::size_t flat_index = 0; flat_index < moments.size(); ++flat_index)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_index, extents);
        for (std::size_t parent_node = 0; parent_node < parent_abscissas.size(); ++parent_node)
        {
            moments[flat_index] += parent_weights[parent_node] * std::pow(parent_abscissas[parent_node], static_cast<int>(moment_index[0])) *
                                   conditional_moments[parent_node][moment_index[1]];
        }
    }

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}));

    assert(!result.ok());
    assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
    assert(result.failed_conditioning_level == 1);
    assert(result.failed_path == qmomkit::ConditioningPath({1}));
    assert(!result.diagnostics.empty());
    assert(result.diagnostics.back().path == qmomkit::ConditioningPath({1}));
    assert(result.diagnostics.back().conditioning_level == 1);
    assert(result.diagnostics.back().wheeler_status == qmomkit::QuadratureStatus::not_realizable);
}

void test_recursive_dense_and_bp_equivalence_fixed()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest bp_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::bjorck_pereyra);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult bp = qmomkit::internal::compute_recursive_quadrature_from_moment_data(bp_request);

    assert_recursive_results_equivalent(bp, dense, 1.0e-9);
    assert(bp.ok());
    assert(!bp.diagnostics.empty());
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : bp.diagnostics)
    {
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::bjorck_pereyra);
            assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::bjorck_pereyra);
        }
    }
}

void test_recursive_dense_and_pivoted_qr_equivalence_fixed()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest qr_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::pivoted_qr);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult qr = qmomkit::internal::compute_recursive_quadrature_from_moment_data(qr_request);

    assert_recursive_results_equivalent(qr, dense, 1.0e-9);
    assert(qr.ok());
    assert(!qr.diagnostics.empty());
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : qr.diagnostics)
    {
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::pivoted_qr);
            assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::pivoted_qr);
        }
    }
}

void test_recursive_dense_and_svd_equivalence_fixed()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest svd_request = moment_data_request(
        hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::svd);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult svd = qmomkit::internal::compute_recursive_quadrature_from_moment_data(svd_request);

    assert_recursive_results_equivalent(svd, dense, 1.0e-9);
    assert(svd.ok());
    assert(!svd.diagnostics.empty());
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : svd.diagnostics)
    {
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::svd);
            assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::svd);
        }
    }
}

void test_recursive_dense_and_moore_penrose_equivalence_fixed()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense);
    qmomkit::ConditionalMomentOptions conditional_options;
    conditional_options.moore_penrose_rcond = 1.0e-14;
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest moore_penrose_request =
        moment_data_request(hierarchy, {extents, moments}, conditional_options, qmomkit::WheelerOptions{false},
                            qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::moore_penrose);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult moore_penrose =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data(moore_penrose_request);

    assert_recursive_results_equivalent(moore_penrose, dense, 1.0e-9);
    assert(moore_penrose.ok());
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : moore_penrose.diagnostics)
    {
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::moore_penrose);
            assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::moore_penrose);
        }
    }
}

void test_recursive_moore_penrose_rcond_changes_conditional_reconstruction()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 1});
    const std::vector<std::size_t> extents{4, 2};
    const std::vector<std::vector<double>> abscissas{{0.0, 1.0}, {0.0, 2.0}};
    const std::vector<double> weights{1.0, 1.0};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    qmomkit::ConditionalMomentOptions low_options;
    low_options.moore_penrose_rcond = 0.1;
    qmomkit::ConditionalMomentOptions high_options = low_options;
    high_options.moore_penrose_rcond = 0.5;
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest low_request =
        moment_data_request(hierarchy, {extents, moments}, low_options, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::moore_penrose);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest high_request =
        moment_data_request(hierarchy, {extents, moments}, high_options, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::moore_penrose);

    const qmomkit::internal::RecursiveQuadratureResult low = qmomkit::internal::compute_recursive_quadrature_from_moment_data(low_request);
    const qmomkit::internal::RecursiveQuadratureResult high = qmomkit::internal::compute_recursive_quadrature_from_moment_data(high_request);

    // The root conditional system is solved with the parent nodes divided by
    // s = 2, so the truncated system is V = [[1, 1], [0, 1/2]] with
    // right-hand side [[2, 2], [1/2, 1]]. Its singular-value ratio is
    // (9 - sqrt(65)) / 4, so rcond = 0.1 retains both directions and
    // rcond = 0.5 retains only the larger direction. That direction is (1, t)
    // with t = (1 + sqrt(65)) / 8 and squared singular value 1 + t; projecting
    // V^T times the right-hand side onto it gives the retained solution.
    const double t = (1.0 + std::sqrt(65.0)) / 8.0;
    const double retained_weight = (2.0 + 2.25 * t) / ((1.0 + t) * (1.0 + t * t));
    const double retained_abscissa = (2.0 + 2.5 * t) / (2.0 + 2.25 * t);

    assert(low.ok());
    assert(high.ok());
    assert_near(low.quadrature.weight({0, 0}), 1.0, 1.0e-12);
    assert_near(low.quadrature.weight({1, 0}), 1.0, 1.0e-12);
    assert_near(high.quadrature.weight({0, 0}), retained_weight, 1.0e-12);
    assert_near(high.quadrature.weight({1, 0}), t * retained_weight, 1.0e-12);
    assert_near(high.quadrature.abscissa(1, {0, 0}), retained_abscissa, 1.0e-12);
    assert_near(high.quadrature.abscissa(1, {1, 0}), retained_abscissa, 1.0e-12);

    assert(!low.diagnostics.empty());
    assert(!high.diagnostics.empty());
    assert(low.diagnostics.front().conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::moore_penrose);
    assert(high.diagnostics.front().conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::moore_penrose);
}

void test_coordinate_scales_fall_back_from_rms_to_mean_to_one()
{
    // With two nodes per coordinate the second marginal moments are required,
    // so each scale is the RMS sqrt(m2 / m0) of its coordinate.
    const qmomkit::PhaseSpaceHierarchy two_nodes({2, 2});
    const std::vector<std::size_t> two_node_extents{4, 4};
    const std::vector<double> rms_scales = qmomkit::internal::cqmom_coordinate_scales(qmomkit::extract_cqmom_moments(
        {two_node_extents, raw_moments_from_terminal_quadrature({{1.0, 3.0}, {-2.0, 2.0}}, {0.5, 0.5}, two_node_extents)},
        qmomkit::create_cqmom_moment_layout(two_nodes)));
    assert(rms_scales.size() == 2);
    assert_near(rms_scales[0], std::sqrt(5.0), 1.0e-15);
    assert_near(rms_scales[1], 2.0, 1.0e-15);

    // One node per coordinate requires no second moment, so the scale falls
    // back to |m1| / m0, and to one where the mean is zero.
    const qmomkit::PhaseSpaceHierarchy one_node({1, 1});
    const std::vector<std::size_t> one_node_extents{2, 2};
    const std::vector<double> fallback_scales = qmomkit::internal::cqmom_coordinate_scales(
        qmomkit::extract_cqmom_moments({one_node_extents, raw_moments_from_terminal_quadrature({{-3.0}, {0.0}}, {2.0}, one_node_extents)},
                                       qmomkit::create_cqmom_moment_layout(one_node)));
    assert(fallback_scales.size() == 2);
    assert_near(fallback_scales[0], 3.0, 1.0e-15);
    assert(fallback_scales[1] == 1.0);
}

void test_recursive_bp_success_independent_of_diagnostic_level()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    std::vector<qmomkit::internal::RecursiveQuadratureResult> results;
    for (const qmomkit::CqmomDiagnosticLevel level : diagnostic_levels())
    {
        results.push_back(qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
            hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, level, qmomkit::VandermondeSolver::bjorck_pereyra)));
    }

    assert(results.front().ok());
    for (const qmomkit::internal::RecursiveQuadratureResult& result : results)
    {
        assert_recursive_numerics_equivalent(result, results.front(), 1.0e-9);
    }
    assert(results[0].diagnostics.empty());
    for (std::size_t i = 1; i < results.size(); ++i)
    {
        assert(!results[i].diagnostics.empty());
        for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : results[i].diagnostics)
        {
            if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
            {
                assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::bjorck_pereyra);
            }
        }
    }
}

void test_recursive_automatic_uses_plain_bp_for_small_branches()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.08, 0.12, 0.56, 0.24};
    const std::vector<std::vector<double>> abscissas{{-2.0, 1.0, -0.5, 2.25}, {-1.5, -1.5, 1.0, 1.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::dense);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest automatic_request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, qmomkit::CqmomDiagnosticLevel::detailed,
                            qmomkit::VandermondeSolver::automatic);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult automatic =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data(automatic_request);

    assert_recursive_results_equivalent(automatic, dense, 1.0e-12);
    assert(automatic.ok());
    assert(!automatic.diagnostics.empty());
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : automatic.diagnostics)
    {
        if (diagnostics.conditioning_level + 1 < hierarchy.number_of_dimensions())
        {
            assert(diagnostics.conditional_vandermonde_requested_solver == qmomkit::VandermondeSolver::automatic);
            assert(diagnostics.conditional_vandermonde_selected_solver == qmomkit::VandermondeSolver::bjorck_pereyra);
        }
    }
}

void test_recursive_automatic_independent_of_diagnostic_level()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {1, 0});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<double> weights{0.08, 0.12, 0.56, 0.24};
    const std::vector<std::vector<double>> abscissas{{-2.0, 1.0, -0.5, 2.25}, {-1.5, -1.5, 1.0, 1.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);

    std::vector<qmomkit::internal::RecursiveQuadratureResult> results;
    for (const qmomkit::CqmomDiagnosticLevel level : diagnostic_levels())
    {
        results.push_back(qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, level, qmomkit::VandermondeSolver::automatic)));
    }

    assert(results.front().ok());
    for (const qmomkit::internal::RecursiveQuadratureResult& result : results)
    {
        assert_recursive_numerics_equivalent(result, results.front(), 1.0e-12);
    }
}

void test_recursive_dense_and_bp_equivalence_adaptive()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.05, 0.30, 0.60};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, -1.0, 1.0}, {-2.0, -2.0, 2.0, 3.0}, {-1.0, 1.0, 0.0, 2.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-12};

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request = moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::basic, qmomkit::VandermondeSolver::dense);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest bp_request = moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::basic, qmomkit::VandermondeSolver::bjorck_pereyra);

    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);
    const qmomkit::internal::RecursiveQuadratureResult bp = qmomkit::internal::compute_recursive_quadrature_from_moment_data(bp_request);

    assert_recursive_results_equivalent(bp, dense, 1.0e-9);
    assert(bp.ok());
    assert(qmomkit::test::ragged_quadrature_is_consistent(bp.quadrature));
}

void test_recursive_adaptive_reduces_roundoff_deterministic_mixed_affine_branch()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2, 2}, {0, 2, 1, 3});
    const std::vector<std::size_t> extents{4, 4, 4, 4};
    const std::vector<double> weights{0.45 * 0.3, 0.45 * 0.7, 0.55 * 0.3, 0.55 * 0.7};
    const std::vector<std::vector<double>> abscissas{{-0.5, -0.5, 1.0, 1.0}, {0.0, 0.0, 3.0, 3.0}, {-1.0, 2.0, -1.0, 2.0}, {-0.5, 1.0, -3.5, -2.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-30};

    const qmomkit::internal::RecursiveQuadratureMomentDataRequest automatic_request = moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::automatic);
    const qmomkit::internal::RecursiveQuadratureMomentDataRequest dense_request = moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::dense);

    const qmomkit::internal::RecursiveQuadratureResult automatic =
        qmomkit::internal::compute_recursive_quadrature_from_moment_data(automatic_request);
    const qmomkit::internal::RecursiveQuadratureResult dense = qmomkit::internal::compute_recursive_quadrature_from_moment_data(dense_request);

    assert_recursive_results_equivalent(automatic, dense, 1.0e-9);
    assert(automatic.ok());
    assert(qmomkit::test::ragged_quadrature_is_consistent(automatic.quadrature));

    bool found_branch = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : automatic.diagnostics)
    {
        if (diagnostics.conditioning_level == 2 && diagnostics.path == qmomkit::ConditioningPath({0, 0}))
        {
            found_branch = true;
            assert(diagnostics.phase_space_dimension == 1);
            assert(diagnostics.requested_node_count == 2);
            assert(diagnostics.actual_node_count == 1);
            assert(diagnostics.adaptive_node_count_reduced);
            assert(diagnostics.wheeler_status == qmomkit::QuadratureStatus::success);
        }
    }
    assert(found_branch);
}

void test_recursive_adaptive_reduces_roundoff_branch_with_bounded_support()
{
    // The same rule with non-binding bounds on every coordinate, so that the
    // bounded selection inverts the conditional moments. The branch whose
    // conditional distribution is a single point must still reduce despite
    // the rounding the conditional solve leaves in its moments.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2, 2}, {0, 2, 1, 3});
    const std::vector<std::size_t> extents{4, 4, 4, 4};
    const std::vector<double> weights{0.45 * 0.3, 0.45 * 0.7, 0.55 * 0.3, 0.55 * 0.7};
    const std::vector<std::vector<double>> abscissas{{-0.5, -0.5, 1.0, 1.0}, {0.0, 0.0, 3.0, 3.0}, {-1.0, 2.0, -1.0, 2.0}, {-0.5, 1.0, -3.5, -2.0}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    const qmomkit::WheelerOptions wheeler_options{true, 1.0e-10, 1.0e-10, 1.0e-30};
    const qmomkit::CqmomAbscissaBounds support(4, qmomkit::AbscissaBounds{-10.0, 10.0});

    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
        hierarchy, {extents, moments}, {}, wheeler_options, qmomkit::CqmomDiagnosticLevel::detailed, qmomkit::VandermondeSolver::automatic, support));
    assert(result.ok());

    bool found_branch = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& diagnostics : result.diagnostics)
    {
        if (diagnostics.conditioning_level == 2 && diagnostics.path == qmomkit::ConditioningPath({0, 0}))
        {
            found_branch = true;
            assert(diagnostics.bounded_support_checked);
            assert(diagnostics.actual_node_count == 1);
        }
    }
    assert(found_branch);
}

// An adaptive request for a 3D rule of six weighted points whose second branch
// holds a single y point, so that branch reduces to one node.
qmomkit::internal::RecursiveQuadratureMomentDataRequest single_point_branch_3d_request()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.4 * 0.5 * 0.3, 0.4 * 0.5 * 0.7, 0.4 * 0.5 * 0.3, 0.4 * 0.5 * 0.7, 0.6 * 0.3, 0.6 * 0.7};
    const std::vector<std::vector<double>> abscissas{
        {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0}, {-1.0, -1.0, 1.0, 1.0, 0.0, 0.0}, {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5}};
    return moment_data_request(hierarchy, {extents, raw_moments_from_terminal_quadrature(abscissas, weights, extents)}, {},
                               qmomkit::WheelerOptions{true, 1.0e-10, 1.0e-10, 1.0e-12});
}

void test_recursive_adaptive_records_active_counts_in_parent_path_order()
{
    // The traversal visits branches level by level, but the recorded counts
    // list each branch before its descendants, the order in which the terminal
    // paths visit them.
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request = single_point_branch_3d_request();
    const qmomkit::internal::RecursiveQuadratureResult unrecorded = qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
    assert(unrecorded.ok());
    assert(unrecorded.active_branch_counts.empty());

    request.record_active_branch_counts = true;
    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
    assert(result.ok());
    assert(result.quadrature.total_nodes() == 6);
    const std::vector<qmomkit::CqmomActiveBranchCount> expected{
        {0, qmomkit::ConditioningPath{}, 0, 2, 2},       {1, qmomkit::ConditioningPath({0}), 1, 2, 2},
        {2, qmomkit::ConditioningPath({0, 0}), 2, 2, 2}, {2, qmomkit::ConditioningPath({0, 1}), 2, 2, 2},
        {1, qmomkit::ConditioningPath({1}), 1, 2, 1},    {2, qmomkit::ConditioningPath({1, 0}), 2, 2, 2}};
    assert(result.active_branch_counts.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        assert(result.active_branch_counts[i].conditioning_level == expected[i].conditioning_level);
        assert(result.active_branch_counts[i].parent_path == expected[i].parent_path);
        assert(result.active_branch_counts[i].phase_space_dimension == expected[i].phase_space_dimension);
        assert(result.active_branch_counts[i].configured_node_count == expected[i].configured_node_count);
        assert(result.active_branch_counts[i].active_node_count == expected[i].active_node_count);
    }

    // A fixed reconstruction has no active counts to record.
    const std::vector<double> product_weights{0.06, 0.14, 0.06, 0.14, 0.09, 0.21, 0.09, 0.21};
    const std::vector<std::vector<double>> product_abscissas{
        {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0}, {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0}, {-0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5}};
    const std::vector<std::size_t> extents{4, 4, 4};
    qmomkit::internal::RecursiveQuadratureMomentDataRequest fixed_request =
        moment_data_request(request.hierarchy, {extents, raw_moments_from_terminal_quadrature(product_abscissas, product_weights, extents)});
    fixed_request.record_active_branch_counts = true;
    const qmomkit::internal::RecursiveQuadratureResult fixed = qmomkit::internal::compute_recursive_quadrature_from_moment_data(fixed_request);
    assert(fixed.ok());
    assert(fixed.active_branch_counts.empty());
}

void test_recursive_adaptive_records_base_node_counts()
{
    // A classical parent with node count 2 at the two points -1 and 1, and a
    // hyperbolic child with node count 2. At the parent point -1 the child lies
    // at four points, so its branch holds the three nodes of HyQMOM, whose base
    // node count is 2. At the parent point 1 the child lies at a single point,
    // so its branch holds one node, whose base node count is 1. The base node
    // count of the classical parent is its number of nodes. A generalized
    // branch records the base node count of its GQMOM rule.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families_of({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}));
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<double> weights{0.1, 0.15, 0.1, 0.15, 0.5};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, -1.0, -1.0, 1.0}, {-1.0, 0.0, 1.0, 2.5, 0.5}};
    const std::vector<double> moments = raw_moments_from_terminal_quadrature(abscissas, weights, extents);
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request =
        moment_data_request(hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{true});
    request.record_active_branch_counts = true;
    const qmomkit::internal::RecursiveQuadratureResult result = qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
    assert(result.ok());

    const std::vector<qmomkit::CqmomActiveBranchCount> expected{{0, qmomkit::ConditioningPath{}, 0, 2, 2, 2},
                                                                {1, qmomkit::ConditioningPath({0}), 1, 3, 3, 2},
                                                                {1, qmomkit::ConditioningPath({1}), 1, 3, 1, 1}};
    assert(result.active_branch_counts.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        assert(result.active_branch_counts[i].parent_path == expected[i].parent_path);
        assert(result.active_branch_counts[i].configured_node_count == expected[i].configured_node_count);
        assert(result.active_branch_counts[i].active_node_count == expected[i].active_node_count);
        assert(result.active_branch_counts[i].base_node_count == expected[i].base_node_count);
    }

    // Both generalized branches hold N_G = 5 nodes, continued from the one base
    // node the small weight leaves and from n = 2.
    const qmomkit::internal::RecursiveQuadratureResult generalized = small_weight_base_reduction();
    assert(generalized.ok() && generalized.active_branch_counts.size() == 3);
    assert(generalized.active_branch_counts[1].active_node_count == 5 && generalized.active_branch_counts[1].base_node_count == 1);
    assert(generalized.active_branch_counts[2].active_node_count == 5 && generalized.active_branch_counts[2].base_node_count == 2);
}

void test_recursive_adaptive_validates_supplied_active_counts()
{
    // The rule constrained by the active counts its own reconstruction
    // records. Counts in any order describe the same topology; counts that do
    // not describe one record per reachable branch are rejected.
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request = single_point_branch_3d_request();
    request.record_active_branch_counts = true;
    const qmomkit::internal::RecursiveQuadratureResult recorded = qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
    assert(recorded.ok());
    const std::vector<qmomkit::CqmomActiveBranchCount> counts = recorded.active_branch_counts;
    assert(counts.size() == 6);

    const auto reconstruct_with = [&request](std::vector<qmomkit::CqmomActiveBranchCount> supplied)
    {
        qmomkit::internal::RecursiveQuadratureMomentDataRequest constrained = request;
        constrained.active_branch_counts = std::move(supplied);
        return qmomkit::internal::compute_recursive_quadrature_from_moment_data(constrained);
    };
    const auto assert_rejected = [&reconstruct_with](std::vector<qmomkit::CqmomActiveBranchCount> supplied, const std::string& message)
    {
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_with(std::move(supplied));
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::invalid_input);
        assert(result.message.find(message) != std::string::npos);
    };

    const qmomkit::internal::RecursiveQuadratureResult reversed = reconstruct_with({counts.rbegin(), counts.rend()});
    assert(reversed.ok());
    assert(reversed.quadrature.total_nodes() == recorded.quadrature.total_nodes());
    assert(reversed.active_branch_counts.size() == counts.size());
    for (std::size_t i = 0; i < counts.size(); ++i)
    {
        assert(reversed.active_branch_counts[i].parent_path == counts[i].parent_path);
        assert(reversed.active_branch_counts[i].active_node_count == counts[i].active_node_count);
    }

    // counts[4] is the single-node branch [1], so [1, 1] is not a branch.
    std::vector<qmomkit::CqmomActiveBranchCount> stale = counts;
    stale.push_back({2, qmomkit::ConditioningPath({1, 1}), 2, 2, 2});
    assert_rejected(stale, "unreachable or stale branches");

    std::vector<qmomkit::CqmomActiveBranchCount> missing = counts;
    missing.erase(missing.begin() + 3);
    assert_rejected(missing, "missing a reachable branch");

    // Without its parent [1], the record for [1, 0] is unreachable as well; the
    // missing branch is reported.
    std::vector<qmomkit::CqmomActiveBranchCount> orphan = counts;
    orphan.erase(orphan.begin() + 4);
    assert_rejected(orphan, "missing a reachable branch");

    std::vector<qmomkit::CqmomActiveBranchCount> duplicate = counts;
    duplicate.push_back(counts[1]);
    assert_rejected(duplicate, "duplicate entries for a branch");

    std::vector<qmomkit::CqmomActiveBranchCount> over_capacity = counts;
    over_capacity[1].active_node_count = 3;
    assert_rejected(over_capacity, "outside the configured node-count capacity");
}

void test_recursive_reconstruction_does_not_depend_on_number_density()
{
    // The same four weighted points at unit number density and at 1e-16: the
    // nodes must agree and the weights must scale with the number density, in
    // fixed and in adaptive mode. The branch-local weighted Vandermonde solve
    // sees parent weights of 5e-17 at the lower density.
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<std::size_t> extents{4, 4};
    const std::vector<std::vector<double>> abscissas{{-1.0, -1.0, 2.0, 2.0}, {-0.5, 1.0, 0.0, 3.0}};
    const std::vector<double> weights{0.2, 0.3, 0.1, 0.4};
    constexpr double number_density = 1.0e-16;
    std::vector<double> dilute_weights = weights;
    for (double& weight : dilute_weights)
    {
        weight *= number_density;
    }

    for (const bool adaptive : {false, true})
    {
        const qmomkit::WheelerOptions wheeler_options{adaptive, 1.0e-10, 1.0e-10, 1.0e-30};
        const qmomkit::internal::RecursiveQuadratureResult reference = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, raw_moments_from_terminal_quadrature(abscissas, weights, extents)}, {}, wheeler_options));
        const qmomkit::internal::RecursiveQuadratureResult dilute = qmomkit::internal::compute_recursive_quadrature_from_moment_data(
            moment_data_request(hierarchy, {extents, raw_moments_from_terminal_quadrature(abscissas, dilute_weights, extents)}, {}, wheeler_options));
        assert(reference.ok());
        assert(dilute.ok());
        assert(dilute.quadrature.weights().size() == weights.size());
        assert(dilute.quadrature.terminal_paths() == reference.quadrature.terminal_paths());
        for (std::size_t node = 0; node < weights.size(); ++node)
        {
            assert_near(dilute.quadrature.weights()[node] / number_density, reference.quadrature.weights()[node], 1.0e-12);
            for (std::size_t dimension = 0; dimension < abscissas.size(); ++dimension)
            {
                assert_near(dilute.quadrature.abscissas()[dimension][node], reference.quadrature.abscissas()[dimension][node], 1.0e-12);
            }
        }
    }
}

void test_recursive_bp_failure_independent_of_diagnostic_level()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2});
    const std::vector<double> parent_abscissas{-1.0, 1.0};
    const std::vector<double> parent_weights{0.5, 0.5};
    const std::vector<std::size_t> extents{4, 4};
    std::vector<double> moments(qmomkit::product_extents(extents), 0.0);
    const std::vector<std::vector<double>> conditional_moments{{1.0, 0.0, 1.0, 0.0}, {1.0, 0.0, -1.0, 0.0}};
    for (std::size_t flat_index = 0; flat_index < moments.size(); ++flat_index)
    {
        const qmomkit::MultiIndex moment_index = qmomkit::unflatten_multi_index(flat_index, extents);
        for (std::size_t parent_node = 0; parent_node < parent_abscissas.size(); ++parent_node)
        {
            moments[flat_index] += parent_weights[parent_node] * std::pow(parent_abscissas[parent_node], static_cast<int>(moment_index[0])) *
                                   conditional_moments[parent_node][moment_index[1]];
        }
    }

    std::vector<qmomkit::internal::RecursiveQuadratureResult> results;
    for (const qmomkit::CqmomDiagnosticLevel level : diagnostic_levels())
    {
        results.push_back(qmomkit::internal::compute_recursive_quadrature_from_moment_data(moment_data_request(
            hierarchy, {extents, moments}, {}, qmomkit::WheelerOptions{false}, level, qmomkit::VandermondeSolver::bjorck_pereyra)));
    }

    assert(!results.front().ok());
    for (const qmomkit::internal::RecursiveQuadratureResult& result : results)
    {
        assert_recursive_numerics_equivalent(result, results.front(), 0.0);
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
        assert(result.failed_conditioning_level == 1);
    }
}

// Diagnostics are observational: raising the diagnostic level may compute extra
// residuals and condition estimates, but the accepted quadrature must be
// identical, not merely close. This is checked on a three-dimensional
// non-identity conditioning order with the Bjorck-Pereyra solver, where the
// extra diagnostic work touches every conditional branch.
void test_public_cqmom_bp_success_independent_of_diagnostic_level()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2, 2}, {2, 0, 1});
    const std::vector<std::size_t> extents{4, 4, 4};
    const std::vector<double> weights{0.05, 0.15, 0.20, 0.10, 0.12, 0.18, 0.08, 0.12};
    const std::vector<std::vector<double>> abscissas{{-1.5, 0.25, -0.75, 1.75, -1.25, 0.75, -0.10, 2.00},
                                                     {-2.0, -1.0, 0.5, 1.5, -1.5, -0.5, 1.0, 2.0},
                                                     {-0.80, -0.80, -0.20, -0.20, 0.60, 0.60, 1.20, 1.20}};
    const qmomkit::RawMomentTensor moments{extents, raw_moments_from_terminal_quadrature(abscissas, weights, extents)};
    const qmomkit::CqmomMomentData required_moments = qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hierarchy));

    std::vector<qmomkit::CqmomResult> results;
    for (const qmomkit::CqmomDiagnosticLevel level : diagnostic_levels())
    {
        results.push_back(qmomkit::compute_cqmom(
            qmomkit::CqmomCase{required_moments, {}, qmomkit::QmomOptions{false}, level, qmomkit::VandermondeSolver::bjorck_pereyra}));
    }

    assert(results.front().ok());
    for (const qmomkit::CqmomResult& result : results)
    {
        assert_cqmom_results_numerically_equivalent(result, results.front(), 0.0);
    }
}

// A flat multi-index table stores equal-rank indices contiguously, so copying
// one costs a single allocation instead of one per row. These tests pin the
// contract that moment layouts and terminal-path tables will rely on.
void test_multi_index_table_round_trips_and_views_rows()
{
    const std::vector<qmomkit::MultiIndex> rows{{0, 1, 2}, {3, 4, 5}, {6, 7, 8}};
    const qmomkit::MultiIndexTable table(rows);

    assert(table.size() == 3);
    assert(table.rank() == 3);
    assert(!table.empty());
    assert(table.values() == std::vector<std::size_t>({0, 1, 2, 3, 4, 5, 6, 7, 8}));

    for (std::size_t row = 0; row < rows.size(); ++row)
    {
        const qmomkit::MultiIndexView view = table[row];
        assert(view.size() == 3);
        assert(view == rows[row]);
        assert(rows[row] == view);
        assert(view.to_multi_index() == rows[row]);
        for (std::size_t axis = 0; axis < view.size(); ++axis)
        {
            assert(view[axis] == rows[row][axis]);
        }
    }
    assert(table.to_multi_indices() == rows);
}

// Contiguity is the point of the type: rows are adjacent in memory, which is
// what removes the per-row allocation and keeps traversal sequential.
void test_multi_index_table_storage_is_contiguous_and_row_major()
{
    const qmomkit::MultiIndexTable table(std::vector<qmomkit::MultiIndex>{{1, 2}, {3, 4}});
    assert(table[1].data() == table[0].data() + table.rank());
    assert(table.values().data() == table[0].data());
}

void test_multi_index_table_accepts_flat_storage_and_rejects_ragged_input()
{
    const qmomkit::MultiIndexTable flat(2, std::vector<std::size_t>{1, 2, 3, 4});
    assert(flat.size() == 2);
    assert(flat[1] == qmomkit::MultiIndex({3, 4}));

    assert_throws_invalid_argument([] { (void)qmomkit::MultiIndexTable(2, std::vector<std::size_t>{1, 2, 3}); });
    assert_throws_invalid_argument([] { (void)qmomkit::MultiIndexTable(0, std::vector<std::size_t>{1}); });
    assert_throws_invalid_argument([] { (void)qmomkit::MultiIndexTable(std::vector<qmomkit::MultiIndex>{{1, 2}, {3}}); });

    const qmomkit::MultiIndexTable table(std::vector<qmomkit::MultiIndex>{{1, 2}});
    bool threw = false;
    try
    {
        (void)table.at(1);
    }
    catch (const std::out_of_range&)
    {
        threw = true;
    }
    assert(threw);
}

void test_multi_index_table_grows_and_compares()
{
    qmomkit::MultiIndexTable table;
    assert(table.empty());
    assert(table.size() == 0);
    assert(table.rank() == 0);

    table.reserve(2);
    table.push_back(qmomkit::MultiIndex{5, 6});
    assert(table.rank() == 2);
    const qmomkit::MultiIndexTable source(std::vector<qmomkit::MultiIndex>{{7, 8}});
    table.push_back(source[0]);
    assert(table.size() == 2);
    assert(table[1] == qmomkit::MultiIndex({7, 8}));
    assert_throws_invalid_argument([&table] { table.push_back(qmomkit::MultiIndex{1, 2, 3}); });

    assert(table == qmomkit::MultiIndexTable(std::vector<qmomkit::MultiIndex>{{5, 6}, {7, 8}}));
    assert(table != qmomkit::MultiIndexTable(std::vector<qmomkit::MultiIndex>{{5, 6}}));
    // Equal flat storage with a different rank is a different table.
    assert(qmomkit::MultiIndexTable(1, std::vector<std::size_t>{1, 2}) != qmomkit::MultiIndexTable(2, std::vector<std::size_t>{1, 2}));

    table.clear();
    assert(table.empty());
}

// Range-based for and std::find are how moment layouts are traversed, so the
// row iterator must support both.
void test_multi_index_table_iterates_and_finds_rows()
{
    const std::vector<qmomkit::MultiIndex> rows{{1, 2}, {3, 4}, {5, 6}};
    const qmomkit::MultiIndexTable table(rows);

    std::size_t visited = 0;
    for (const qmomkit::MultiIndexView row : table)
    {
        assert(row == rows[visited]);
        ++visited;
    }
    assert(visited == rows.size());

    const auto found = std::find(table.begin(), table.end(), qmomkit::MultiIndex{3, 4});
    assert(found != table.end());
    assert(static_cast<std::size_t>(std::distance(table.begin(), found)) == 1);
    assert(std::find(table.begin(), table.end(), qmomkit::MultiIndex{9, 9}) == table.end());

    const qmomkit::MultiIndexTable empty_table;
    assert(empty_table.begin() == empty_table.end());
}

void test_multi_index_table_matches_enumerate_multi_indices()
{
    const std::vector<std::size_t> extents{2, 3};
    const std::vector<qmomkit::MultiIndex> enumerated = qmomkit::enumerate_multi_indices(extents);
    const qmomkit::MultiIndexTable table(enumerated);
    assert(table.size() == qmomkit::product_extents(extents));
    for (std::size_t row = 0; row < table.size(); ++row)
    {
        assert(table[row] == enumerated[row]);
        assert(qmomkit::flatten_multi_index(table[row].to_multi_index(), extents) == row);
    }
}

// The right-hand side of a GCQMOM solve with the given number of rows, whose
// row p and column col is sum_a w_a xi_a^p children[a][col]: the joint moments
// of the weighted points xi_a that carry the child moments children[a].
qmomkit::internal::DenseMatrix gcqmom_rhs(const std::vector<double>& abscissas, const std::vector<double>& weights,
                                          const std::vector<std::vector<double>>& children, const std::size_t rows)
{
    qmomkit::internal::DenseMatrix rhs(rows, children.front().size());
    for (std::size_t node = 0; node < abscissas.size(); ++node)
    {
        double power = weights[node];
        for (std::size_t row = 0; row < rows; ++row)
        {
            for (std::size_t col = 0; col < rhs.cols(); ++col)
            {
                rhs(row, col) += power * children[node][col];
            }
            power *= abscissas[node];
        }
    }
    return rhs;
}

// Three classical nodes at 0.5, 1.5 and 2.5, and six weighted points in place of
// a GQMOM quadrature, one of them below the first and one above the last
// classical node.
struct GcqmomCase
{
    std::vector<double> classical{0.5, 1.5, 2.5};
    std::vector<double> abscissas{0.2, 0.7, 1.1, 1.6, 2.2, 2.9};
    std::vector<double> weights{0.1, 0.2, 0.25, 0.2, 0.15, 0.1};
};

// The child moments 1 and xi^2 at each point of the case.
std::vector<std::vector<double>> gcqmom_case_children(const GcqmomCase& gcqmom_case)
{
    std::vector<std::vector<double>> children;
    for (const double abscissa : gcqmom_case.abscissas)
    {
        children.push_back({1.0, abscissa * abscissa});
    }
    return children;
}

void test_gcqmom_solve_interpolates_the_solved_rows_with_hat_functions()
{
    // Two classical nodes at 0 and 1 carry the rows Phi_1 and Phi_2. The GQMOM
    // node below 0 receives Phi_1, the node above 1 receives Phi_2, and a node
    // at the position t between them receives (1 - t) Phi_1 + t Phi_2. The
    // right-hand side holds the joint moments of the points with these
    // children, exact in dyadic numbers, so the solve must return the children,
    // and the children must reproduce the right-hand side. With one classical
    // node, every child receives the same row.
    const std::vector<double> phi_1{1.0, 2.0, -0.5};
    const std::vector<double> phi_2{1.0, -1.0, 0.25};
    const auto mix = [&phi_1, &phi_2](const double t)
    {
        std::vector<double> row;
        for (std::size_t col = 0; col < phi_1.size(); ++col)
        {
            row.push_back(((1.0 - t) * phi_1[col]) + (t * phi_2[col]));
        }
        return row;
    };
    struct Case
    {
        std::vector<double> classical;
        std::vector<double> abscissas;
        std::vector<double> weights;
        std::vector<std::vector<double>> children;
    };
    const std::vector<double> single_row{1.0, 0.375};
    const std::vector<Case> cases{
        {{0.0, 1.0}, {-0.5, 0.25, 0.75, 1.5}, {0.125, 0.25, 0.375, 0.25}, {phi_1, mix(0.25), mix(0.75), phi_2}},
        {{0.5}, {0.25, 0.75, 1.0}, {0.25, 0.5, 0.25}, {single_row, single_row, single_row}},
    };
    for (const Case& c : cases)
    {
        const qmomkit::internal::DenseMatrix rhs = gcqmom_rhs(c.abscissas, c.weights, c.children, c.classical.size());
        const qmomkit::internal::GcqmomSolveResult result =
            qmomkit::internal::solve_gcqmom_system(c.classical, c.abscissas, c.weights, rhs, {}, false);
        assert(result.success && result.message.empty());
        assert(result.child_moments.rows() == c.abscissas.size() && result.child_moments.cols() == c.children.front().size());
        std::vector<std::vector<double>> returned(c.abscissas.size());
        for (std::size_t node = 0; node < c.abscissas.size(); ++node)
        {
            for (std::size_t col = 0; col < result.child_moments.cols(); ++col)
            {
                assert(std::abs(result.child_moments(node, col) - c.children[node][col]) <= 1.0e-14);
                returned[node].push_back(result.child_moments(node, col));
            }
        }
        const qmomkit::internal::DenseMatrix reproduced = gcqmom_rhs(c.abscissas, c.weights, returned, c.classical.size());
        for (std::size_t row = 0; row < rhs.rows(); ++row)
        {
            for (std::size_t col = 0; col < rhs.cols(); ++col)
            {
                assert(std::abs(reproduced(row, col) - rhs(row, col)) <= 1.0e-14);
            }
        }
    }
}

void test_gcqmom_solve_answers_the_moments_of_the_parent_with_ones()
{
    // The hat functions sum to one, so rows of ones reproduce a column that
    // holds the moments of the GQMOM points themselves. This is the column of
    // the zeroth child moment, so the children are normalized. The condition
    // estimate of the scaled system is 122, so rounding can reach about 122
    // units of roundoff, 2.7e-14, which the tolerance covers.
    const GcqmomCase gcqmom_case;
    const std::vector<std::vector<double>> ones(gcqmom_case.abscissas.size(), std::vector<double>{1.0});
    const qmomkit::internal::GcqmomSolveResult result =
        qmomkit::internal::solve_gcqmom_system(gcqmom_case.classical, gcqmom_case.abscissas, gcqmom_case.weights,
                                               gcqmom_rhs(gcqmom_case.abscissas, gcqmom_case.weights, ones, 3), {}, false);
    assert(result.success);
    for (std::size_t node = 0; node < gcqmom_case.abscissas.size(); ++node)
    {
        assert(std::abs(result.child_moments(node, 0) - 1.0) <= 1.0e-13);
    }
}

void test_gcqmom_solve_fails_on_a_singular_system()
{
    // GQMOM nodes that all lie above the largest classical node reach only its
    // hat function, which leaves the other columns zero. One GQMOM node between
    // two classical nodes gives both hat functions the same column, which the
    // QR finds rank-deficient. Both fail without child moments.
    struct Case
    {
        std::vector<double> abscissas;
        std::vector<double> weights;
    };
    const std::vector<Case> cases{{{1.5, 2.0, 3.0}, {0.25, 0.5, 0.25}}, {{0.5}, {1.0}}};
    for (const Case& c : cases)
    {
        const std::vector<std::vector<double>> ones(c.abscissas.size(), std::vector<double>{1.0});
        const qmomkit::internal::GcqmomSolveResult result =
            qmomkit::internal::solve_gcqmom_system({0.0, 1.0}, c.abscissas, c.weights, gcqmom_rhs(c.abscissas, c.weights, ones, 2), {}, true);
        assert(!result.success);
        assert(result.message == "Branch-local GCQMOM system is singular.");
        assert(result.child_moments.rows() == 0 && result.child_moments.cols() == 0);
        assert(!result.diagnostics.residual_norm.has_value() && !result.diagnostics.condition_estimate.has_value());
    }
}

void test_gcqmom_diagnostics_are_those_of_the_scaled_system()
{
    // The diagnostics describe the system after the scaling by the first entry
    // of each column and by powers of two in each row, which a change of m_0 or
    // of the unit of the coordinate by a power of two leaves exactly as it is.
    // Weights scaled by 2^10 and abscissas by 2^-7, with the right-hand side
    // scaled to match, therefore give the same child moments, residual and
    // condition estimate, bit for bit. The conditioning warning compares the
    // estimate with the threshold of the options.
    const GcqmomCase gcqmom_case;
    const qmomkit::internal::DenseMatrix rhs = gcqmom_rhs(gcqmom_case.abscissas, gcqmom_case.weights, gcqmom_case_children(gcqmom_case), 3);
    GcqmomCase scaled_case = gcqmom_case;
    qmomkit::internal::DenseMatrix scaled_rhs = rhs;
    for (double& abscissa : scaled_case.classical)
    {
        abscissa = std::ldexp(abscissa, -7);
    }
    for (std::size_t node = 0; node < scaled_case.abscissas.size(); ++node)
    {
        scaled_case.abscissas[node] = std::ldexp(scaled_case.abscissas[node], -7);
        scaled_case.weights[node] = std::ldexp(scaled_case.weights[node], 10);
    }
    for (std::size_t row = 0; row < rhs.rows(); ++row)
    {
        for (std::size_t col = 0; col < rhs.cols(); ++col)
        {
            scaled_rhs(row, col) = std::ldexp(rhs(row, col), 10 - (7 * static_cast<int>(row)));
        }
    }

    const qmomkit::internal::GcqmomSolveResult result =
        qmomkit::internal::solve_gcqmom_system(gcqmom_case.classical, gcqmom_case.abscissas, gcqmom_case.weights, rhs, {}, true);
    const qmomkit::internal::GcqmomSolveResult scaled =
        qmomkit::internal::solve_gcqmom_system(scaled_case.classical, scaled_case.abscissas, scaled_case.weights, scaled_rhs, {}, true);
    assert(result.success && scaled.success);
    for (std::size_t node = 0; node < gcqmom_case.abscissas.size(); ++node)
    {
        for (std::size_t col = 0; col < rhs.cols(); ++col)
        {
            assert(scaled.child_moments(node, col) == result.child_moments(node, col));
        }
    }
    assert(result.diagnostics.residual_norm.has_value() && result.diagnostics.condition_estimate.has_value());
    assert(*scaled.diagnostics.residual_norm == *result.diagnostics.residual_norm);
    assert(*scaled.diagnostics.condition_estimate == *result.diagnostics.condition_estimate);
    assert(*result.diagnostics.condition_estimate >= 1.0 && !result.diagnostics.conditioning_warning);

    qmomkit::ConditionalMomentOptions low_threshold;
    low_threshold.conditioning_warning_threshold = 0.5;
    const qmomkit::internal::GcqmomSolveResult warned =
        qmomkit::internal::solve_gcqmom_system(gcqmom_case.classical, gcqmom_case.abscissas, gcqmom_case.weights, rhs, low_threshold, true);
    assert(warned.success && warned.diagnostics.conditioning_warning);
}

void test_gcqmom_diagnostics_stay_empty_below_detailed()
{
    // Without the detailed diagnostics, the residual and the condition
    // estimate stay empty and the warning stays false, also with a threshold
    // that the estimate would exceed.
    const GcqmomCase gcqmom_case;
    qmomkit::ConditionalMomentOptions low_threshold;
    low_threshold.conditioning_warning_threshold = 0.5;
    const qmomkit::internal::GcqmomSolveResult result = qmomkit::internal::solve_gcqmom_system(
        gcqmom_case.classical, gcqmom_case.abscissas, gcqmom_case.weights,
        gcqmom_rhs(gcqmom_case.abscissas, gcqmom_case.weights, gcqmom_case_children(gcqmom_case), 3), low_threshold, false);
    assert(result.success);
    assert(!result.diagnostics.residual_norm.has_value() && !result.diagnostics.condition_estimate.has_value());
    assert(!result.diagnostics.conditioning_warning);
}

// Weighted points of a 2D CHyQMOM block, with short binary fractions, so that
// their moments are exact in double.
struct ChyqmomPoints
{
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
};

// The moments that the child statistics read: M_{0,0}, ..., M_{4,0} of the
// first coordinate, M_{0,0}, ..., M_{0,4} of the second and M_{1,1}.
struct ChyqmomMoments
{
    qmomkit::MomentSet first;
    qmomkit::MomentSet second;
    double cross = 0.0;
};

ChyqmomMoments chyqmom_moments(const ChyqmomPoints& points)
{
    std::vector<double> first(5, 0.0);
    std::vector<double> second(5, 0.0);
    double cross = 0.0;
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        double power_u = 1.0;
        double power_v = 1.0;
        for (std::size_t k = 0; k < 5; ++k)
        {
            first[k] += points.weights[i] * power_u;
            second[k] += points.weights[i] * power_v;
            power_u *= points.u[i];
            power_v *= points.v[i];
        }
        cross += points.weights[i] * points.u[i] * points.v[i];
    }
    return {qmomkit::MomentSet(first), qmomkit::MomentSet(second), cross};
}

double chyqmom_central_moment(const ChyqmomPoints& points, const int order_u, const int order_v)
{
    const double total = std::accumulate(points.weights.begin(), points.weights.end(), 0.0);
    double mean_u = 0.0;
    double mean_v = 0.0;
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        mean_u += points.weights[i] * points.u[i] / total;
        mean_v += points.weights[i] * points.v[i] / total;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        sum += points.weights[i] * std::pow(points.u[i] - mean_u, order_u) * std::pow(points.v[i] - mean_v, order_v);
    }
    return sum / total;
}

ChyqmomPoints chyqmom_points_without_branch()
{
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}};
}

ChyqmomPoints chyqmom_points_with_limiter()
{
    return {{0.125, 0.5, 0.125, 0.25}, {0.75, -2.5, -1.5, 3.0}, {-0.75, 1.5, 2.75, -2.0}};
}

ChyqmomPoints chyqmom_points_with_projection()
{
    // The flatness on the line toward (0, 3) differs here from 1 + q^2 by
    // rounding, so that the test sees whether the flatness is set exactly.
    return {{0.125, 0.125, 0.125, 0.625}, {-1.0, -1.75, 3.0, 2.25}, {2.0, 3.0, 0.25, -0.75}};
}

ChyqmomPoints chyqmom_points_with_limiter_and_projection()
{
    return {{0.125, 0.5, 0.25, 0.125}, {3.0, 3.0, 2.0, -0.75}, {-2.75, 1.5, 1.75, 2.5}};
}

ChyqmomPoints chyqmom_points_on_a_line()
{
    // v = 2 u + 1/4.
    return {{0.125, 0.25, 0.125, 0.375, 0.125}, {-1.0, 0.0, 0.5, 1.0, 2.0}, {-1.75, 0.25, 1.25, 2.25, 4.25}};
}

// The children of the points, from the first level that compute_three_node_hyqmom
// gives for their first coordinate.
struct ChyqmomChildren
{
    qmomkit::internal::ThreeNodeHyqmom first_level;
    qmomkit::internal::ChyqmomChildStatistics result;
};

ChyqmomChildren chyqmom_children(const ChyqmomPoints& points)
{
    const ChyqmomMoments moments = chyqmom_moments(points);
    qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments.first, {});
    assert(first_level.quadrature.ok());
    qmomkit::internal::ChyqmomChildStatistics result =
        qmomkit::internal::compute_chyqmom_child_statistics(first_level, moments.second, moments.cross, {});
    return {std::move(first_level), std::move(result)};
}

// The central moments that the first level and the children give the block's
// weighted points through Fox, Laurent & Vie (2018, eq. 41), with the
// conditional central moments 1, 0, sigma^2, q sigma^3 and eta sigma^4 of each
// child: C_{1,1}, and C_{0,j} for j = 1 to highest_order. Each must equal the
// moment of the points to 1e-12 relative to its scale. The sums follow from
// the construction of the block, not from the formulas of the child
// statistics.
void assert_chyqmom_moments_of_eq_41(const ChyqmomPoints& points, const ChyqmomChildren& children, const int highest_order)
{
    const std::vector<std::vector<double>> binomial{{1.0}, {1.0, 1.0}, {1.0, 2.0, 1.0}, {1.0, 3.0, 3.0, 1.0}, {1.0, 4.0, 6.0, 4.0, 1.0}};
    const double total = std::accumulate(points.weights.begin(), points.weights.end(), 0.0);
    const double mean_u = std::inner_product(points.weights.begin(), points.weights.end(), points.u.begin(), 0.0) / total;
    const double mean_v = std::inner_product(points.weights.begin(), points.weights.end(), points.v.begin(), 0.0) / total;
    const double deviation_u = std::sqrt(chyqmom_central_moment(points, 2, 0));
    const double deviation_v = std::sqrt(chyqmom_central_moment(points, 0, 2));

    const qmomkit::Quadrature1D& rule = children.first_level.quadrature;
    double covariance = 0.0;
    std::vector<double> moments(static_cast<std::size_t>(highest_order) + 1, 0.0);
    for (std::size_t node = 0; node < rule.weights.size(); ++node)
    {
        const qmomkit::internal::ThreeNodeStatistics& child = children.result.children[node];
        const double rho = rule.weights[node] / total;
        const double offset = child.mean - mean_v;
        const double deviation = std::sqrt(child.variance);
        const std::vector<double> conditional{1.0, 0.0, child.variance, child.skewness * child.variance * deviation,
                                              child.flatness * child.variance * child.variance};
        covariance += rho * (rule.abscissas[node] - mean_u) * offset;
        for (int order = 1; order <= highest_order; ++order)
        {
            for (int inner = 0; inner <= order; ++inner)
            {
                moments[static_cast<std::size_t>(order)] += rho * binomial[static_cast<std::size_t>(order)][static_cast<std::size_t>(inner)] *
                                                            std::pow(offset, order - inner) * conditional[static_cast<std::size_t>(inner)];
            }
        }
    }
    assert_near(covariance, chyqmom_central_moment(points, 1, 1), 1.0e-12 * deviation_u * deviation_v);
    for (int order = 1; order <= highest_order; ++order)
    {
        assert_near(moments[static_cast<std::size_t>(order)], chyqmom_central_moment(points, 0, order), 1.0e-12 * std::pow(deviation_v, order));
    }
}

void test_chyqmom_children_reproduce_the_central_moments_of_eq_41()
{
    // Points that take neither the limiter nor the projection give three
    // children whose conditional moments give back C_{1,1} and C_{0,1}, ...,
    // C_{0,4}.
    const ChyqmomPoints points = chyqmom_points_without_branch();
    const ChyqmomChildren children = chyqmom_children(points);
    const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(result.children.size() == 3);
    assert(!result.limited && !result.projected && !result.on_boundary);
    for (const qmomkit::internal::ThreeNodeStatistics& child : result.children)
    {
        assert(child.variance > 0.0);
    }
    assert_chyqmom_moments_of_eq_41(points, children, 4);
}

void test_chyqmom_limiter_keeps_the_moments_and_zeroes_one_conditional_variance()
{
    // The limiter makes the conditional variance at one node zero by
    // construction, and that variance is exactly zero. The limiter changes
    // none of the block's moments (Fox, Laurent & Vie 2018, section 4.3.2).
    const ChyqmomPoints points = chyqmom_points_with_limiter();
    const ChyqmomChildren children = chyqmom_children(points);
    const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(result.children.size() == 3);
    assert(result.limited && !result.projected && !result.on_boundary);
    const auto zero_variances = std::count_if(result.children.begin(), result.children.end(),
                                              [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance == 0.0; });
    assert(zero_variances == 1);
    assert_chyqmom_moments_of_eq_41(points, children, 4);
}

void test_chyqmom_projection_lands_on_the_realizability_curve()
{
    // The projection puts the shared skewness and flatness exactly on
    // eta = 1 + q^2, which changes C_{0,3} and C_{0,4} but keeps C_{1,1},
    // C_{0,1} and C_{0,2}.
    const ChyqmomPoints points = chyqmom_points_with_projection();
    const ChyqmomChildren children = chyqmom_children(points);
    const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(result.children.size() == 3);
    assert(result.projected && result.on_boundary && !result.limited);
    for (const qmomkit::internal::ThreeNodeStatistics& child : result.children)
    {
        assert(child.flatness == 1.0 + (child.skewness * child.skewness));
    }
    assert_chyqmom_moments_of_eq_41(points, children, 2);
}

// Weighted points at the given u, with v on the line c_0 + c_1 u displaced by
// the given multiples of 2^-exponent, so that every value is exact in double.
ChyqmomPoints chyqmom_points_near_a_line(const std::vector<double>& weights, const std::vector<double>& u, const double c_0, const double c_1,
                                         const std::vector<int>& displacements, const int exponent)
{
    ChyqmomPoints points{weights, u, std::vector<double>(u.size())};
    for (std::size_t i = 0; i < u.size(); ++i)
    {
        points.v[i] = c_0 + (c_1 * u[i]) + std::ldexp(static_cast<double>(displacements[i]), -exponent);
    }
    return points;
}

void test_chyqmom_projection_stays_finite_for_a_large_skewness()
{
    // Points displaced from the lines v = -3/4 + 2 u and v = -1/4 + 5/4 u by
    // multiples of 2^-16 and 2^-20 have 1 - rho^2 of 3e-10 and 2e-13, and
    // both the limiter and the projection act. The shared skewness reaches
    // 9e9 and 2e12 before the projection, where the terms of order q*^4 in the
    // discriminant B^2 - 4 q*^2 C cancel and can leave a negative value.
    // Evaluated as (3 - eta*)^2 + 8 q*^2, the discriminant gives finite
    // statistics on eta = 1 + q^2, from which the rules of the children can be
    // built, and the projection keeps C_{1,1}, C_{0,1} and C_{0,2}.
    for (const ChyqmomPoints& points :
         {chyqmom_points_near_a_line({0.75, 0.75, 0.125, 0.125, 0.75}, {-1.25, -3.0, 1.25, -3.0, -2.25}, -0.75, 2.0, {-2, 3, 4, -1, 3}, 16),
          chyqmom_points_near_a_line({0.875, 0.75, 0.5, 0.125, 0.625}, {1.0, 2.25, 2.75, -0.75, -2.0}, -0.25, 1.25, {-2, -4, -2, 3, 1}, 20)})
    {
        const ChyqmomChildren children = chyqmom_children(points);
        const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(children.first_level.quadrature.weights.size() == 3 && result.children.size() == 3);
        assert(result.limited && result.projected && result.on_boundary);
        for (const qmomkit::internal::ThreeNodeStatistics& child : result.children)
        {
            assert(std::isfinite(child.skewness) && child.flatness == 1.0 + (child.skewness * child.skewness));
            assert(qmomkit::internal::three_node_hyqmom_from_statistics(child, result.on_boundary).ok());
        }
        assert_chyqmom_moments_of_eq_41(points, children, 2);
    }
}

void test_chyqmom_constant_second_coordinate_gives_its_mean_at_every_node()
{
    // A second coordinate of zero variance gives every node of the first level
    // a child at its mean with zero variance.
    const ChyqmomChildren children = chyqmom_children({{0.25, 0.25, 0.5}, {-1.0, 0.5, 2.0}, {0.75, 0.75, 0.75}});
    const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(children.first_level.quadrature.weights.size() == 3);
    assert(result.children.size() == 3);
    assert(!result.limited && !result.projected && !result.on_boundary);
    for (const qmomkit::internal::ThreeNodeStatistics& child : result.children)
    {
        assert(child.mean == 0.75 && child.variance == 0.0 && child.skewness == 0.0 && child.flatness == 1.0);
    }
}

void test_chyqmom_first_level_of_one_node_gives_the_second_marginal()
{
    // A first coordinate of zero variance gives one node, and its single child
    // is the marginal of the second coordinate (Fox, Laurent & Vie 2018,
    // eq. 43), on the boundary when the marginal consists of two weighted
    // points.
    for (const ChyqmomPoints& points : {ChyqmomPoints{{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, 0.5}, {-1.0, 0.25, 1.5, 2.0}},
                                        ChyqmomPoints{{0.375, 0.625}, {0.5, 0.5}, {-0.5, 1.25}}})
    {
        const ChyqmomMoments moments = chyqmom_moments(points);
        const ChyqmomChildren children = chyqmom_children(points);
        const qmomkit::internal::ChyqmomChildStatistics& result = children.result;
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(children.first_level.quadrature.weights.size() == 1);
        assert(result.children.size() == 1);
        const qmomkit::internal::ThreeNodeHyqmom marginal = qmomkit::internal::compute_three_node_hyqmom(moments.second, {});
        const qmomkit::internal::ThreeNodeStatistics& child = result.children.front();
        assert(child.mean == marginal.statistics.mean && child.variance == marginal.statistics.variance);
        assert(child.skewness == marginal.statistics.skewness && child.flatness == marginal.statistics.flatness);
        assert(result.on_boundary == (points.weights.size() == 2));
        assert(!result.limited && !result.projected);
    }
}

void test_chyqmom_perfect_correlation_gives_zero_conditional_variances()
{
    // Crossing jets, two weighted points, and points on the line v = 2 u + 1/4
    // give children of zero variance on the line of the conditional mean.
    const ChyqmomChildren jets = chyqmom_children({{0.375, 0.625}, {-1.0, 1.5}, {2.0, -0.75}});
    assert(jets.result.status == qmomkit::QuadratureStatus::success);
    assert(jets.first_level.quadrature.weights.size() == 2 && jets.result.children.size() == 2);
    const std::vector<double> jet_u{-1.0, 1.5};
    const std::vector<double> jet_v{2.0, -0.75};
    for (std::size_t node = 0; node < 2; ++node)
    {
        assert_near(jets.first_level.quadrature.abscissas[node], jet_u[node], 1.0e-12);
        assert_near(jets.result.children[node].mean, jet_v[node], 1.0e-12);
        assert(jets.result.children[node].variance == 0.0);
    }
    assert(!jets.result.limited && !jets.result.projected && !jets.result.on_boundary);

    const ChyqmomChildren line = chyqmom_children(chyqmom_points_on_a_line());
    assert(line.result.status == qmomkit::QuadratureStatus::success);
    assert(line.first_level.quadrature.weights.size() == 3 && line.result.children.size() == 3);
    for (std::size_t node = 0; node < 3; ++node)
    {
        const double expected = (2.0 * line.first_level.quadrature.abscissas[node]) + 0.25;
        assert_near(line.result.children[node].mean, expected, 1.0e-12 * (1.0 + std::abs(expected)));
        assert(line.result.children[node].variance == 0.0);
    }
    assert(!line.result.limited && !line.result.projected && !line.result.on_boundary);
}

void test_chyqmom_strong_correlation_far_from_zero_takes_the_general_case()
{
    // Points displaced by multiples of 2^-7 from the line v = 1/4 + u, with u
    // near 1024, have 1 - rho^2 = 4.3e-4, far above the rounding of the
    // covariance determinant. They take the general case rather than the line
    // of a perfect correlation, whose children all have zero variance. The
    // limiter of the general case sets the variance of at most one child to
    // zero.
    const ChyqmomChildren children = chyqmom_children(
        chyqmom_points_near_a_line({0.125, 0.25, 0.125, 0.375, 0.125}, {1023.0, 1024.0, 1024.5, 1025.0, 1026.0}, 0.25, 1.0, {-2, 3, 4, -1, 3}, 7));
    assert(children.result.status == qmomkit::QuadratureStatus::success);
    assert(children.first_level.quadrature.weights.size() == 3 && children.result.children.size() == 3);
    const auto positive_variance = [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance > 0.0; };
    assert(std::count_if(children.result.children.begin(), children.result.children.end(), positive_variance) >= 2);
}

void test_chyqmom_second_coordinate_below_the_boundary_takes_the_classical_selection()
{
    // Lowering M_{0,4} by 2 sigma(2, 2) puts the second coordinate below the
    // boundary. Its rule is the classical selection of two nodes, as for the
    // first coordinate, so the single child of a first level of one node lies
    // on eta = 1 + q^2.
    const ChyqmomPoints points{{0.25, 0.375, 0.125, 0.25}, {0.5, 0.5, 0.5, 0.5}, {-1.25, 0.5, 1.0, 2.75}};
    const ChyqmomMoments moments = chyqmom_moments(points);
    std::vector<double> second(6, 0.0);
    for (std::size_t i = 0; i < points.weights.size(); ++i)
    {
        double power = 1.0;
        for (std::size_t k = 0; k < 6; ++k)
        {
            second[k] += points.weights[i] * power;
            power *= points.v[i];
        }
    }
    second[4] -= 2.0 * qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet(second), 3).sigma[2];
    second.resize(5);

    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments.first, {});
    const qmomkit::internal::ChyqmomChildStatistics result =
        qmomkit::internal::compute_chyqmom_child_statistics(first_level, qmomkit::MomentSet(second), moments.cross, {});
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(result.children.size() == 1 && result.on_boundary);
    const qmomkit::internal::ThreeNodeStatistics& child = result.children.front();
    assert(child.flatness == 1.0 + (child.skewness * child.skewness));
}

void test_chyqmom_child_statistics_report_failures_of_the_second_coordinate()
{
    // The failures of compute_three_node_hyqmom on the second coordinate come
    // back with its status and message and no children.
    const ChyqmomMoments moments = chyqmom_moments(chyqmom_points_without_branch());
    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments.first, {});
    std::vector<double> non_finite = moments.second.values();
    non_finite[4] = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> short_sequence = moments.second.values();
    short_sequence.resize(4);
    const std::vector<std::pair<std::vector<double>, std::string>> cases{
        {non_finite, "Moment sequence contains non-finite values."},
        {short_sequence, "Moment sequence has fewer than 2*n+1 entries."},
    };
    for (const auto& [second, message] : cases)
    {
        const qmomkit::internal::ChyqmomChildStatistics result =
            qmomkit::internal::compute_chyqmom_child_statistics(first_level, qmomkit::MomentSet(second), moments.cross, {});
        assert(result.status == qmomkit::QuadratureStatus::invalid_input);
        assert(result.message == message);
        assert(result.children.empty());
    }
}

void test_chyqmom_child_statistics_are_exact_under_power_of_two_scaling()
{
    // Scaling u by 2^-3 and v by 2^5 scales the moments, both rules and every
    // test of the child statistics exactly. The children's means scale by
    // 2^5 and their variances by 2^10, and the skewness, flatness and flags
    // stay the same.
    const ChyqmomPoints both = chyqmom_points_with_limiter_and_projection();
    const ChyqmomChildren both_children = chyqmom_children(both);
    assert(both_children.result.limited && both_children.result.projected);
    for (const ChyqmomPoints& points : {chyqmom_points_without_branch(), chyqmom_points_with_limiter(), both, chyqmom_points_on_a_line()})
    {
        ChyqmomPoints scaled = points;
        std::transform(points.u.begin(), points.u.end(), scaled.u.begin(), [](const double u) { return std::ldexp(u, -3); });
        std::transform(points.v.begin(), points.v.end(), scaled.v.begin(), [](const double v) { return std::ldexp(v, 5); });
        const qmomkit::internal::ChyqmomChildStatistics reference = chyqmom_children(points).result;
        const qmomkit::internal::ChyqmomChildStatistics result = chyqmom_children(scaled).result;
        assert(result.status == qmomkit::QuadratureStatus::success && reference.status == qmomkit::QuadratureStatus::success);
        assert(result.children.size() == reference.children.size());
        assert(result.on_boundary == reference.on_boundary && result.limited == reference.limited && result.projected == reference.projected);
        for (std::size_t node = 0; node < reference.children.size(); ++node)
        {
            assert(result.children[node].mean == std::ldexp(reference.children[node].mean, 5));
            assert(result.children[node].variance == std::ldexp(reference.children[node].variance, 10));
            assert(result.children[node].skewness == reference.children[node].skewness);
            assert(result.children[node].flatness == reference.children[node].flatness);
        }
    }
}

// The overload of the child statistics for statistics, called with the values
// that the overload for raw moments computes from the moments of the points:
// the statistics of the rule of the second coordinate, M_{0,0}, the
// covariance, the determinant and its rounding test, with the same
// expressions.
qmomkit::internal::ChyqmomChildStatistics chyqmom_children_through_statistics(const ChyqmomPoints& points)
{
    const ChyqmomMoments moments = chyqmom_moments(points);
    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments.first, {});
    const qmomkit::internal::ThreeNodeHyqmom second = qmomkit::internal::compute_three_node_hyqmom(moments.second, {});
    assert(first_level.quadrature.ok() && second.quadrature.ok());
    const qmomkit::internal::ThreeNodeStatistics& first = first_level.statistics;
    const qmomkit::internal::ThreeNodeStatistics& marginal = second.statistics;
    const double zeroth = moments.second[0];
    const double covariance = (moments.cross / zeroth) - (first.mean * marginal.mean);
    const double variance_product = first.variance * marginal.variance;
    const double determinant = variance_product - (covariance * covariance);
    const double first_bound = first.variance + (2.0 * first.mean * first.mean);
    const double second_bound = marginal.variance + (2.0 * marginal.mean * marginal.mean);
    const double cross_bound = std::abs(moments.cross / zeroth) + std::abs(first.mean * marginal.mean);
    const bool perfectly_correlated =
        determinant <= 100.0 * std::numeric_limits<double>::epsilon() *
                           ((marginal.variance * first_bound) + (first.variance * second_bound) + (2.0 * std::abs(covariance) * cross_bound));
    return qmomkit::internal::compute_chyqmom_child_statistics(first_level, zeroth, marginal, second.quadrature.weights.size() == 2, covariance,
                                                               determinant, perfectly_correlated);
}

// Checks that two child statistics are the same, bit for bit.
void assert_same_chyqmom_child_statistics(const qmomkit::internal::ChyqmomChildStatistics& actual,
                                          const qmomkit::internal::ChyqmomChildStatistics& expected)
{
    assert(actual.status == expected.status && actual.message == expected.message);
    assert(actual.on_boundary == expected.on_boundary && actual.limited == expected.limited && actual.projected == expected.projected);
    assert(actual.marginal.mean == expected.marginal.mean && actual.marginal.variance == expected.marginal.variance);
    assert(actual.marginal.skewness == expected.marginal.skewness && actual.marginal.flatness == expected.marginal.flatness);
    assert(actual.children.size() == expected.children.size());
    for (std::size_t node = 0; node < expected.children.size(); ++node)
    {
        const qmomkit::internal::ThreeNodeStatistics& child = actual.children[node];
        const qmomkit::internal::ThreeNodeStatistics& reference = expected.children[node];
        assert(child.mean == reference.mean && child.variance == reference.variance);
        assert(child.skewness == reference.skewness && child.flatness == reference.flatness);
    }
}

void test_chyqmom_child_statistics_from_statistics_match_those_from_moments()
{
    // The overload for raw moments gives, bit for bit, the child statistics of
    // the overload for statistics called with the values that it computes, in
    // every case: a constant second coordinate, a first level of one node with
    // a second rule of three and of two nodes, crossing jets, points on a
    // line, the general case, also with M_{0,0} = 3, the limiter, the
    // projection, and both.
    const std::vector<ChyqmomPoints> inputs{
        {{0.25, 0.25, 0.5}, {-1.0, 0.5, 2.0}, {0.75, 0.75, 0.75}},
        {{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, 0.5}, {-1.0, 0.25, 1.5, 2.0}},
        {{0.375, 0.625}, {0.5, 0.5}, {-0.5, 1.25}},
        {{0.375, 0.625}, {-1.0, 1.5}, {2.0, -0.75}},
        chyqmom_points_on_a_line(),
        chyqmom_points_without_branch(),
        {{1.875, 0.375, 0.375, 0.375}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}},
        chyqmom_points_with_limiter(),
        chyqmom_points_with_projection(),
        chyqmom_points_with_limiter_and_projection(),
    };
    for (const ChyqmomPoints& points : inputs)
    {
        assert_same_chyqmom_child_statistics(chyqmom_children_through_statistics(points), chyqmom_children(points).result);
    }
}

void test_chyqmom_child_statistics_from_statistics_give_the_mean_for_a_zero_second_variance()
{
    // A second variance of exactly zero gives every node of the first level a
    // child at the second mean with zero variance, whether or not the pair is
    // treated as perfectly correlated. The skewness and flatness of the second
    // coordinate are not read.
    const qmomkit::internal::ThreeNodeStatistics first{0.25, 2.0, 0.5, 3.0};
    const qmomkit::internal::ThreeNodeHyqmom first_level{qmomkit::internal::three_node_hyqmom_from_statistics(first, false), first};
    assert(first_level.quadrature.weights.size() == 3);
    for (const bool perfectly_correlated : {false, true})
    {
        const qmomkit::internal::ChyqmomChildStatistics result =
            qmomkit::internal::compute_chyqmom_child_statistics(first_level, 1.0, {0.75, 0.0, 0.5, 2.0}, false, 0.0, 0.0, perfectly_correlated);
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(result.children.size() == 3);
        assert(!result.on_boundary && !result.limited && !result.projected);
        for (const qmomkit::internal::ThreeNodeStatistics& child : result.children)
        {
            assert(child.mean == 0.75 && child.variance == 0.0 && child.skewness == 0.0 && child.flatness == 1.0);
        }
    }
}

void test_chyqmom_child_statistics_from_statistics_give_the_second_statistics_for_a_first_rule_of_one_node()
{
    // A first rule of one node gives one child, the statistics of the second
    // coordinate, with the boundary flag that the caller passes. The pair is
    // passed as perfectly correlated, as the overload for raw moments passes
    // it, since the determinant is not positive when the first variance is
    // zero.
    const qmomkit::internal::ThreeNodeStatistics first{0.5, 0.0, 0.0, 1.0};
    const qmomkit::internal::ThreeNodeHyqmom first_level{qmomkit::internal::three_node_hyqmom_from_statistics(first, false), first};
    assert(first_level.quadrature.weights.size() == 1);
    for (const bool on_boundary : {false, true})
    {
        const qmomkit::internal::ThreeNodeStatistics second{-0.25, 1.5, 0.5, on_boundary ? 1.25 : 2.75};
        const qmomkit::internal::ChyqmomChildStatistics result =
            qmomkit::internal::compute_chyqmom_child_statistics(first_level, 1.0, second, on_boundary, 0.0, 0.0, true);
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(result.children.size() == 1);
        const qmomkit::internal::ThreeNodeStatistics& child = result.children.front();
        assert(child.mean == second.mean && child.variance == second.variance);
        assert(child.skewness == second.skewness && child.flatness == second.flatness);
        assert(result.on_boundary == on_boundary);
        assert(!result.limited && !result.projected);
    }
}

void test_chyqmom_child_statistics_from_statistics_give_the_line_for_a_perfect_correlation()
{
    // A pair treated as perfectly correlated gives children of zero variance
    // on the line of the conditional mean. The statistics are those of
    // v = 1 + 2 u, with C_{0,2} = 4 C_{2,0}, C_{1,1} = 2 C_{2,0} and a zero
    // determinant.
    const qmomkit::internal::ThreeNodeStatistics first{0.25, 2.0, 0.5, 3.0};
    const qmomkit::internal::ThreeNodeHyqmom first_level{qmomkit::internal::three_node_hyqmom_from_statistics(first, false), first};
    const qmomkit::internal::ChyqmomChildStatistics result =
        qmomkit::internal::compute_chyqmom_child_statistics(first_level, 1.0, {1.5, 8.0, 0.5, 3.0}, false, 4.0, 0.0, true);
    assert(result.status == qmomkit::QuadratureStatus::success);
    assert(result.children.size() == 3);
    assert(!result.on_boundary && !result.limited && !result.projected);
    for (std::size_t node = 0; node < 3; ++node)
    {
        const qmomkit::internal::ThreeNodeStatistics& child = result.children[node];
        const double expected = 1.0 + (2.0 * first_level.quadrature.abscissas[node]);
        assert_near(child.mean, expected, 1.0e-15 * (1.0 + std::abs(expected)));
        assert(child.variance == 0.0 && child.skewness == 0.0 && child.flatness == 1.0);
    }
}

// The mean, variance, skewness and flatness of coordinate u, dimension 0, or v,
// dimension 1, of the points, from their central moments.
qmomkit::internal::ThreeNodeStatistics chyqmom_coordinate_statistics(const ChyqmomPoints& points, const std::size_t dimension)
{
    const std::vector<double>& values = dimension == 0 ? points.u : points.v;
    const double total = std::accumulate(points.weights.begin(), points.weights.end(), 0.0);
    const double mean = std::inner_product(points.weights.begin(), points.weights.end(), values.begin(), 0.0) / total;
    const auto central = [&points, dimension](const int order)
    { return dimension == 0 ? chyqmom_central_moment(points, order, 0) : chyqmom_central_moment(points, 0, order); };
    const double variance = central(2);
    return {mean, variance, central(3) / (variance * std::sqrt(variance)), central(4) / (variance * variance)};
}

void test_chyqmom_child_statistics_from_statistics_reproduce_the_central_moments_of_eq_41()
{
    // The child statistics from the statistics of the points, with the first
    // rule built from the statistics of u, whose weights sum to one, and with
    // the covariance rho (C_{2,0} C_{0,2})^(1/2) and the determinant
    // C_{2,0} C_{0,2} (1 - rho) (1 + rho) formed from the correlation rho of
    // the points, give back C_{1,1} and C_{0,1}, ..., C_{0,4} of the points,
    // without and with the limiter.
    for (const auto& [points, limited] :
         std::vector<std::pair<ChyqmomPoints, bool>>{{chyqmom_points_without_branch(), false}, {chyqmom_points_with_limiter(), true}})
    {
        const qmomkit::internal::ThreeNodeStatistics first = chyqmom_coordinate_statistics(points, 0);
        const qmomkit::internal::ThreeNodeStatistics second = chyqmom_coordinate_statistics(points, 1);
        const double variance_product = first.variance * second.variance;
        const double correlation = chyqmom_central_moment(points, 1, 1) / std::sqrt(variance_product);
        ChyqmomChildren children{{qmomkit::internal::three_node_hyqmom_from_statistics(first, false), first}, {}};
        children.result =
            qmomkit::internal::compute_chyqmom_child_statistics(children.first_level, 1.0, second, false, correlation * std::sqrt(variance_product),
                                                                variance_product * (1.0 - correlation) * (1.0 + correlation), false);
        assert(children.result.status == qmomkit::QuadratureStatus::success);
        assert(children.result.children.size() == 3);
        assert(children.result.limited == limited && !children.result.projected && !children.result.on_boundary);
        assert_chyqmom_moments_of_eq_41(points, children, 4);
    }
}

// Weighted points of a 3D CHyQMOM block, with short binary fractions, so that
// their moments are exact in double.
struct ChyqmomPoints3D
{
    std::vector<double> weights;
    std::vector<double> u;
    std::vector<double> v;
    std::vector<double> w;
};

// The points of chyqmom_points_without_branch with a third coordinate w for
// which the pair (u, w) takes no branch either.
ChyqmomPoints3D chyqmom_3d_points_without_branch()
{
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.75, -1.25, -3.0, -3.0}};
}

// The points of chyqmom_points_with_limiter, for which the limiter zeroes the
// conditional variance of v at one node, with a third coordinate w for which
// the pair (u, w) takes no branch.
ChyqmomPoints3D chyqmom_3d_points_with_limiter()
{
    return {{0.125, 0.5, 0.125, 0.25}, {0.75, -2.5, -1.5, 3.0}, {-0.75, 1.5, 2.75, -2.0}, {-2.5, -2.75, -3.0, -3.0}};
}

ChyqmomPoints3D chyqmom_3d_points_with_constant_u()
{
    return {{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, 0.5}, {-1.0, 0.25, 1.5, 2.0}, {-2.75, -2.5, -3.0, -3.0}};
}

ChyqmomPoints3D chyqmom_3d_points_with_constant_v()
{
    return {{0.25, 0.25, 0.5}, {-1.0, 0.5, 2.0}, {0.75, 0.75, 0.75}, {-2.5, -3.0, -2.75}};
}

ChyqmomPoints3D chyqmom_3d_points_with_v_on_a_line()
{
    // v = 2 u + 1/4.
    return {{0.125, 0.25, 0.125, 0.375, 0.125}, {-1.0, 0.0, 0.5, 1.0, 2.0}, {-1.75, 0.25, 1.25, 2.25, 4.25}, {-3.0, -2.75, -2.5, -3.0, -3.0}};
}

ChyqmomPoints3D chyqmom_3d_points_with_constant_w()
{
    // The points of chyqmom_points_without_branch with w = -5/2.
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.5, -2.5, -2.5, -2.5}};
}

ChyqmomPoints3D chyqmom_3d_points_on_a_line()
{
    // v = 2 u + 1/4 and w = 1/2 - u.
    return {{0.125, 0.25, 0.125, 0.375, 0.125}, {-1.0, 0.0, 0.5, 1.0, 2.0}, {-1.75, 0.25, 1.25, 2.25, 4.25}, {1.5, 0.5, 0.0, -0.5, -1.5}};
}

ChyqmomPoints3D chyqmom_3d_points_on_a_rising_plane()
{
    // The points of chyqmom_points_without_branch with w = 1/4 - u/2 + 2 v.
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.875, -2.0, -0.75, -6.875}};
}

ChyqmomPoints3D chyqmom_3d_points_on_a_falling_plane()
{
    // The points of chyqmom_points_without_branch with w = 1/4 + u/2 - 2 v.
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {3.375, 2.5, 1.25, 7.375}};
}

ChyqmomPoints3D chyqmom_3d_points_on_a_rising_plane_of_v()
{
    // The points of chyqmom_points_without_branch with w = 1/4 + 2 v.
    return {{0.625, 0.125, 0.125, 0.125}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-3.25, -1.75, -0.25, -5.75}};
}

ChyqmomPoints3D chyqmom_3d_points_on_a_falling_plane_of_v()
{
    // The points of chyqmom_points_with_limiter with w = 1/4 - 2 v.
    return {{0.125, 0.5, 0.125, 0.25}, {0.75, -2.5, -1.5, 3.0}, {-0.75, 1.5, 2.75, -2.0}, {1.75, -2.75, -5.25, 4.25}};
}

// The statistics of the first level of a 3D block from the moments of the
// points, with the rule of u from compute_three_node_hyqmom.
struct ChyqmomPairChildren
{
    qmomkit::internal::ThreeNodeHyqmom first_level;
    qmomkit::internal::ChyqmomPairStatistics result;
};

ChyqmomPairChildren chyqmom_pair_children(const ChyqmomPoints3D& points)
{
    const ChyqmomMoments uv = chyqmom_moments({points.weights, points.u, points.v});
    const ChyqmomMoments uw = chyqmom_moments({points.weights, points.u, points.w});
    const ChyqmomMoments vw = chyqmom_moments({points.weights, points.v, points.w});
    qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(uv.first, {});
    assert(first_level.quadrature.ok());
    qmomkit::internal::ChyqmomPairStatistics result =
        qmomkit::internal::compute_chyqmom_pair_statistics(first_level, uv.second, uw.second, uv.cross, uw.cross, vw.cross, {});
    return {std::move(first_level), std::move(result)};
}

void test_chyqmom_pair_statistics_are_the_child_statistics_of_both_pairs()
{
    // The statistics of v and of w at the nodes of u are, bit for bit, the 2D
    // child statistics of the pairs (u, v) and (u, w) (Patel, Desjardins & Fox
    // 2019, eqs. 29, 31 and 32), without a branch, with the limiter of v, with
    // a first level of one node, with a constant v, with v on a line and with w
    // on a plane.
    for (const ChyqmomPoints3D& points :
         {chyqmom_3d_points_without_branch(), chyqmom_3d_points_with_limiter(), chyqmom_3d_points_with_constant_u(),
          chyqmom_3d_points_with_constant_v(), chyqmom_3d_points_with_v_on_a_line(), chyqmom_3d_points_on_a_rising_plane()})
    {
        const qmomkit::internal::ChyqmomPairStatistics result = chyqmom_pair_children(points).result;
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        assert_same_chyqmom_child_statistics(result.second, chyqmom_children({points.weights, points.u, points.v}).result);
        assert_same_chyqmom_child_statistics(result.third, chyqmom_children({points.weights, points.u, points.w}).result);
    }
}

void test_chyqmom_pair_correlation_reproduces_the_cross_moment_of_v_and_w()
{
    // The conditional correlation of eq. 30 makes the conditional covariances
    // and means at the nodes of u give back C_{0,1,1}:
    // sum_a rho_a [correlation (C_{2,0|a} C_{0,2|a})^(1/2)
    // + (mean_{v|a} - mean_v) (mean_{w|a} - mean_w)] = C_{0,1,1}, to 1e-12
    // relative to sigma_v sigma_w. The sum holds without a branch, also with
    // M_{0,0,0} = 3, and where the limiter of v zeroes the conditional
    // variance at one node.
    const std::vector<std::pair<ChyqmomPoints3D, bool>> inputs{
        {chyqmom_3d_points_without_branch(), false},
        {{{1.875, 0.375, 0.375, 0.375}, {-0.75, 0.5, 1.0, 2.25}, {-1.75, -1.0, -0.25, -3.0}, {-2.75, -1.25, -3.0, -3.0}}, false},
        {chyqmom_3d_points_with_limiter(), true},
    };
    for (const auto& [points, limited] : inputs)
    {
        const ChyqmomPairChildren children = chyqmom_pair_children(points);
        const qmomkit::internal::ChyqmomPairStatistics& result = children.result;
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        assert(result.second.limited == limited && !result.third.limited && !result.correlation_limited);
        const ChyqmomPoints vw{points.weights, points.v, points.w};
        const double total = std::accumulate(points.weights.begin(), points.weights.end(), 0.0);
        const double mean_v = std::inner_product(points.weights.begin(), points.weights.end(), points.v.begin(), 0.0) / total;
        const double mean_w = std::inner_product(points.weights.begin(), points.weights.end(), points.w.begin(), 0.0) / total;
        const qmomkit::Quadrature1D& rule = children.first_level.quadrature;
        double covariance = 0.0;
        for (std::size_t node = 0; node < rule.weights.size(); ++node)
        {
            const qmomkit::internal::ThreeNodeStatistics& second = result.second.children[node];
            const qmomkit::internal::ThreeNodeStatistics& third = result.third.children[node];
            covariance += rule.weights[node] / total *
                          ((result.correlation * std::sqrt(second.variance * third.variance)) + ((second.mean - mean_v) * (third.mean - mean_w)));
        }
        assert_near(covariance, chyqmom_central_moment(vw, 1, 1),
                    1.0e-12 * std::sqrt(chyqmom_central_moment(vw, 2, 0) * chyqmom_central_moment(vw, 0, 2)));
    }
}

void test_chyqmom_pair_correlation_of_a_first_level_of_one_node_is_that_of_v_and_w()
{
    // A constant u gives a first level of one node, whose children are the
    // marginals of v and w, and the conditional correlation is then the
    // correlation C_{0,1,1} / (C_{0,2,0} C_{0,0,2})^(1/2) of v and w.
    const ChyqmomPoints3D points = chyqmom_3d_points_with_constant_u();
    const ChyqmomPairChildren children = chyqmom_pair_children(points);
    const qmomkit::internal::ChyqmomPairStatistics& result = children.result;
    assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
    assert(children.first_level.quadrature.weights.size() == 1);
    assert(!result.correlation_limited);
    const ChyqmomPoints vw{points.weights, points.v, points.w};
    const double expected = chyqmom_central_moment(vw, 1, 1) / std::sqrt(chyqmom_central_moment(vw, 2, 0) * chyqmom_central_moment(vw, 0, 2));
    assert_near(result.correlation, expected, 1.0e-14);
}

void test_chyqmom_pair_correlation_is_zero_for_a_zero_denominator()
{
    // A constant v, and v on the line v = 2 u + 1/4, give children of v with
    // zero variance at every node of u, so that the denominator of eq. 30 is
    // exactly zero although the children of w have positive variances. The
    // correlation is then 0.
    for (const ChyqmomPoints3D& points : {chyqmom_3d_points_with_constant_v(), chyqmom_3d_points_with_v_on_a_line()})
    {
        const ChyqmomPairChildren children = chyqmom_pair_children(points);
        const qmomkit::internal::ChyqmomPairStatistics& result = children.result;
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        assert(children.first_level.quadrature.weights.size() == 3);
        for (std::size_t node = 0; node < 3; ++node)
        {
            assert(result.second.children[node].variance == 0.0 && result.third.children[node].variance > 0.0);
        }
        assert(result.correlation == 0.0 && !result.correlation_limited);
    }
}

void test_chyqmom_pair_correlation_beyond_one_is_set_to_one()
{
    // On a plane w = c_0 + c_1 u + c_2 v, the quotient of eq. 30 is at least
    // one in magnitude. Its numerator is c_2 P_v, for the partial variance
    // P_v = C_{0,2,0} - C_{1,1,0}^2 / C_{2,0,0} of v, and its denominator is at
    // most (sum_a rho_a C_{2,0|a})^(1/2) (sum_a rho_a C_{0,2|a})^(1/2)
    // = (P_v c_2^2 P_v)^(1/2) by the Cauchy-Schwarz inequality. The planes
    // w = 1/4 - u/2 + 2 v and w = 1/4 + u/2 - 2 v give the quotients 1.03 and
    // -1.03, and the correlations +1 and -1 exactly. A plane with c_1 = 0 makes
    // the two conditional variances proportional, so that its quotient is one
    // up to rounding.
    for (const auto& [points, sign] : std::vector<std::pair<ChyqmomPoints3D, double>>{{chyqmom_3d_points_on_a_rising_plane(), 1.0},
                                                                                      {chyqmom_3d_points_on_a_falling_plane(), -1.0}})
    {
        const qmomkit::internal::ChyqmomPairStatistics result = chyqmom_pair_children(points).result;
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        assert(!result.second.limited && !result.third.limited && !result.second.projected && !result.third.projected);
        assert(result.correlation == sign && result.correlation_limited);
    }
}

void test_chyqmom_pair_correlation_within_rounding_of_one_is_set_to_one()
{
    // On a plane w = c_0 + c_2 v, the conditional variances of w are c_2^2
    // times those of v at every node of u, so that the quotient of Patel,
    // Desjardins & Fox (2019, eq. 30) is +1 or -1 in exact arithmetic and its
    // computed value lies a few epsilon above or below. The planes
    // w = 1/4 + 2 v and w = 1/4 - 2 v, the second through points where the
    // limiter zeroes a conditional variance of v and of w, give the
    // correlations +1 and -1 exactly, and correlation_limited stays false.
    struct PlaneCase
    {
        ChyqmomPoints3D points;
        double sign = 0.0;
        bool limited = false;
    };
    for (const PlaneCase& plane :
         {PlaneCase{chyqmom_3d_points_on_a_rising_plane_of_v(), 1.0, false}, PlaneCase{chyqmom_3d_points_on_a_falling_plane_of_v(), -1.0, true}})
    {
        const qmomkit::internal::ChyqmomPairStatistics result = chyqmom_pair_children(plane.points).result;
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        assert(result.second.limited == plane.limited && result.third.limited == plane.limited);
        assert(result.correlation == plane.sign && !result.correlation_limited);
    }
}

void test_chyqmom_pair_statistics_report_failures_in_order()
{
    // A non-finite moment of v comes back in second.status, and the statistics
    // of w are not computed. A non-finite moment of w comes back in
    // third.status, with the statistics of v computed. Each carries the
    // message of compute_three_node_hyqmom.
    const ChyqmomPoints3D points = chyqmom_3d_points_without_branch();
    const ChyqmomMoments uv = chyqmom_moments({points.weights, points.u, points.v});
    const ChyqmomMoments uw = chyqmom_moments({points.weights, points.u, points.w});
    const ChyqmomMoments vw = chyqmom_moments({points.weights, points.v, points.w});
    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(uv.first, {});
    const char* const message = "Moment sequence contains non-finite values.";

    std::vector<double> second = uv.second.values();
    second[4] = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::internal::ChyqmomPairStatistics second_failure =
        qmomkit::internal::compute_chyqmom_pair_statistics(first_level, qmomkit::MomentSet(second), uw.second, uv.cross, uw.cross, vw.cross, {});
    assert(second_failure.second.status == qmomkit::QuadratureStatus::invalid_input && second_failure.second.message == message);
    assert(second_failure.second.children.empty() && second_failure.third.children.empty());

    std::vector<double> third = uw.second.values();
    third[4] = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::internal::ChyqmomPairStatistics third_failure =
        qmomkit::internal::compute_chyqmom_pair_statistics(first_level, uv.second, qmomkit::MomentSet(third), uv.cross, uw.cross, vw.cross, {});
    assert(third_failure.second.status == qmomkit::QuadratureStatus::success && third_failure.second.children.size() == 3);
    assert(third_failure.third.status == qmomkit::QuadratureStatus::invalid_input && third_failure.third.message == message);
    assert(third_failure.third.children.empty());
}

// Checks that the child statistics of a second coordinate scaled by
// 2^exponent are those of the unscaled coordinate, scaled exactly: the means
// of the children and of the marginal by 2^exponent and their variances by
// 2^(2 exponent), with the same skewness, flatness and flags.
void assert_scaled_chyqmom_child_statistics(const qmomkit::internal::ChyqmomChildStatistics& scaled,
                                            const qmomkit::internal::ChyqmomChildStatistics& reference, const int exponent)
{
    assert(scaled.status == qmomkit::QuadratureStatus::success && reference.status == qmomkit::QuadratureStatus::success);
    assert(scaled.on_boundary == reference.on_boundary && scaled.limited == reference.limited && scaled.projected == reference.projected);
    assert(scaled.children.size() == reference.children.size());
    std::vector<qmomkit::internal::ThreeNodeStatistics> scaled_statistics = scaled.children;
    std::vector<qmomkit::internal::ThreeNodeStatistics> reference_statistics = reference.children;
    scaled_statistics.push_back(scaled.marginal);
    reference_statistics.push_back(reference.marginal);
    for (std::size_t i = 0; i < reference_statistics.size(); ++i)
    {
        assert(scaled_statistics[i].mean == std::ldexp(reference_statistics[i].mean, exponent));
        assert(scaled_statistics[i].variance == std::ldexp(reference_statistics[i].variance, 2 * exponent));
        assert(scaled_statistics[i].skewness == reference_statistics[i].skewness);
        assert(scaled_statistics[i].flatness == reference_statistics[i].flatness);
    }
}

void test_chyqmom_pair_statistics_are_exact_under_power_of_two_scaling()
{
    // Scaling u by 2^-3, v by 2^5 and w by 2^2 scales the moments, the rules
    // and every test of the pair statistics exactly. The statistics of v scale
    // with 2^5 and those of w with 2^2, and the correlation and its flag stay
    // the same.
    for (const ChyqmomPoints3D& points : {chyqmom_3d_points_without_branch(), chyqmom_3d_points_with_limiter(), chyqmom_3d_points_with_constant_u(),
                                          chyqmom_3d_points_on_a_rising_plane()})
    {
        ChyqmomPoints3D scaled = points;
        std::transform(points.u.begin(), points.u.end(), scaled.u.begin(), [](const double u) { return std::ldexp(u, -3); });
        std::transform(points.v.begin(), points.v.end(), scaled.v.begin(), [](const double v) { return std::ldexp(v, 5); });
        std::transform(points.w.begin(), points.w.end(), scaled.w.begin(), [](const double w) { return std::ldexp(w, 2); });
        const qmomkit::internal::ChyqmomPairStatistics reference = chyqmom_pair_children(points).result;
        const qmomkit::internal::ChyqmomPairStatistics result = chyqmom_pair_children(scaled).result;
        assert_scaled_chyqmom_child_statistics(result.second, reference.second, 5);
        assert_scaled_chyqmom_child_statistics(result.third, reference.third, 2);
        assert(result.correlation == reference.correlation && result.correlation_limited == reference.correlation_limited);
    }
}

// The moments m_0, ..., m_4 of a coordinate with m_2 raised by 4 eps s^2 and
// m_4 by 4 eps s^4, as a solve leaves the conditional moments of a coordinate
// of scale s.
qmomkit::MomentSet disturbed_as_by_a_solve(const qmomkit::MomentSet& moments, const double scale)
{
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    std::vector<double> values = moments.values();
    values[2] += 4.0 * epsilon * scale * scale;
    values[4] += 4.0 * epsilon * std::pow(scale, 4);
    return qmomkit::MomentSet(values);
}

bool chyqmom_children_have_zero_variances(const qmomkit::internal::ChyqmomChildStatistics& statistics)
{
    return std::all_of(statistics.children.begin(), statistics.children.end(),
                       [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance == 0.0; });
}

bool chyqmom_children_have_positive_variances(const qmomkit::internal::ChyqmomChildStatistics& statistics)
{
    return std::all_of(statistics.children.begin(), statistics.children.end(),
                       [](const qmomkit::internal::ThreeNodeStatistics& child) { return child.variance > 0.0; });
}

void test_chyqmom_child_statistics_at_the_second_scale_give_the_mean_for_a_constant()
{
    // The second coordinate of chyqmom_3d_points_with_constant_v is constant
    // at 3/4, and its moments are disturbed as a solve leaves them at the
    // scale s = 64. As data, the rule of the second coordinate holds nodes made
    // of rounding, and every child takes their variance of 3.6e-12. At the
    // scale s, that rule has one node, so the marginal has variance zero and
    // every child lies at the mean 3/4 with variance zero.
    const double scale = 64.0;
    const ChyqmomPoints3D points = chyqmom_3d_points_with_constant_v();
    const ChyqmomMoments moments = chyqmom_moments({points.weights, points.u, points.v});
    const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(moments.first, {});
    assert(first_level.quadrature.ok());
    const qmomkit::MomentSet second = disturbed_as_by_a_solve(moments.second, scale);

    const qmomkit::internal::ChyqmomChildStatistics data =
        qmomkit::internal::compute_chyqmom_child_statistics(first_level, second, moments.cross, {});
    assert(data.status == qmomkit::QuadratureStatus::success && data.marginal.variance > 0.0);
    assert(chyqmom_children_have_positive_variances(data));

    const qmomkit::internal::ChyqmomChildStatistics conditional =
        qmomkit::internal::compute_chyqmom_child_statistics(first_level, second, moments.cross, {}, scale);
    assert(conditional.status == qmomkit::QuadratureStatus::success && conditional.marginal.variance == 0.0);
    assert(conditional.children.size() == first_level.quadrature.weights.size());
    assert(chyqmom_children_have_zero_variances(conditional));
    for (const qmomkit::internal::ThreeNodeStatistics& child : conditional.children)
    {
        assert(child.mean == 0.75);
    }
}

void test_chyqmom_pair_statistics_pass_each_scale_to_its_coordinate()
{
    // The points of chyqmom_3d_points_with_constant_v have a constant v, and
    // those of chyqmom_3d_points_with_constant_w a constant w. The moments of v
    // and of w are disturbed as a solve leaves them at the scale s = 64.
    // second_scale reaches the rule of v only, which then has one node, so
    // that the children of v have variance zero, and third_scale reaches the
    // rule of w only. Given to the other coordinate, the scale leaves the
    // children of the constant one with the variances of nodes made of
    // rounding.
    const double scale = 64.0;
    const auto pair_statistics = [scale](const ChyqmomPoints3D& points, const double second_scale, const double third_scale)
    {
        const ChyqmomMoments uv = chyqmom_moments({points.weights, points.u, points.v});
        const ChyqmomMoments uw = chyqmom_moments({points.weights, points.u, points.w});
        const ChyqmomMoments vw = chyqmom_moments({points.weights, points.v, points.w});
        const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(uv.first, {});
        assert(first_level.quadrature.ok());
        qmomkit::internal::ChyqmomPairStatistics result = qmomkit::internal::compute_chyqmom_pair_statistics(
            first_level, disturbed_as_by_a_solve(uv.second, scale), disturbed_as_by_a_solve(uw.second, scale), uv.cross, uw.cross, vw.cross, {},
            second_scale, third_scale);
        assert(result.second.status == qmomkit::QuadratureStatus::success && result.third.status == qmomkit::QuadratureStatus::success);
        return result;
    };

    const ChyqmomPoints3D constant_v = chyqmom_3d_points_with_constant_v();
    assert(chyqmom_children_have_zero_variances(pair_statistics(constant_v, scale, 0.0).second));
    assert(chyqmom_children_have_positive_variances(pair_statistics(constant_v, 0.0, scale).second));

    const ChyqmomPoints3D constant_w = chyqmom_3d_points_with_constant_w();
    assert(chyqmom_children_have_zero_variances(pair_statistics(constant_w, 0.0, scale).third));
    assert(chyqmom_children_have_positive_variances(pair_statistics(constant_w, scale, 0.0).third));
}

// The full tensor of moments, to order 4 in each coordinate, of the points,
// with u as phase-space dimension 0 and v as dimension 1.
std::vector<double> chyqmom_tensor(const ChyqmomPoints& points)
{
    return raw_moments_from_terminal_quadrature({points.u, points.v}, points.weights, {5, 5});
}

// The moments of orders 0 to 4 of one coordinate, read from the tensor.
qmomkit::MomentSet chyqmom_coordinate_moments(const std::vector<double>& tensor, const std::size_t dimension)
{
    std::vector<double> moments(5, 0.0);
    for (std::size_t order = 0; order < 5; ++order)
    {
        qmomkit::MultiIndex index(2, 0);
        index[dimension] = order;
        moments[order] = tensor[qmomkit::flatten_multi_index(index, {5, 5})];
    }
    return qmomkit::MomentSet(moments);
}

// The reconstruction of the block of two chyqmom coordinates from the tensor,
// in the given conditioning order, with the active branch counts recorded, at
// diagnostic level detailed unless another level is given. Given active counts
// are those of a previous reconstruction.
qmomkit::internal::RecursiveQuadratureResult
reconstruct_chyqmom_block(const std::vector<double>& tensor, const std::vector<std::size_t>& order,
                          const std::vector<qmomkit::CqmomActiveBranchCount>& active_counts = {},
                          const qmomkit::CqmomDiagnosticLevel diagnostic_level = qmomkit::CqmomDiagnosticLevel::detailed)
{
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request =
        moment_data_request(chyqmom_hierarchy(order), {{5, 5}, tensor}, {}, qmomkit::WheelerOptions{true}, diagnostic_level);
    request.active_branch_counts = active_counts;
    request.record_active_branch_counts = true;
    return qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
}

// Checks that the reconstruction holds the terminal nodes of the block built by
// hand from the same moments: the rule of compute_three_node_hyqmom for the
// first coordinate in conditioning order, the child statistics from the moments
// of the second and M_{1,1}, and the rule of three_node_hyqmom_from_statistics
// for every child. A terminal weight is the product of the weight of its
// first-level node and that of its child's node.
void assert_chyqmom_block_is_the_composition(const qmomkit::internal::RecursiveQuadratureResult& result, const std::vector<double>& tensor,
                                             const std::vector<std::size_t>& order)
{
    const qmomkit::WheelerOptions options{true};
    const qmomkit::internal::ThreeNodeHyqmom first_level =
        qmomkit::internal::compute_three_node_hyqmom(chyqmom_coordinate_moments(tensor, order[0]), options);
    assert(first_level.quadrature.ok());
    const qmomkit::internal::ChyqmomChildStatistics children = qmomkit::internal::compute_chyqmom_child_statistics(
        first_level, chyqmom_coordinate_moments(tensor, order[1]), tensor[qmomkit::flatten_multi_index({1, 1}, {5, 5})], options);
    assert(children.status == qmomkit::QuadratureStatus::success);

    std::vector<double> weights;
    std::vector<std::vector<double>> abscissas(2);
    qmomkit::ConditioningPathTable paths;
    for (std::size_t first = 0; first < first_level.quadrature.weights.size(); ++first)
    {
        const qmomkit::Quadrature1D rule = qmomkit::internal::three_node_hyqmom_from_statistics(children.children[first], children.on_boundary);
        for (std::size_t second = 0; second < rule.weights.size(); ++second)
        {
            weights.push_back(first_level.quadrature.weights[first] * rule.weights[second]);
            abscissas[order[0]].push_back(first_level.quadrature.abscissas[first]);
            abscissas[order[1]].push_back(rule.abscissas[second]);
            paths.push_back(qmomkit::ConditioningPath({first, second}));
        }
    }
    assert(result.ok());
    assert(result.quadrature.weights() == weights);
    assert(result.quadrature.abscissas() == abscissas);
    assert(result.quadrature.terminal_paths() == paths);
}

void test_chyqmom_block_composes_the_three_node_rules()
{
    // The reconstruction of a block is the composition of the three-node rule
    // of the first coordinate, the child statistics and the rules of the
    // children, bit for bit, in either conditioning order. The points take
    // neither branch of the child statistics, the limiter, the projection, and
    // both.
    for (const ChyqmomPoints& points : {chyqmom_points_without_branch(), chyqmom_points_with_limiter(), chyqmom_points_with_projection(),
                                        chyqmom_points_with_limiter_and_projection()})
    {
        const std::vector<double> tensor = chyqmom_tensor(points);
        for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1}, std::vector<std::size_t>{1, 0}})
        {
            assert_chyqmom_block_is_the_composition(reconstruct_chyqmom_block(tensor, order), tensor, order);
        }
    }
}

void test_chyqmom_degenerate_branches_hold_fewer_nodes()
{
    // Points on the line v = 2 u + 1/4 and a constant second coordinate give
    // three children of one node each. A first coordinate of zero variance
    // gives a first level of one node, whose child is the marginal of the
    // second coordinate, with three nodes for four values and with two nodes,
    // on the boundary, for two values. The record of a branch with fewer than
    // three nodes marks it as reduced. The base node count of a branch is 2,
    // the node count, when it holds three nodes, which rest on the recurrence of
    // the two-node classical quadrature, and its number of nodes otherwise.
    struct DegenerateCase
    {
        ChyqmomPoints points;
        std::vector<std::size_t> node_counts;
    };
    const std::vector<DegenerateCase> cases{
        {chyqmom_points_on_a_line(), {3, 1, 1, 1}},
        {{{0.25, 0.25, 0.5}, {-1.0, 0.5, 2.0}, {0.75, 0.75, 0.75}}, {3, 1, 1, 1}},
        {{{0.25, 0.25, 0.25, 0.25}, {0.5, 0.5, 0.5, 0.5}, {-1.0, 0.25, 1.5, 2.0}}, {1, 3}},
        {{{0.375, 0.625}, {0.5, 0.5}, {-0.5, 1.25}}, {1, 2}},
    };
    const std::vector<std::size_t> order{0, 1};
    for (const DegenerateCase& degenerate : cases)
    {
        const std::vector<double> tensor = chyqmom_tensor(degenerate.points);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_block(tensor, order);
        assert_chyqmom_block_is_the_composition(result, tensor, order);
        // The root comes first and its children follow in node order, in the
        // records as in the active counts.
        assert(result.diagnostics.size() == degenerate.node_counts.size());
        assert(result.active_branch_counts.size() == degenerate.node_counts.size());
        for (std::size_t branch = 0; branch < degenerate.node_counts.size(); ++branch)
        {
            const std::size_t held = degenerate.node_counts[branch];
            const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record = result.diagnostics[branch];
            assert(record.requested_node_count == 3 && record.actual_node_count == held);
            assert(record.adaptive_node_count_reduced == (held < 3));
            const qmomkit::CqmomActiveBranchCount& count = result.active_branch_counts[branch];
            assert(count.configured_node_count == 3 && count.active_node_count == held);
            assert(count.base_node_count == (held == 3 ? 2 : held));
        }
    }
}

void test_chyqmom_first_level_failure_is_reported_in_the_first_coordinate()
{
    // A negative M_{0,0} fails the three-node rule of the first coordinate in
    // conditioning order. The reconstruction fails at the root, in the first
    // coordinate, with the status and message of the rule.
    for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1}, std::vector<std::size_t>{1, 0}})
    {
        std::vector<double> tensor = chyqmom_tensor(chyqmom_points_without_branch());
        tensor[qmomkit::flatten_multi_index({0, 0}, {5, 5})] = -1.0;
        const qmomkit::internal::ThreeNodeHyqmom rule =
            qmomkit::internal::compute_three_node_hyqmom(chyqmom_coordinate_moments(tensor, order[0]), qmomkit::WheelerOptions{true});
        assert(!rule.quadrature.ok());

        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_block(tensor, order);
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
        assert(result.message == rule.quadrature.message);
        assert(result.failed_conditioning_level == 0 && result.failed_path == qmomkit::ConditioningPath());
        assert(result.diagnostics.size() == 1);
        const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record = result.diagnostics.front();
        assert(record.conditioning_level == 0 && record.phase_space_dimension == order[0] && record.path == qmomkit::ConditioningPath());
        assert(record.wheeler_status == rule.quadrature.status && record.message == rule.quadrature.message);
    }
}

void test_chyqmom_block_levels_ignore_previous_active_counts()
{
    // The active counts of a reconstruction whose children hold one node each
    // do not limit the children of a later reconstruction, which hold three
    // nodes each, as without active counts.
    const std::vector<std::size_t> order{0, 1};
    const qmomkit::internal::RecursiveQuadratureResult line = reconstruct_chyqmom_block(chyqmom_tensor(chyqmom_points_on_a_line()), order);
    assert(line.ok() && line.active_branch_counts.size() == 4);
    const std::vector<double> tensor = chyqmom_tensor(chyqmom_points_without_branch());
    const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_block(tensor, order, line.active_branch_counts);
    assert_chyqmom_block_is_the_composition(result, tensor, order);
    assert(result.quadrature.weights().size() == 9);
}

// The points of the child statistics with the limited and projected flags that
// they take.
struct ChyqmomFlagCase
{
    ChyqmomPoints points;
    bool limited = false;
    bool projected = false;
};

std::vector<ChyqmomFlagCase> chyqmom_flag_cases()
{
    return {{chyqmom_points_without_branch(), false, false},
            {chyqmom_points_with_limiter(), true, false},
            {chyqmom_points_with_projection(), false, true},
            {chyqmom_points_with_limiter_and_projection(), true, true}};
}

void test_chyqmom_flags_mark_the_limiter_and_the_projection()
{
    // The record of the first block level carries the limited and projected
    // flags of its child statistics, and the records of the children carry
    // neither.
    const std::vector<std::size_t> order{0, 1};
    for (const ChyqmomFlagCase& flag_case : chyqmom_flag_cases())
    {
        const std::vector<double> tensor = chyqmom_tensor(flag_case.points);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_block(tensor, order);
        assert(result.ok());
        assert(result.diagnostics.size() > 1);
        assert(result.diagnostics.front().conditioning_level == 0);
        assert(result.diagnostics.front().chyqmom_limited == flag_case.limited);
        assert(result.diagnostics.front().chyqmom_projected == flag_case.projected);
        for (std::size_t record = 1; record < result.diagnostics.size(); ++record)
        {
            assert(!result.diagnostics[record].chyqmom_limited && !result.diagnostics[record].chyqmom_projected);
        }
    }
}

qmomkit::PhaseSpaceHierarchy chyqmom_3d_hierarchy(const std::vector<std::size_t>& order)
{
    return qmomkit::PhaseSpaceHierarchy({2, 2, 2}, order,
                                        families_of({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom}));
}

// The full tensor of moments, to order 4 in each coordinate, of the points,
// with u, v and w as phase-space dimensions 0, 1 and 2.
std::vector<double> chyqmom_3d_tensor(const ChyqmomPoints3D& points)
{
    return raw_moments_from_terminal_quadrature({points.u, points.v, points.w}, points.weights, {5, 5, 5});
}

// The moments of orders 0 to 4 of one coordinate, read from the tensor.
qmomkit::MomentSet chyqmom_3d_coordinate_moments(const std::vector<double>& tensor, const std::size_t dimension)
{
    std::vector<double> moments(5, 0.0);
    for (std::size_t order = 0; order < 5; ++order)
    {
        qmomkit::MultiIndex index(3, 0);
        index[dimension] = order;
        moments[order] = tensor[qmomkit::flatten_multi_index(index, {5, 5, 5})];
    }
    return qmomkit::MomentSet(moments);
}

// The cross moment of two coordinates, read from the tensor.
double chyqmom_3d_cross_moment(const std::vector<double>& tensor, const std::size_t first_dimension, const std::size_t second_dimension)
{
    qmomkit::MultiIndex index(3, 0);
    index[first_dimension] = 1;
    index[second_dimension] = 1;
    return tensor[qmomkit::flatten_multi_index(index, {5, 5, 5})];
}

// The reconstruction of three chyqmom coordinates from the tensor, in the
// given conditioning order, with the active branch counts recorded, at
// diagnostic level detailed. Given active counts are those of a previous
// reconstruction.
qmomkit::internal::RecursiveQuadratureResult reconstruct_chyqmom_3d(const std::vector<double>& tensor, const std::vector<std::size_t>& order,
                                                                    const std::vector<qmomkit::CqmomActiveBranchCount>& active_counts = {})
{
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request = moment_data_request(
        chyqmom_3d_hierarchy(order), {{5, 5, 5}, tensor}, {}, qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed);
    request.active_branch_counts = active_counts;
    request.record_active_branch_counts = true;
    return qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
}

// Checks that the reconstruction holds the terminal nodes built by hand from
// the same moments, as the verification case chyqmom_pair_statistics composes
// them: the rule of compute_three_node_hyqmom for the first coordinate in
// conditioning order, the pair statistics of the second and the third, the
// rule of three_node_hyqmom_from_statistics for the second coordinate at each
// node of the first, the overload of compute_chyqmom_child_statistics for
// statistics, with the covariance rho (C_{2,0|a} C_{0,2|a})^(1/2) and the
// determinant C_{2,0|a} C_{0,2|a} (1 - rho) (1 + rho), at each node of the
// second, and the rule of the third coordinate at each of those nodes. A
// terminal weight is the product of the weights of its three nodes.
void assert_chyqmom_3d_is_the_composition(const qmomkit::internal::RecursiveQuadratureResult& result, const std::vector<double>& tensor,
                                          const std::vector<std::size_t>& order)
{
    const qmomkit::WheelerOptions options{true};
    const qmomkit::internal::ThreeNodeHyqmom first_level =
        qmomkit::internal::compute_three_node_hyqmom(chyqmom_3d_coordinate_moments(tensor, order[0]), options);
    assert(first_level.quadrature.ok());
    const qmomkit::internal::ChyqmomPairStatistics pair = qmomkit::internal::compute_chyqmom_pair_statistics(
        first_level, chyqmom_3d_coordinate_moments(tensor, order[1]), chyqmom_3d_coordinate_moments(tensor, order[2]),
        chyqmom_3d_cross_moment(tensor, order[0], order[1]), chyqmom_3d_cross_moment(tensor, order[0], order[2]),
        chyqmom_3d_cross_moment(tensor, order[1], order[2]), options);
    assert(pair.second.status == qmomkit::QuadratureStatus::success && pair.third.status == qmomkit::QuadratureStatus::success);

    const double rho = pair.correlation;
    std::vector<double> weights;
    std::vector<std::vector<double>> abscissas(3);
    qmomkit::ConditioningPathTable paths;
    for (std::size_t first = 0; first < first_level.quadrature.weights.size(); ++first)
    {
        const qmomkit::internal::ThreeNodeStatistics& second_statistics = pair.second.children[first];
        const qmomkit::internal::ThreeNodeStatistics& third_statistics = pair.third.children[first];
        const qmomkit::Quadrature1D second_rule = qmomkit::internal::three_node_hyqmom_from_statistics(second_statistics, pair.second.on_boundary);
        assert(second_rule.ok());
        const double variance_product = second_statistics.variance * third_statistics.variance;
        const qmomkit::internal::ChyqmomChildStatistics middle = qmomkit::internal::compute_chyqmom_child_statistics(
            qmomkit::internal::ThreeNodeHyqmom{second_rule, second_statistics}, 1.0, third_statistics, pair.third.on_boundary,
            rho * std::sqrt(variance_product), variance_product * (1.0 - rho) * (1.0 + rho), std::abs(rho) == 1.0);
        for (std::size_t second = 0; second < second_rule.weights.size(); ++second)
        {
            const qmomkit::Quadrature1D third_rule =
                qmomkit::internal::three_node_hyqmom_from_statistics(middle.children[second], middle.on_boundary);
            assert(third_rule.ok());
            for (std::size_t third = 0; third < third_rule.weights.size(); ++third)
            {
                weights.push_back(first_level.quadrature.weights[first] * second_rule.weights[second] * third_rule.weights[third]);
                abscissas[order[0]].push_back(first_level.quadrature.abscissas[first]);
                abscissas[order[1]].push_back(second_rule.abscissas[second]);
                abscissas[order[2]].push_back(third_rule.abscissas[third]);
                paths.push_back(qmomkit::ConditioningPath({first, second, third}));
            }
        }
    }
    assert(result.ok());
    assert(result.quadrature.weights() == weights);
    assert(result.quadrature.abscissas() == abscissas);
    assert(result.quadrature.terminal_paths() == paths);
}

// The seven sets of weighted points of the verification case
// chyqmom_pair_statistics, which take, in the conditioning order u, v, w, no
// branch, the limiter of v, the limiter of w, the limiter of the middle level,
// the projection of v, the projection of the middle level and a conditional
// correlation beyond one, with the limited and projected flags of the
// statistics of v and of the middle level that they take.
struct Chyqmom3DBranchCase
{
    ChyqmomPoints3D points;
    bool limited = false;
    bool projected = false;
    bool middle_limited = false;
    bool middle_projected = false;
};

std::vector<Chyqmom3DBranchCase> chyqmom_3d_branch_cases()
{
    return {
        {{{0.625, 1.0, 0.375, 0.875, 1.0}, {-1.75, 2.25, 3.0, -2.0, -2.25}, {3.0, 1.0, -0.75, 0.5, -2.25}, {3.0, -3.0, 0.5, -0.75, -1.0}},
         false,
         false,
         false,
         false},
        {{{0.375, 0.375, 0.625, 0.5, 0.5, 0.625},
          {0.5, 0.0, 0.5, -1.0, -1.0, -0.5},
          {0.75, 0.0, 0.5, 0.5, -3.0, 1.25},
          {-1.25, -2.75, 1.25, 2.5, 0.25, -0.25}},
         true,
         false,
         false,
         false},
        {{{0.5, 0.875, 0.25, 0.125, 1.0, 1.0},
          {-1.0, -0.25, 0.5, -2.0, 1.0, -1.5},
          {-2.5, 0.75, 2.0, -1.5, -2.0, 0.25},
          {-1.75, -1.5, -2.25, 2.75, -1.25, -0.25}},
         false,
         false,
         false,
         false},
        {{{0.25, 1.0, 0.375, 0.75, 0.375}, {-2.75, -0.5, -1.25, 3.0, -2.25}, {-1.0, 1.5, -3.0, 0.0, -3.0}, {2.0, 1.25, -1.0, 1.25, 1.25}},
         false,
         false,
         true,
         false},
        {{{0.625, 1.0, 0.125, 1.0, 1.0, 0.5},
          {2.5, -1.25, 0.5, -1.5, -1.25, 2.75},
          {-2.25, 0.5, -0.5, -2.0, 0.0, -1.5},
          {1.75, 2.75, -1.0, 1.0, -3.0, 1.75}},
         false,
         true,
         false,
         false},
        {{{0.625, 0.25, 0.375, 0.5, 0.625, 0.625},
          {1.75, 1.25, 1.5, -0.25, -0.25, -2.25},
          {-2.75, -2.5, 2.25, 0.75, -0.75, 0.5},
          {-1.75, 1.75, 2.75, 1.0, -0.75, 0.5}},
         false,
         false,
         false,
         true},
        {chyqmom_3d_points_on_a_rising_plane(), false, false, false, false},
    };
}

void test_chyqmom_three_coordinates_are_the_composition()
{
    // The reconstruction of three chyqmom coordinates is the composition of
    // the rules and the statistics, bit for bit, in every conditioning order,
    // for points that take each branch of the statistics in the order u, v, w
    // and other branches in other orders.
    for (const Chyqmom3DBranchCase& branch_case : chyqmom_3d_branch_cases())
    {
        const std::vector<double> tensor = chyqmom_3d_tensor(branch_case.points);
        std::vector<std::size_t> order{0, 1, 2};
        do
        {
            assert_chyqmom_3d_is_the_composition(reconstruct_chyqmom_3d(tensor, order), tensor, order);
        } while (std::next_permutation(order.begin(), order.end()));
    }
}

// Weighted points of the chyqmom coordinates at one value of a classical
// parent. Each point carries the weight of the cluster times its own. With
// two chyqmom coordinates, w is not read.
struct ChyqmomCluster
{
    double parent;
    double weight;
    ChyqmomPoints3D points;
};

ChyqmomPoints3D chyqmom_points_in_three_coordinates(const ChyqmomPoints& points)
{
    return {points.weights, points.u, points.v, std::vector<double>(points.weights.size(), 0.0)};
}

// The full tensor of moments of the clusters, with the parent as phase-space
// dimension 0 and the chyqmom coordinates as dimensions 1, 2 and, for three
// of them, 3.
std::vector<double> chyqmom_cluster_tensor(const std::vector<ChyqmomCluster>& clusters, const std::vector<std::size_t>& extents)
{
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (const ChyqmomCluster& cluster : clusters)
        {
            for (std::size_t point = 0; point < cluster.points.weights.size(); ++point)
            {
                double term = cluster.weight * cluster.points.weights[point] * std::pow(cluster.parent, static_cast<int>(index[0])) *
                              std::pow(cluster.points.u[point], static_cast<int>(index[1])) *
                              std::pow(cluster.points.v[point], static_cast<int>(index[2]));
                if (extents.size() == 4)
                {
                    term *= std::pow(cluster.points.w[point], static_cast<int>(index[3]));
                }
                values[flat] += term;
            }
        }
    }
    return values;
}

// The extents of a classical parent of node count N before two or three
// chyqmom coordinates.
std::vector<std::size_t> chyqmom_extents_under_a_parent(const std::size_t parent_node_count, const std::size_t chyqmom_count)
{
    std::vector<std::size_t> extents(1 + chyqmom_count, 5);
    extents[0] = 2 * parent_node_count;
    return extents;
}

// A classical parent of node count N, phase-space dimension 0, before two or
// three chyqmom coordinates, in the given conditioning order.
qmomkit::PhaseSpaceHierarchy chyqmom_hierarchy_under_a_parent(const std::size_t parent_node_count, const std::vector<std::size_t>& order)
{
    std::vector<qmomkit::QmomFamily> families(order.size(), qmomkit::QmomFamily::chyqmom);
    families[0] = qmomkit::QmomFamily::classical;
    std::vector<std::size_t> node_counts(order.size(), 2);
    node_counts[0] = parent_node_count;
    return {node_counts, order, families_of(families)};
}

// The reconstruction of the hierarchy of chyqmom_hierarchy_under_a_parent,
// with the active branch counts recorded, at diagnostic level detailed.
qmomkit::internal::RecursiveQuadratureResult reconstruct_chyqmom_under_a_parent(const std::vector<double>& tensor,
                                                                                const std::size_t parent_node_count, const std::size_t chyqmom_count,
                                                                                const std::vector<std::size_t>& order)
{
    qmomkit::internal::RecursiveQuadratureMomentDataRequest request = moment_data_request(
        chyqmom_hierarchy_under_a_parent(parent_node_count, order), {chyqmom_extents_under_a_parent(parent_node_count, chyqmom_count), tensor}, {},
        qmomkit::WheelerOptions{true}, qmomkit::CqmomDiagnosticLevel::detailed);
    request.record_active_branch_counts = true;
    return qmomkit::internal::compute_recursive_quadrature_from_moment_data(request);
}

// The rule of the classical parent from its moments of orders 0 to 2N - 1,
// with compute_conditional_quadrature as the root takes it, and the
// conditional moments of CHyQMOM at its nodes from
// solve_conditional_vandermonde_system, with the right-hand side of the parent
// orders below the number of nodes. The columns hold the moments of CHyQMOM in
// the order of the layout: M0, the orders 1 to 4 of each chyqmom coordinate in
// conditioning order, and the cross moments of the pairs in conditioning
// order.
struct ChyqmomConditionalMoments
{
    qmomkit::Quadrature1D parent;
    qmomkit::internal::DenseMatrix solution;
};

ChyqmomConditionalMoments chyqmom_conditional_moments(const std::vector<double>& tensor, const std::size_t parent_node_count,
                                                      const std::vector<std::size_t>& order)
{
    const std::size_t dimensions = order.size();
    const std::vector<std::size_t> extents = chyqmom_extents_under_a_parent(parent_node_count, dimensions - 1);
    std::vector<double> parent_moments;
    for (std::size_t parent_order = 0; parent_order < 2 * parent_node_count; ++parent_order)
    {
        qmomkit::MultiIndex index(dimensions, 0);
        index[0] = parent_order;
        parent_moments.push_back(tensor[qmomkit::flatten_multi_index(index, extents)]);
    }
    qmomkit::Quadrature1D parent =
        qmomkit::internal::compute_conditional_quadrature(qmomkit::MomentSet(parent_moments), parent_node_count, qmomkit::WheelerOptions{true}, 0.0);
    assert(parent.ok());

    std::vector<qmomkit::MultiIndex> chyqmom_set(1, qmomkit::MultiIndex(dimensions, 0));
    for (std::size_t level = 1; level < dimensions; ++level)
    {
        for (std::size_t moment_order = 1; moment_order <= 4; ++moment_order)
        {
            qmomkit::MultiIndex index(dimensions, 0);
            index[order[level]] = moment_order;
            chyqmom_set.push_back(index);
        }
    }
    for (std::size_t a = 1; a < dimensions; ++a)
    {
        for (std::size_t b = a + 1; b < dimensions; ++b)
        {
            qmomkit::MultiIndex index(dimensions, 0);
            index[order[a]] = 1;
            index[order[b]] = 1;
            chyqmom_set.push_back(index);
        }
    }
    const std::size_t parent_nodes = parent.weights.size();
    qmomkit::internal::DenseMatrix rhs(parent_nodes, chyqmom_set.size());
    for (std::size_t parent_order = 0; parent_order < parent_nodes; ++parent_order)
    {
        for (std::size_t column = 0; column < chyqmom_set.size(); ++column)
        {
            qmomkit::MultiIndex index = chyqmom_set[column];
            index[0] = parent_order;
            rhs(parent_order, column) = tensor[qmomkit::flatten_multi_index(index, extents)];
        }
    }
    qmomkit::internal::VandermondeSolveResult solve =
        qmomkit::internal::solve_conditional_vandermonde_system(parent.abscissas, parent.weights, rhs, {}, "singular");
    assert(solve.success);
    return {std::move(parent), std::move(solve.solution)};
}

// The conditional moments M0, ..., M4 of the chyqmom coordinate at the given
// position among the chyqmom coordinates in conditioning order, at one parent
// node.
qmomkit::MomentSet chyqmom_conditional_marginal(const ChyqmomConditionalMoments& conditional, const std::size_t node, const std::size_t chyqmom_axis)
{
    std::vector<double> values{conditional.solution(node, 0)};
    for (std::size_t moment_order = 1; moment_order <= 4; ++moment_order)
    {
        values.push_back(conditional.solution(node, (4 * chyqmom_axis) + moment_order));
    }
    return qmomkit::MomentSet(values);
}

// Checks that the reconstruction of a classical parent before chyqmom
// coordinates holds the terminal nodes built by hand from the same moments:
// the parent's rule and the conditional moments of
// chyqmom_conditional_moments, and at each parent node CHyQMOM composed as the
// root composes it without a parent, with the coordinate scales of the
// chyqmom coordinates, which cqmom_coordinate_scales gives the reconstruction.
// A terminal weight is the product of the weights of its nodes, the parent's
// first.
void assert_chyqmom_under_a_parent_is_the_composition(const qmomkit::internal::RecursiveQuadratureResult& result, const std::vector<double>& tensor,
                                                      const std::size_t parent_node_count, const std::vector<std::size_t>& order)
{
    const std::size_t dimensions = order.size();
    const std::vector<std::size_t> extents = chyqmom_extents_under_a_parent(parent_node_count, dimensions - 1);
    const qmomkit::WheelerOptions options{true};
    const ChyqmomConditionalMoments conditional = chyqmom_conditional_moments(tensor, parent_node_count, order);
    const qmomkit::Quadrature1D& parent = conditional.parent;
    const qmomkit::internal::DenseMatrix& solution = conditional.solution;
    const std::vector<double> scales = qmomkit::internal::cqmom_coordinate_scales(qmomkit::extract_cqmom_moments(
        {extents, tensor}, qmomkit::create_cqmom_moment_layout(chyqmom_hierarchy_under_a_parent(parent_node_count, order))));
    const std::size_t parent_nodes = parent.weights.size();
    std::vector<double> weights;
    std::vector<std::vector<double>> abscissas(dimensions);
    qmomkit::ConditioningPathTable paths;
    for (std::size_t node = 0; node < parent_nodes; ++node)
    {
        const auto marginal = [&conditional, node](const std::size_t chyqmom_axis)
        { return chyqmom_conditional_marginal(conditional, node, chyqmom_axis); };
        const std::size_t pairs_start = 1 + (4 * (dimensions - 1));
        const qmomkit::internal::ThreeNodeHyqmom first_level = qmomkit::internal::compute_three_node_hyqmom(marginal(0), options, scales[order[1]]);
        assert(first_level.quadrature.ok());
        if (dimensions == 3)
        {
            const qmomkit::internal::ChyqmomChildStatistics children =
                qmomkit::internal::compute_chyqmom_child_statistics(first_level, marginal(1), solution(node, pairs_start), options, scales[order[2]]);
            assert(children.status == qmomkit::QuadratureStatus::success);
            for (std::size_t first = 0; first < first_level.quadrature.weights.size(); ++first)
            {
                const qmomkit::Quadrature1D second_rule =
                    qmomkit::internal::three_node_hyqmom_from_statistics(children.children[first], children.on_boundary);
                assert(second_rule.ok());
                for (std::size_t second = 0; second < second_rule.weights.size(); ++second)
                {
                    weights.push_back(parent.weights[node] * first_level.quadrature.weights[first] * second_rule.weights[second]);
                    abscissas[0].push_back(parent.abscissas[node]);
                    abscissas[order[1]].push_back(first_level.quadrature.abscissas[first]);
                    abscissas[order[2]].push_back(second_rule.abscissas[second]);
                    paths.push_back(qmomkit::ConditioningPath({node, first, second}));
                }
            }
            continue;
        }
        const qmomkit::internal::ChyqmomPairStatistics pair = qmomkit::internal::compute_chyqmom_pair_statistics(
            first_level, marginal(1), marginal(2), solution(node, pairs_start), solution(node, pairs_start + 1), solution(node, pairs_start + 2),
            options, scales[order[2]], scales[order[3]]);
        assert(pair.second.status == qmomkit::QuadratureStatus::success && pair.third.status == qmomkit::QuadratureStatus::success);
        const double rho = pair.correlation;
        for (std::size_t first = 0; first < first_level.quadrature.weights.size(); ++first)
        {
            const qmomkit::internal::ThreeNodeStatistics& second_statistics = pair.second.children[first];
            const qmomkit::internal::ThreeNodeStatistics& third_statistics = pair.third.children[first];
            const qmomkit::Quadrature1D second_rule =
                qmomkit::internal::three_node_hyqmom_from_statistics(second_statistics, pair.second.on_boundary);
            assert(second_rule.ok());
            const double variance_product = second_statistics.variance * third_statistics.variance;
            const qmomkit::internal::ChyqmomChildStatistics middle = qmomkit::internal::compute_chyqmom_child_statistics(
                qmomkit::internal::ThreeNodeHyqmom{second_rule, second_statistics}, 1.0, third_statistics, pair.third.on_boundary,
                rho * std::sqrt(variance_product), variance_product * (1.0 - rho) * (1.0 + rho), std::abs(rho) == 1.0);
            for (std::size_t second = 0; second < second_rule.weights.size(); ++second)
            {
                const qmomkit::Quadrature1D third_rule =
                    qmomkit::internal::three_node_hyqmom_from_statistics(middle.children[second], middle.on_boundary);
                assert(third_rule.ok());
                for (std::size_t third = 0; third < third_rule.weights.size(); ++third)
                {
                    weights.push_back(parent.weights[node] * first_level.quadrature.weights[first] * second_rule.weights[second] *
                                      third_rule.weights[third]);
                    abscissas[0].push_back(parent.abscissas[node]);
                    abscissas[order[1]].push_back(first_level.quadrature.abscissas[first]);
                    abscissas[order[2]].push_back(second_rule.abscissas[second]);
                    abscissas[order[3]].push_back(third_rule.abscissas[third]);
                    paths.push_back(qmomkit::ConditioningPath({node, first, second, third}));
                }
            }
        }
    }
    assert(result.ok());
    assert(result.quadrature.weights() == weights);
    assert(result.quadrature.abscissas() == abscissas);
    assert(result.quadrature.terminal_paths() == paths);
}

// Clusters at the parent values -1/2, 1 and 1/4, each taking another branch
// of CHyQMOM: for two chyqmom coordinates none, the limiter and the
// projection, and for three none, the limiter of v and a conditional
// correlation beyond one. The first parent_node_count clusters are taken.
std::vector<ChyqmomCluster> chyqmom_clusters(const std::size_t parent_node_count, const std::size_t chyqmom_count)
{
    const std::vector<Chyqmom3DBranchCase> branch_cases = chyqmom_3d_branch_cases();
    const std::vector<ChyqmomCluster> clusters =
        chyqmom_count == 2 ? std::vector<ChyqmomCluster>{{-0.5, 0.5, chyqmom_points_in_three_coordinates(chyqmom_points_without_branch())},
                                                         {1.0, 0.25, chyqmom_points_in_three_coordinates(chyqmom_points_with_limiter())},
                                                         {0.25, 0.75, chyqmom_points_in_three_coordinates(chyqmom_points_with_projection())}}
                           : std::vector<ChyqmomCluster>{
                                 {-0.5, 0.5, branch_cases[0].points}, {1.0, 0.25, branch_cases[1].points}, {0.25, 0.75, branch_cases[6].points}};
    return {clusters.begin(), clusters.begin() + static_cast<std::ptrdiff_t>(parent_node_count)};
}

void test_chyqmom_under_a_classical_parent_is_the_composition()
{
    // Under a classical parent of node count 2 or 3, the reconstruction of two
    // or three chyqmom coordinates is, bit for bit, the composition of the
    // parent's rule, the conditional solve for the moments of CHyQMOM and
    // CHyQMOM at each parent node, in every order of the chyqmom coordinates.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        for (const std::size_t parent_node_count : {std::size_t{2}, std::size_t{3}})
        {
            const std::vector<double> tensor = chyqmom_cluster_tensor(chyqmom_clusters(parent_node_count, chyqmom_count),
                                                                      chyqmom_extents_under_a_parent(parent_node_count, chyqmom_count));
            std::vector<std::size_t> order(1 + chyqmom_count);
            std::iota(order.begin(), order.end(), 0);
            do
            {
                assert_chyqmom_under_a_parent_is_the_composition(reconstruct_chyqmom_under_a_parent(tensor, parent_node_count, chyqmom_count, order),
                                                                 tensor, parent_node_count, order);
            } while (std::next_permutation(order.begin() + 1, order.end()));
        }
    }
}

void test_chyqmom_under_a_reduced_classical_parent_holds_fewer_branches()
{
    // Clusters at two values of a classical parent of node count 3 put the
    // parent's moments on the boundary of its moment space, so the root holds
    // two nodes, and the first chyqmom level two branches, each with its record
    // and active branch count, found by path. The reconstruction is still the
    // composition.
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const std::vector<double> tensor =
            chyqmom_cluster_tensor(chyqmom_clusters(2, chyqmom_count), chyqmom_extents_under_a_parent(3, chyqmom_count));
        std::vector<std::size_t> order(1 + chyqmom_count);
        std::iota(order.begin(), order.end(), 0);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_under_a_parent(tensor, 3, chyqmom_count, order);
        assert_chyqmom_under_a_parent_is_the_composition(result, tensor, 3, order);
        for (const qmomkit::ConditioningPath& path : {qmomkit::ConditioningPath({0}), qmomkit::ConditioningPath({1})})
        {
            const auto record =
                std::find_if(result.diagnostics.begin(), result.diagnostics.end(),
                             [&path](const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& candidate) { return candidate.path == path; });
            assert(record != result.diagnostics.end() && record->conditioning_level == 1);
            const auto count = std::find_if(result.active_branch_counts.begin(), result.active_branch_counts.end(),
                                            [&path](const qmomkit::CqmomActiveBranchCount& candidate) { return candidate.parent_path == path; });
            assert(count != result.active_branch_counts.end() && count->conditioning_level == 1);
            assert(count->active_node_count == record->actual_node_count);
        }
        const auto root = std::find_if(result.active_branch_counts.begin(), result.active_branch_counts.end(),
                                       [](const qmomkit::CqmomActiveBranchCount& candidate) { return candidate.conditioning_level == 0; });
        assert(root != result.active_branch_counts.end() && root->active_node_count == 2 && root->configured_node_count == 3);
        assert(std::count_if(result.active_branch_counts.begin(), result.active_branch_counts.end(),
                             [](const qmomkit::CqmomActiveBranchCount& candidate) { return candidate.conditioning_level == 1; }) == 2);
    }
}

void test_chyqmom_under_a_classical_parent_takes_the_coordinate_scales()
{
    // Below a classical parent, the moments that CHyQMOM reads at a parent node
    // come from the conditional solve, so its rules take the coordinate scales
    // s, which raise the rounding bound of sigma(k, k) to at least
    // 100 epsilon M0 s^(2k). In the first case, the first chyqmom coordinate
    // lies on two points at the parent value -1, one of them split by 2^-20.
    // In the others, the coordinate under test lies at 0 plus or minus 2^-23
    // at the parent value -1 and at 4 at the parent value 1, which sets its
    // scale. The spread lies about ten times below the floor of the scale and
    // far above the rounding that the solve leaves. Both clusters weigh 1, so
    // that the rule of the parent is -1 and 1 exactly and the conditional
    // moments are the same in every build. With the scales, which the
    // reconstruction passes, every branch of that coordinate holds the rule of
    // the boundary, two nodes or one, and the reconstruction is the
    // composition with the scales. At the scale 0, the rule of the
    // coordinate's marginal holds more nodes. In the last two cases, v varies
    // little, so that the scale of v, which a swap of the second and third
    // scales or a lookup by level instead of phase-space dimension would pass,
    // also leaves the coordinate under test with more nodes.
    struct ScaleCase
    {
        std::vector<ChyqmomCluster> clusters;
        std::vector<std::size_t> order;
        std::size_t level;
        std::size_t boundary_nodes;
        std::optional<std::size_t> wrong_dimension;
    };
    const auto points_2d = [](std::vector<double> weights, std::vector<double> u, std::vector<double> v)
    { return chyqmom_points_in_three_coordinates({std::move(weights), std::move(u), std::move(v)}); };
    const double split = std::ldexp(1.0, -20);
    const double spread = std::ldexp(1.0, -23);
    const std::vector<double> even{0.5, 0.5, 0.5, 0.5};
    const std::vector<double> paired{0.25, 0.75, 0.75, 0.25};
    const std::vector<double> spread_points{spread, spread, -spread, -spread};
    const std::vector<double> constant{4.0, 4.0, 4.0, 4.0};
    const std::vector<double> small_at_minus_one{0.125, -0.125, 0.0, 0.0625};
    const std::vector<double> small_at_one{-0.125, 0.0625, 0.0, 0.125};
    const std::vector<ScaleCase> cases{
        {{{-1.0, 0.5, points_2d(even, {-0.5, 0.5, -0.5, 0.5 + split}, {0.25, -0.25, 0.5, 0.0})},
          {1.0, 0.5, points_2d(even, {3.5, 4.5, 3.5, 4.5}, {4.0, 4.5, 5.0, 4.25})}},
         {0, 1, 2},
         1,
         2,
         std::nullopt},
        {{{-1.0, 0.5, points_2d(paired, {-1.5, 0.5, -0.5, 1.0}, spread_points)}, {1.0, 0.5, points_2d(even, {3.0, 4.5, 3.5, 5.0}, constant)}},
         {0, 1, 2},
         2,
         1,
         std::nullopt},
        {{{-1.0, 0.5, {paired, {-1.5, 0.5, -0.5, 1.0}, spread_points, {-3.0, -4.5, -3.5, -2.5}}},
          {1.0, 0.5, {even, {3.0, 4.5, 3.5, 5.0}, constant, {1.5, 0.5, 2.0, 1.0}}}},
         {0, 1, 2, 3},
         2,
         1,
         std::nullopt},
        {{{-1.0, 0.5, {paired, {-1.5, 0.5, -0.5, 1.0}, small_at_minus_one, spread_points}},
          {1.0, 0.5, {even, {3.0, 4.5, 3.5, 5.0}, small_at_one, constant}}},
         {0, 1, 2, 3},
         3,
         1,
         2},
        {{{-1.0, 0.5, points_2d(paired, spread_points, small_at_minus_one)}, {1.0, 0.5, points_2d(even, constant, small_at_one)}},
         {0, 2, 1},
         2,
         1,
         2},
    };
    for (const ScaleCase& scale_case : cases)
    {
        const std::size_t chyqmom_count = scale_case.order.size() - 1;
        const std::vector<std::size_t> extents = chyqmom_extents_under_a_parent(2, chyqmom_count);
        const std::vector<double> tensor = chyqmom_cluster_tensor(scale_case.clusters, extents);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_under_a_parent(tensor, 2, chyqmom_count, scale_case.order);
        assert_chyqmom_under_a_parent_is_the_composition(result, tensor, 2, scale_case.order);
        std::size_t branches = 0;
        for (const qmomkit::CqmomActiveBranchCount& count : result.active_branch_counts)
        {
            if (count.conditioning_level == scale_case.level)
            {
                assert(count.active_node_count == scale_case.boundary_nodes);
                ++branches;
            }
        }
        assert(branches > 0);

        const ChyqmomConditionalMoments conditional = chyqmom_conditional_moments(tensor, 2, scale_case.order);
        assert(conditional.parent.weights.size() == 2);
        const std::vector<double> scales = qmomkit::internal::cqmom_coordinate_scales(qmomkit::extract_cqmom_moments(
            {extents, tensor}, qmomkit::create_cqmom_moment_layout(chyqmom_hierarchy_under_a_parent(2, scale_case.order))));
        const auto marginal_nodes = [&](const double scale)
        {
            std::size_t nodes = 0;
            for (std::size_t node = 0; node < 2; ++node)
            {
                const qmomkit::internal::ThreeNodeHyqmom rule = qmomkit::internal::compute_three_node_hyqmom(
                    chyqmom_conditional_marginal(conditional, node, scale_case.level - 1), qmomkit::WheelerOptions{true}, scale);
                assert(rule.quadrature.ok());
                nodes += rule.quadrature.weights.size();
            }
            return nodes;
        };
        assert(marginal_nodes(scales[scale_case.order[scale_case.level]]) == 2 * scale_case.boundary_nodes);
        assert(marginal_nodes(0.0) > 2 * scale_case.boundary_nodes);
        if (scale_case.wrong_dimension.has_value())
        {
            assert(marginal_nodes(scales[*scale_case.wrong_dimension]) > 2 * scale_case.boundary_nodes);
        }
    }
}

// The flags of the branch of the first chyqmom level with the given path, and
// whether a record of the second level below it carries chyqmom_limited or
// chyqmom_projected, the flags of the middle level with three chyqmom
// coordinates.
struct ChyqmomBranchFlags
{
    bool limited = false;
    bool projected = false;
    bool third_limited = false;
    bool third_projected = false;
    bool correlation_limited = false;
    bool middle_limited = false;
    bool middle_projected = false;

    bool operator==(const ChyqmomBranchFlags& other) const
    {
        return limited == other.limited && projected == other.projected && third_limited == other.third_limited &&
               third_projected == other.third_projected && correlation_limited == other.correlation_limited &&
               middle_limited == other.middle_limited && middle_projected == other.middle_projected;
    }
};

ChyqmomBranchFlags chyqmom_branch_flags(const qmomkit::internal::RecursiveQuadratureResult& result, const qmomkit::ConditioningPath& path)
{
    ChyqmomBranchFlags flags;
    bool found = false;
    for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record : result.diagnostics)
    {
        if (record.path == path)
        {
            flags.limited = record.chyqmom_limited;
            flags.projected = record.chyqmom_projected;
            flags.third_limited = record.chyqmom_third_limited;
            flags.third_projected = record.chyqmom_third_projected;
            flags.correlation_limited = record.chyqmom_correlation_limited;
            found = true;
        }
        else if (record.path.size() == path.size() + 1 &&
                 std::equal(path.node_indices_by_level().begin(), path.node_indices_by_level().end(), record.path.node_indices_by_level().begin()))
        {
            flags.middle_limited = flags.middle_limited || record.chyqmom_limited;
            flags.middle_projected = flags.middle_projected || record.chyqmom_projected;
        }
    }
    assert(found);
    return flags;
}

void test_chyqmom_under_a_classical_parent_flags_each_parent_node()
{
    // Under a classical parent, the record of each branch of the first chyqmom
    // level carries the flags of the statistics that it computed from the
    // conditional moments of its own parent node, and with three chyqmom
    // coordinates, the records of the second level below it carry the flags
    // of the middle level there. Each parent node holds a cluster whose points
    // take a branch, and the flags at the node are those that the chyqmom
    // coordinates alone give the cluster's points, among them the flag of the
    // branch that the cluster takes. In each pair, the two parent nodes
    // differ: no branch and the limiter, the projection and no branch, no
    // branch and a correlation set to +1 or -1, and the limiter of the third
    // coordinate and the projection of the middle level.
    const std::vector<Chyqmom3DBranchCase> branch_cases = chyqmom_3d_branch_cases();
    const std::vector<std::vector<ChyqmomCluster>> pairs{
        {{-0.5, 0.5, chyqmom_points_in_three_coordinates(chyqmom_points_without_branch())},
         {1.0, 0.25, chyqmom_points_in_three_coordinates(chyqmom_points_with_limiter())}},
        {{-0.5, 0.5, chyqmom_points_in_three_coordinates(chyqmom_points_with_projection())},
         {1.0, 0.25, chyqmom_points_in_three_coordinates(chyqmom_points_without_branch())}},
        {{-0.5, 0.5, branch_cases[0].points}, {1.0, 0.25, branch_cases[6].points}},
        {{-0.5, 0.5, branch_cases[2].points}, {1.0, 0.25, branch_cases[5].points}},
    };
    for (std::size_t pair = 0; pair < pairs.size(); ++pair)
    {
        const std::size_t chyqmom_count = pair < 2 ? 2 : 3;
        std::vector<std::size_t> order(1 + chyqmom_count);
        std::iota(order.begin(), order.end(), 0);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_under_a_parent(
            chyqmom_cluster_tensor(pairs[pair], chyqmom_extents_under_a_parent(2, chyqmom_count)), 2, chyqmom_count, order);
        assert(result.ok());
        std::vector<ChyqmomBranchFlags> flags_by_node;
        for (std::size_t node = 0; node < 2; ++node)
        {
            const ChyqmomPoints3D& points = pairs[pair][node].points;
            const qmomkit::internal::RecursiveQuadratureResult alone =
                chyqmom_count == 2 ? reconstruct_chyqmom_block(chyqmom_tensor({points.weights, points.u, points.v}), {0, 1})
                                   : reconstruct_chyqmom_3d(chyqmom_3d_tensor(points), {0, 1, 2});
            flags_by_node.push_back(chyqmom_branch_flags(result, qmomkit::ConditioningPath({node})));
            assert(flags_by_node.back() == chyqmom_branch_flags(alone, qmomkit::ConditioningPath()));
        }
        assert(!(flags_by_node[0] == flags_by_node[1]));
        assert(pair != 0 || (!flags_by_node[0].limited && flags_by_node[1].limited));
        assert(pair != 1 || (flags_by_node[0].projected && !flags_by_node[1].projected));
        assert(pair != 2 || (!flags_by_node[0].correlation_limited && flags_by_node[1].correlation_limited));
        assert(pair != 3 || (flags_by_node[0].third_limited && !flags_by_node[0].middle_projected && flags_by_node[1].middle_projected));
    }
}

void test_chyqmom_three_coordinates_degenerate_branches_hold_fewer_nodes()
{
    // A constant u gives a first level of one node, a constant v branches of v
    // with one node each, a constant w branches of w with one node each, and
    // points on a line, with v and w linear in u, branches of v and of w with
    // one node each. The record of a branch with fewer than three nodes marks
    // it as reduced, and the base node count of a branch is 2 when it holds
    // three nodes and its number of nodes otherwise. Every branch has one
    // record and one active count, found by its path.
    struct DegenerateCase
    {
        ChyqmomPoints3D points;
        std::vector<std::size_t> levels_of_one_node;
    };
    const std::vector<DegenerateCase> cases{
        {chyqmom_3d_points_with_constant_u(), {0}},
        {chyqmom_3d_points_with_constant_v(), {1}},
        {chyqmom_3d_points_with_constant_w(), {2}},
        {chyqmom_3d_points_on_a_line(), {1, 2}},
    };
    const std::vector<std::size_t> order{0, 1, 2};
    for (const DegenerateCase& degenerate : cases)
    {
        const std::vector<double> tensor = chyqmom_3d_tensor(degenerate.points);
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(tensor, order);
        assert_chyqmom_3d_is_the_composition(result, tensor, order);
        assert(result.diagnostics.size() == result.active_branch_counts.size());
        for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record : result.diagnostics)
        {
            const auto count =
                std::find_if(result.active_branch_counts.begin(), result.active_branch_counts.end(),
                             [&record](const qmomkit::CqmomActiveBranchCount& candidate) { return candidate.parent_path == record.path; });
            assert(count != result.active_branch_counts.end() && count->conditioning_level == record.conditioning_level);
            const std::size_t held = record.actual_node_count;
            if (std::find(degenerate.levels_of_one_node.begin(), degenerate.levels_of_one_node.end(), record.conditioning_level) !=
                degenerate.levels_of_one_node.end())
            {
                assert(held == 1);
            }
            assert(record.requested_node_count == 3 && record.adaptive_node_count_reduced == (held < 3));
            assert(count->configured_node_count == 3 && count->active_node_count == held);
            assert(count->base_node_count == (held == 3 ? 2 : held));
        }
    }
}

void test_chyqmom_three_coordinates_first_level_failure_is_reported_in_the_first_coordinate()
{
    // A negative M_{0,0,0} fails the three-node rule of the first coordinate in
    // conditioning order. The reconstruction fails at the root, in the first
    // coordinate, with the status and message of the rule, in every
    // conditioning order.
    std::vector<double> tensor = chyqmom_3d_tensor(chyqmom_3d_points_without_branch());
    tensor[qmomkit::flatten_multi_index({0, 0, 0}, {5, 5, 5})] = -1.0;
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        const qmomkit::internal::ThreeNodeHyqmom rule =
            qmomkit::internal::compute_three_node_hyqmom(chyqmom_3d_coordinate_moments(tensor, order[0]), qmomkit::WheelerOptions{true});
        assert(!rule.quadrature.ok());

        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(tensor, order);
        assert(result.status == qmomkit::internal::RecursiveQuadratureStatus::wheeler_failed);
        assert(result.message == rule.quadrature.message);
        assert(result.failed_conditioning_level == 0 && result.failed_path == qmomkit::ConditioningPath());
        assert(result.diagnostics.size() == 1);
        const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record = result.diagnostics.front();
        assert(record.conditioning_level == 0 && record.phase_space_dimension == order[0] && record.path == qmomkit::ConditioningPath());
        assert(record.wheeler_status == rule.quadrature.status && record.message == rule.quadrature.message);
    } while (std::next_permutation(order.begin(), order.end()));
}

void test_chyqmom_three_coordinates_ignore_previous_active_counts()
{
    // The active counts of a reconstruction whose branches of v and w hold one
    // node each do not limit those of a later reconstruction, which hold three
    // nodes each, as without active counts.
    const std::vector<std::size_t> order{0, 1, 2};
    const qmomkit::internal::RecursiveQuadratureResult reduced = reconstruct_chyqmom_3d(chyqmom_3d_tensor(chyqmom_3d_points_on_a_line()), order);
    assert(reduced.ok() && reduced.quadrature.weights().size() == 3);
    const std::vector<double> tensor = chyqmom_3d_tensor(chyqmom_3d_branch_cases().front().points);
    const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(tensor, order, reduced.active_branch_counts);
    assert_chyqmom_3d_is_the_composition(result, tensor, order);
    assert(result.quadrature.weights().size() == 27);
}

void test_chyqmom_three_coordinates_flags_follow_the_statistics_they_mark()
{
    // The record of u carries the limited and projected flags of the
    // statistics of v, the record of each branch of v those of the statistics
    // of w that its middle level computes, and the records of w carry neither.
    const std::vector<std::size_t> order{0, 1, 2};
    for (const Chyqmom3DBranchCase& branch_case : chyqmom_3d_branch_cases())
    {
        const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(chyqmom_3d_tensor(branch_case.points), order);
        assert(result.ok());
        bool middle_limited = false;
        bool middle_projected = false;
        for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record : result.diagnostics)
        {
            if (record.conditioning_level == 0)
            {
                assert(record.chyqmom_limited == branch_case.limited && record.chyqmom_projected == branch_case.projected);
            }
            else if (record.conditioning_level == 1)
            {
                middle_limited = middle_limited || record.chyqmom_limited;
                middle_projected = middle_projected || record.chyqmom_projected;
            }
            else
            {
                assert(!record.chyqmom_limited && !record.chyqmom_projected);
            }
        }
        assert(middle_limited == branch_case.middle_limited && middle_projected == branch_case.middle_projected);
    }
}

void test_chyqmom_three_coordinates_third_flags_are_those_of_the_swapped_order()
{
    // In the conditioning order (a, b, c), the statistics of the third
    // coordinate at the nodes of the first are the 2D child statistics of the
    // pair (a, c), which the order (a, c, b) computes as those of its second
    // coordinate. The record of the first coordinate therefore carries in
    // chyqmom_third_limited and chyqmom_third_projected the flags that the
    // order (a, c, b) carries in chyqmom_limited and chyqmom_projected, for the
    // points of every branch and the plane w = 1/4 + 2 v, in every conditioning
    // order. Each of the two flags is set for at least one input.
    std::vector<ChyqmomPoints3D> inputs{chyqmom_3d_points_on_a_rising_plane_of_v()};
    for (const Chyqmom3DBranchCase& branch_case : chyqmom_3d_branch_cases())
    {
        inputs.push_back(branch_case.points);
    }
    bool third_limited_set = false;
    bool third_projected_set = false;
    for (const ChyqmomPoints3D& points : inputs)
    {
        const std::vector<double> tensor = chyqmom_3d_tensor(points);
        std::vector<std::size_t> order{0, 1, 2};
        do
        {
            const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(tensor, order);
            const qmomkit::internal::RecursiveQuadratureResult swapped = reconstruct_chyqmom_3d(tensor, {order[0], order[2], order[1]});
            assert(result.ok() && swapped.ok());
            const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record = result.diagnostics.front();
            const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& swapped_record = swapped.diagnostics.front();
            assert(record.conditioning_level == 0 && swapped_record.conditioning_level == 0);
            assert(record.chyqmom_third_limited == swapped_record.chyqmom_limited);
            assert(record.chyqmom_third_projected == swapped_record.chyqmom_projected);
            third_limited_set = third_limited_set || record.chyqmom_third_limited;
            third_projected_set = third_projected_set || record.chyqmom_third_projected;
        } while (std::next_permutation(order.begin(), order.end()));
    }
    assert(third_limited_set && third_projected_set);
}

void test_chyqmom_three_coordinates_correlation_flag_marks_a_correlation_beyond_its_bound()
{
    // On the plane w = 1/4 - u/2 + 2 v, the quotient of eq. 30 (Patel,
    // Desjardins & Fox 2019) exceeds one in magnitude by more than its rounding
    // bound in every conditioning order, and the record of the first coordinate
    // carries chyqmom_correlation_limited. The points of the other branches,
    // the plane w = 1/4 + 2 v, whose quotient lies within its rounding bound of
    // one, and the degenerate inputs, a constant u, v or w and points on a
    // line, do not set it. No record other than that of the first
    // coordinate carries any of the three flags that only three chyqmom
    // coordinates set.
    std::vector<std::pair<ChyqmomPoints3D, bool>> inputs{
        {chyqmom_3d_points_on_a_rising_plane(), true}, {chyqmom_3d_points_on_a_rising_plane_of_v(), false},
        {chyqmom_3d_points_with_constant_u(), false},  {chyqmom_3d_points_with_constant_v(), false},
        {chyqmom_3d_points_with_constant_w(), false},  {chyqmom_3d_points_on_a_line(), false}};
    const std::vector<Chyqmom3DBranchCase> branch_cases = chyqmom_3d_branch_cases();
    // The last of the branch cases is the plane w = 1/4 - u/2 + 2 v.
    for (std::size_t index = 0; index + 1 < branch_cases.size(); ++index)
    {
        inputs.emplace_back(branch_cases[index].points, false);
    }
    for (const auto& [points, correlation_limited] : inputs)
    {
        const std::vector<double> tensor = chyqmom_3d_tensor(points);
        std::vector<std::size_t> order{0, 1, 2};
        do
        {
            const qmomkit::internal::RecursiveQuadratureResult result = reconstruct_chyqmom_3d(tensor, order);
            assert(result.ok());
            for (const qmomkit::internal::RecursiveQuadratureBranchDiagnostics& record : result.diagnostics)
            {
                if (record.conditioning_level == 0)
                {
                    assert(record.chyqmom_correlation_limited == correlation_limited);
                }
                else
                {
                    assert(!record.chyqmom_third_limited && !record.chyqmom_third_projected && !record.chyqmom_correlation_limited);
                }
            }
        } while (std::next_permutation(order.begin(), order.end()));
    }
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"flat_multi_index_round_trip", test_flat_multi_index_round_trip},
            {"enumerate_multi_indices_row_major", test_enumerate_multi_indices_row_major},
            {"branch_local_layout_identity_wheeler_and_rhs_offsets", test_branch_local_layout_identity_wheeler_and_rhs_offsets},
            {"branch_local_layout_non_identity_wheeler_and_rhs_offsets", test_branch_local_layout_non_identity_wheeler_and_rhs_offsets},
            {"branch_local_layout_unequal_node_counts_and_adaptive_child_case", test_branch_local_layout_unequal_node_counts_and_adaptive_child_case},
            {"moment_data_recursive_rejects_missing_values", test_moment_data_recursive_rejects_missing_values},
            {"moment_data_recursive_rejects_non_finite_values", test_moment_data_recursive_rejects_non_finite_values},
            {"moment_data_recursive_rejects_incompatible_layout", test_moment_data_recursive_rejects_incompatible_layout},
            {"recursive_bounded_support_accepts_feasible_branch", test_recursive_bounded_support_accepts_feasible_branch},
            {"recursive_shifted_bounded_support_accepts_feasible_fixed_branch", test_recursive_shifted_bounded_support_accepts_feasible_fixed_branch},
            {"recursive_shifted_bounded_support_rejects_fixed_and_reduces_adaptive",
             test_recursive_shifted_bounded_support_rejects_fixed_and_reduces_adaptive},
            {"recursive_rejects_prepared_metadata_of_the_other_adaptivity", test_recursive_rejects_prepared_metadata_of_the_other_adaptivity},
            {"recursive_bounded_support_rejects_fixed_infeasible_count", test_recursive_bounded_support_rejects_fixed_infeasible_count},
            {"recursive_bounded_support_adaptive_falls_back_to_supported_count",
             test_recursive_bounded_support_adaptive_falls_back_to_supported_count},
            {"recursive_bounded_support_adaptive_two_node_uses_span_separation",
             test_recursive_bounded_support_adaptive_two_node_uses_span_separation},
            {"recursive_bounded_support_adaptive_applies_relative_weight_check",
             test_recursive_bounded_support_adaptive_applies_relative_weight_check},
            {"recursive_bounded_support_rejects_growth_and_preserves_current_count",
             test_recursive_bounded_support_rejects_growth_and_preserves_current_count},
            {"recursive_bounded_support_reports_the_count_tried_for_a_rule_of_fewer_points",
             test_recursive_bounded_support_reports_the_count_tried_for_a_rule_of_fewer_points},
            {"recursive_bounded_support_growth_counts_only_with_one_node_more", test_recursive_bounded_support_growth_counts_only_with_one_node_more},
            {"recursive_bounded_support_uses_phase_space_coordinate_index", test_recursive_bounded_support_uses_phase_space_coordinate_index},
            {"fixed_public_terminal_paths_align_with_physical_storage", test_fixed_public_terminal_paths_align_with_physical_storage},
            {"recursive_bounded_support_applies_to_conditional_phase_space_dimension",
             test_recursive_bounded_support_applies_to_conditional_phase_space_dimension},
            {"recursive_bounded_support_returned_node_tolerance_and_no_clipping",
             test_recursive_bounded_support_returned_node_tolerance_and_no_clipping},
            {"one_dimensional_hierarchy_reduces_to_stage_1_ordering", test_one_dimensional_hierarchy_reduces_to_stage_1_ordering},
            {"two_dimensional_hierarchy_indexing", test_two_dimensional_hierarchy_indexing},
            {"three_dimensional_hierarchy_indexing", test_three_dimensional_hierarchy_indexing},
            {"non_uniform_node_counts", test_non_uniform_node_counts},
            {"identity_conditioning_order_matches_phase_space_order", test_identity_conditioning_order_matches_phase_space_order},
            {"non_identity_conditioning_order_controls_recursive_traversal", test_non_identity_conditioning_order_controls_recursive_traversal},
            {"reversed_conditioning_order_controls_recursive_traversal", test_reversed_conditioning_order_controls_recursive_traversal},
            {"conditioning_path_table_round_trips_and_views_rows", test_conditioning_path_table_round_trips_and_views_rows},
            {"conditioning_path_table_rejects_uneven_depth_and_checks_bounds", test_conditioning_path_table_rejects_uneven_depth_and_checks_bounds},
            {"conditioning_path_table_grows_iterates_and_compares", test_conditioning_path_table_grows_iterates_and_compares},
            {"conditioning_path_view_maps_to_phase_space_node_index", test_conditioning_path_view_maps_to_phase_space_node_index},
            {"conditioning_path_maps_to_phase_space_node_index", test_conditioning_path_maps_to_phase_space_node_index},
            {"invalid_hierarchy_inputs", test_invalid_hierarchy_inputs},
            {"all_classical_hierarchies_hold_empty_families", test_all_classical_hierarchies_hold_empty_families},
            {"maximum_node_counts_of_classical_coordinates_are_the_node_counts",
             test_maximum_node_counts_of_classical_coordinates_are_the_node_counts},
            {"hierarchy_families_of_the_wrong_length_are_rejected", test_hierarchy_families_of_the_wrong_length_are_rejected},
            {"hyperbolic_coordinates_hold_one_node_more", test_hyperbolic_coordinates_hold_one_node_more},
            {"same_hierarchy_compares_families", test_same_hierarchy_compares_families},
            {"hierarchy_accepts_a_generalized_coordinate", test_hierarchy_accepts_a_generalized_coordinate},
            {"generalized_parent_layout_holds_the_parent_orders_below_its_node_count",
             test_generalized_parent_layout_holds_the_parent_orders_below_its_node_count},
            {"generalized_parent_has_child_cases_for_one_to_its_node_count", test_generalized_parent_has_child_cases_for_one_to_its_node_count},
            {"children_of_a_continued_generalized_branch_come_from_the_gcqmom_solve",
             test_children_of_a_continued_generalized_branch_come_from_the_gcqmom_solve},
            {"generalized_lognormal_parent_with_far_continued_nodes_conditions_its_children",
             test_generalized_lognormal_parent_with_far_continued_nodes_conditions_its_children},
            {"hierarchy_rejects_a_generalized_node_count_not_above_the_node_count",
             test_hierarchy_rejects_a_generalized_node_count_not_above_the_node_count},
            {"same_hierarchy_compares_the_generalized_settings", test_same_hierarchy_compares_the_generalized_settings},
            {"hierarchy_accepts_two_chyqmom_coordinates", test_hierarchy_accepts_two_chyqmom_coordinates},
            {"hierarchy_accepts_three_chyqmom_coordinates", test_hierarchy_accepts_three_chyqmom_coordinates},
            {"hierarchy_rejects_invalid_chyqmom_coordinates", test_hierarchy_rejects_invalid_chyqmom_coordinates},
            {"hierarchy_accepts_chyqmom_coordinates_under_classical_coordinates",
             test_hierarchy_accepts_chyqmom_coordinates_under_classical_coordinates},
            {"hierarchy_refuses_chyqmom_coordinates_that_are_not_last", test_hierarchy_refuses_chyqmom_coordinates_that_are_not_last},
            {"hierarchy_refuses_parents_that_are_not_classical", test_hierarchy_refuses_parents_that_are_not_classical},
            {"same_hierarchy_distinguishes_chyqmom_from_hyperbolic", test_same_hierarchy_distinguishes_chyqmom_from_hyperbolic},
            {"hyperbolic_coordinates_change_the_required_moments", test_hyperbolic_coordinates_change_the_required_moments},
            {"branch_layouts_below_a_hyperbolic_coordinate", test_branch_layouts_below_a_hyperbolic_coordinate},
            {"chyqmom_layout_holds_the_ten_moments_of_the_block", test_chyqmom_layout_holds_the_ten_moments_of_the_block},
            {"chyqmom_root_layout_has_no_child_cases", test_chyqmom_root_layout_has_no_child_cases},
            {"chyqmom_layout_holds_the_sixteen_moments", test_chyqmom_layout_holds_the_sixteen_moments},
            {"chyqmom_root_layout_of_three_coordinates_has_no_child_cases", test_chyqmom_root_layout_of_three_coordinates_has_no_child_cases},
            {"chyqmom_layout_under_classical_coordinates_holds_every_parent_order",
             test_chyqmom_layout_under_classical_coordinates_holds_every_parent_order},
            {"chyqmom_root_layout_under_a_classical_parent_conditions_the_chyqmom_moments",
             test_chyqmom_root_layout_under_a_classical_parent_conditions_the_chyqmom_moments},
            {"chyqmom_block_requires_adaptive_node_counts", test_chyqmom_block_requires_adaptive_node_counts},
            {"chyqmom_coordinates_take_no_abscissa_bounds", test_chyqmom_coordinates_take_no_abscissa_bounds},
            {"recursive_adaptive_reduces_roundoff_deterministic_hyperbolic_branch",
             test_recursive_adaptive_reduces_roundoff_deterministic_hyperbolic_branch},
            {"generalized_branch_inverts_at_its_coordinate_scale", test_generalized_branch_inverts_at_its_coordinate_scale},
            {"one_dimensional_generalized_hierarchy_returns_the_quadrature_of_compute_qmom",
             test_one_dimensional_generalized_hierarchy_returns_the_quadrature_of_compute_qmom},
            {"generalized_branch_is_reduced_unless_it_holds_the_rule_of_its_requested_base",
             test_generalized_branch_is_reduced_unless_it_holds_the_rule_of_its_requested_base},
            {"normal_generalized_coordinate_takes_no_abscissa_bounds", test_normal_generalized_coordinate_takes_no_abscissa_bounds},
            {"generalized_branch_reports_its_abscissa_bounds", test_generalized_branch_reports_its_abscissa_bounds},
            {"fixed_generalized_branch_on_the_boundary_fails", test_fixed_generalized_branch_on_the_boundary_fails},
            {"generalized_branch_requests_its_recorded_base_node_count", test_generalized_branch_requests_its_recorded_base_node_count},
            {"generalized_branch_grows_one_base_node_at_a_time", test_generalized_branch_grows_one_base_node_at_a_time},
            {"generalized_branch_keeps_its_reconstruction_when_growth_fails", test_generalized_branch_keeps_its_reconstruction_when_growth_fails},
            {"recursive_adaptive_validates_the_base_node_counts_of_generalized_records",
             test_recursive_adaptive_validates_the_base_node_counts_of_generalized_records},
            {"generalized_options_of_classical_coordinates_are_accepted", test_generalized_options_of_classical_coordinates_are_accepted},
            {"hierarchy_with_families_validates_node_counts_and_conditioning_order",
             test_hierarchy_with_families_validates_node_counts_and_conditioning_order},
            {"same_hierarchy_compares_node_counts_and_conditioning_order", test_same_hierarchy_compares_node_counts_and_conditioning_order},
            {"invalid_index_inputs", test_invalid_index_inputs},
            {"recursive_failure_diagnostics_identify_failing_branch", test_recursive_failure_diagnostics_identify_failing_branch},
            {"recursive_dense_and_bp_equivalence_fixed", test_recursive_dense_and_bp_equivalence_fixed},
            {"recursive_dense_and_pivoted_qr_equivalence_fixed", test_recursive_dense_and_pivoted_qr_equivalence_fixed},
            {"recursive_dense_and_svd_equivalence_fixed", test_recursive_dense_and_svd_equivalence_fixed},
            {"recursive_dense_and_moore_penrose_equivalence_fixed", test_recursive_dense_and_moore_penrose_equivalence_fixed},
            {"recursive_moore_penrose_rcond_changes_conditional_reconstruction",
             test_recursive_moore_penrose_rcond_changes_conditional_reconstruction},
            {"coordinate_scales_fall_back_from_rms_to_mean_to_one", test_coordinate_scales_fall_back_from_rms_to_mean_to_one},
            {"recursive_bp_success_independent_of_diagnostic_level", test_recursive_bp_success_independent_of_diagnostic_level},
            {"recursive_automatic_uses_plain_bp_for_small_branches", test_recursive_automatic_uses_plain_bp_for_small_branches},
            {"recursive_automatic_independent_of_diagnostic_level", test_recursive_automatic_independent_of_diagnostic_level},
            {"recursive_dense_and_bp_equivalence_adaptive", test_recursive_dense_and_bp_equivalence_adaptive},
            {"recursive_adaptive_reduces_roundoff_deterministic_mixed_affine_branch",
             test_recursive_adaptive_reduces_roundoff_deterministic_mixed_affine_branch},
            {"recursive_adaptive_reduces_roundoff_branch_with_bounded_support", test_recursive_adaptive_reduces_roundoff_branch_with_bounded_support},
            {"recursive_adaptive_records_active_counts_in_parent_path_order", test_recursive_adaptive_records_active_counts_in_parent_path_order},
            {"recursive_adaptive_records_base_node_counts", test_recursive_adaptive_records_base_node_counts},
            {"recursive_adaptive_validates_supplied_active_counts", test_recursive_adaptive_validates_supplied_active_counts},
            {"recursive_reconstruction_does_not_depend_on_number_density", test_recursive_reconstruction_does_not_depend_on_number_density},
            {"recursive_bp_failure_independent_of_diagnostic_level", test_recursive_bp_failure_independent_of_diagnostic_level},
            {"public_cqmom_bp_success_independent_of_diagnostic_level", test_public_cqmom_bp_success_independent_of_diagnostic_level},
            {"multi_index_table_round_trips_and_views_rows", test_multi_index_table_round_trips_and_views_rows},
            {"multi_index_table_storage_is_contiguous_and_row_major", test_multi_index_table_storage_is_contiguous_and_row_major},
            {"multi_index_table_accepts_flat_storage_and_rejects_ragged_input", test_multi_index_table_accepts_flat_storage_and_rejects_ragged_input},
            {"multi_index_table_grows_and_compares", test_multi_index_table_grows_and_compares},
            {"multi_index_table_iterates_and_finds_rows", test_multi_index_table_iterates_and_finds_rows},
            {"multi_index_table_matches_enumerate_multi_indices", test_multi_index_table_matches_enumerate_multi_indices},
            {"gcqmom_solve_interpolates_the_solved_rows_with_hat_functions", test_gcqmom_solve_interpolates_the_solved_rows_with_hat_functions},
            {"gcqmom_solve_answers_the_moments_of_the_parent_with_ones", test_gcqmom_solve_answers_the_moments_of_the_parent_with_ones},
            {"gcqmom_solve_fails_on_a_singular_system", test_gcqmom_solve_fails_on_a_singular_system},
            {"gcqmom_diagnostics_are_those_of_the_scaled_system", test_gcqmom_diagnostics_are_those_of_the_scaled_system},
            {"gcqmom_diagnostics_stay_empty_below_detailed", test_gcqmom_diagnostics_stay_empty_below_detailed},
            {"chyqmom_children_reproduce_the_central_moments_of_eq_41", test_chyqmom_children_reproduce_the_central_moments_of_eq_41},
            {"chyqmom_limiter_keeps_the_moments_and_zeroes_one_conditional_variance",
             test_chyqmom_limiter_keeps_the_moments_and_zeroes_one_conditional_variance},
            {"chyqmom_projection_lands_on_the_realizability_curve", test_chyqmom_projection_lands_on_the_realizability_curve},
            {"chyqmom_projection_stays_finite_for_a_large_skewness", test_chyqmom_projection_stays_finite_for_a_large_skewness},
            {"chyqmom_constant_second_coordinate_gives_its_mean_at_every_node", test_chyqmom_constant_second_coordinate_gives_its_mean_at_every_node},
            {"chyqmom_first_level_of_one_node_gives_the_second_marginal", test_chyqmom_first_level_of_one_node_gives_the_second_marginal},
            {"chyqmom_perfect_correlation_gives_zero_conditional_variances", test_chyqmom_perfect_correlation_gives_zero_conditional_variances},
            {"chyqmom_strong_correlation_far_from_zero_takes_the_general_case", test_chyqmom_strong_correlation_far_from_zero_takes_the_general_case},
            {"chyqmom_second_coordinate_below_the_boundary_takes_the_classical_selection",
             test_chyqmom_second_coordinate_below_the_boundary_takes_the_classical_selection},
            {"chyqmom_child_statistics_report_failures_of_the_second_coordinate",
             test_chyqmom_child_statistics_report_failures_of_the_second_coordinate},
            {"chyqmom_child_statistics_are_exact_under_power_of_two_scaling", test_chyqmom_child_statistics_are_exact_under_power_of_two_scaling},
            {"chyqmom_child_statistics_from_statistics_match_those_from_moments",
             test_chyqmom_child_statistics_from_statistics_match_those_from_moments},
            {"chyqmom_child_statistics_from_statistics_give_the_mean_for_a_zero_second_variance",
             test_chyqmom_child_statistics_from_statistics_give_the_mean_for_a_zero_second_variance},
            {"chyqmom_child_statistics_from_statistics_give_the_second_statistics_for_a_first_rule_of_one_node",
             test_chyqmom_child_statistics_from_statistics_give_the_second_statistics_for_a_first_rule_of_one_node},
            {"chyqmom_child_statistics_from_statistics_give_the_line_for_a_perfect_correlation",
             test_chyqmom_child_statistics_from_statistics_give_the_line_for_a_perfect_correlation},
            {"chyqmom_child_statistics_from_statistics_reproduce_the_central_moments_of_eq_41",
             test_chyqmom_child_statistics_from_statistics_reproduce_the_central_moments_of_eq_41},
            {"chyqmom_pair_statistics_are_the_child_statistics_of_both_pairs", test_chyqmom_pair_statistics_are_the_child_statistics_of_both_pairs},
            {"chyqmom_pair_correlation_reproduces_the_cross_moment_of_v_and_w", test_chyqmom_pair_correlation_reproduces_the_cross_moment_of_v_and_w},
            {"chyqmom_pair_correlation_of_a_first_level_of_one_node_is_that_of_v_and_w",
             test_chyqmom_pair_correlation_of_a_first_level_of_one_node_is_that_of_v_and_w},
            {"chyqmom_pair_correlation_is_zero_for_a_zero_denominator", test_chyqmom_pair_correlation_is_zero_for_a_zero_denominator},
            {"chyqmom_pair_correlation_beyond_one_is_set_to_one", test_chyqmom_pair_correlation_beyond_one_is_set_to_one},
            {"chyqmom_pair_correlation_within_rounding_of_one_is_set_to_one", test_chyqmom_pair_correlation_within_rounding_of_one_is_set_to_one},
            {"chyqmom_pair_statistics_report_failures_in_order", test_chyqmom_pair_statistics_report_failures_in_order},
            {"chyqmom_pair_statistics_are_exact_under_power_of_two_scaling", test_chyqmom_pair_statistics_are_exact_under_power_of_two_scaling},
            {"chyqmom_child_statistics_at_the_second_scale_give_the_mean_for_a_constant",
             test_chyqmom_child_statistics_at_the_second_scale_give_the_mean_for_a_constant},
            {"chyqmom_pair_statistics_pass_each_scale_to_its_coordinate", test_chyqmom_pair_statistics_pass_each_scale_to_its_coordinate},
            {"chyqmom_block_composes_the_three_node_rules", test_chyqmom_block_composes_the_three_node_rules},
            {"chyqmom_degenerate_branches_hold_fewer_nodes", test_chyqmom_degenerate_branches_hold_fewer_nodes},
            {"chyqmom_first_level_failure_is_reported_in_the_first_coordinate", test_chyqmom_first_level_failure_is_reported_in_the_first_coordinate},
            {"chyqmom_block_levels_ignore_previous_active_counts", test_chyqmom_block_levels_ignore_previous_active_counts},
            {"chyqmom_flags_mark_the_limiter_and_the_projection", test_chyqmom_flags_mark_the_limiter_and_the_projection},
            {"chyqmom_three_coordinates_are_the_composition", test_chyqmom_three_coordinates_are_the_composition},
            {"chyqmom_under_a_classical_parent_is_the_composition", test_chyqmom_under_a_classical_parent_is_the_composition},
            {"chyqmom_under_a_reduced_classical_parent_holds_fewer_branches", test_chyqmom_under_a_reduced_classical_parent_holds_fewer_branches},
            {"chyqmom_under_a_classical_parent_takes_the_coordinate_scales", test_chyqmom_under_a_classical_parent_takes_the_coordinate_scales},
            {"chyqmom_under_a_classical_parent_flags_each_parent_node", test_chyqmom_under_a_classical_parent_flags_each_parent_node},
            {"chyqmom_three_coordinates_degenerate_branches_hold_fewer_nodes", test_chyqmom_three_coordinates_degenerate_branches_hold_fewer_nodes},
            {"chyqmom_three_coordinates_first_level_failure_is_reported_in_the_first_coordinate",
             test_chyqmom_three_coordinates_first_level_failure_is_reported_in_the_first_coordinate},
            {"chyqmom_three_coordinates_ignore_previous_active_counts", test_chyqmom_three_coordinates_ignore_previous_active_counts},
            {"chyqmom_three_coordinates_flags_follow_the_statistics_they_mark", test_chyqmom_three_coordinates_flags_follow_the_statistics_they_mark},
            {"chyqmom_three_coordinates_third_flags_are_those_of_the_swapped_order",
             test_chyqmom_three_coordinates_third_flags_are_those_of_the_swapped_order},
            {"chyqmom_three_coordinates_correlation_flag_marks_a_correlation_beyond_its_bound",
             test_chyqmom_three_coordinates_correlation_flag_marks_a_correlation_beyond_its_bound},
        });
}
