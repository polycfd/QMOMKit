#include "internal/bounded_quadrature.hpp"
#include "internal/generalized_quadrature.hpp"
#include "internal/hyperbolic_quadrature.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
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

void assert_near_relative(const double actual, const double expected, const double tolerance)
{
    const double scale = std::max(1.0, std::abs(expected));
    assert(std::abs(actual - expected) <= tolerance * scale);
}

void assert_vector_near(const std::vector<double>& actual, const std::vector<double>& expected, const double tolerance)
{
    assert(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        assert_near(actual[i], expected[i], tolerance);
    }
}

void assert_vector_near_relative(const std::vector<double>& actual, const std::vector<double>& expected, const double tolerance)
{
    assert(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        assert_near_relative(actual[i], expected[i], tolerance);
    }
}

void assert_sorted_ascending(const std::vector<double>& values)
{
    for (std::size_t i = 1; i < values.size(); ++i)
    {
        assert(values[i - 1] <= values[i]);
    }
}

std::vector<double> reconstruct_moments(const qmomkit::Quadrature1D& quadrature, const std::size_t n_moments)
{
    std::vector<double> moments(n_moments, 0.0);
    for (std::size_t moment_order = 0; moment_order < n_moments; ++moment_order)
    {
        for (std::size_t node = 0; node < quadrature.weights.size(); ++node)
        {
            moments[moment_order] += quadrature.weights[node] * std::pow(quadrature.abscissas[node], moment_order);
        }
    }
    return moments;
}

qmomkit::MomentSet moments_from_nodes(const std::vector<double>& abscissas, const std::vector<double>& weights)
{
    return qmomkit::MomentSet(reconstruct_moments(qmomkit::Quadrature1D{abscissas, weights}, 2 * weights.size()));
}

void test_adaptive_two_node_span_separation_uses_larger_abscissa_magnitude()
{
    // Per docs/developer/qmom.md, the two-node separation ratio is the
    // node distance divided by the larger abscissa magnitude: unlike the n>2
    // pairwise min/max-distance ratio, this is not translation invariant. The
    // same absolute distance (0.01) is accepted near the origin, where it is
    // large relative to the abscissa magnitudes, but rejected once both
    // abscissas are shifted far from zero, where it becomes comparatively tiny.
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    options.eabs = 0.005;

    const qmomkit::Quadrature1D near_origin = qmomkit::compute_quadrature(moments_from_nodes({0.0, 0.01}, {0.5, 0.5}), 2, options);
    const qmomkit::Quadrature1D translated = qmomkit::compute_quadrature(moments_from_nodes({10.0, 10.01}, {0.5, 0.5}), 2, options);

    assert(near_origin.ok());
    assert(translated.ok());
    assert(near_origin.weights.size() == 2);
    assert(translated.weights.size() == 1);
    assert(std::isfinite(translated.abscissas.front()));
    assert(std::isfinite(translated.weights.front()));
    assert_near(translated.abscissas.front(), 10.005, 1.0e-10);
    assert_near(translated.weights.front(), 1.0, 1.0e-10);
}

void test_adaptive_two_node_span_separation_is_scale_invariant()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    options.eabs = 0.5;

    const qmomkit::Quadrature1D reference = qmomkit::compute_quadrature(moments_from_nodes({0.0, 0.01}, {0.5, 0.5}), 2, options);
    const qmomkit::Quadrature1D scaled = qmomkit::compute_quadrature(moments_from_nodes({0.0, 1.0}, {0.5, 0.5}), 2, options);

    assert(reference.ok());
    assert(scaled.ok());
    assert(reference.weights.size() == 2);
    assert(scaled.weights.size() == 2);
}

void test_adaptive_two_node_relative_separation_accepts_small_symmetric_pair()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    options.eabs = 0.1;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments_from_nodes({-1.0e-6, 1.0e-6}, {0.5, 0.5}), 2, options);

    assert(quadrature.ok());
    assert(quadrature.weights.size() == 2);
    assert_vector_near(quadrature.abscissas, {-1.0e-6, 1.0e-6}, 1.0e-14);
}

void test_adaptive_two_node_zero_span_reduces_without_nonfinite_values()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments_from_nodes({0.0, 0.0}, {0.5, 0.5}), 2, options);

    assert(quadrature.ok());
    assert(quadrature.weights.size() == 1);
    assert(quadrature.abscissas.size() == 1);
    assert(std::isfinite(quadrature.weights.front()));
    assert(std::isfinite(quadrature.abscissas.front()));
}

void test_adaptive_density_above_cutoff_is_not_reduced_by_rmin()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    // These scales straddle the default rmin value while remaining above the
    // absolute cutoff. The wide support keeps the unchanged sigma criterion
    // well away from its finite-precision reduction boundary.
    for (const double density_scale : {5.0e-11, 2.0e-10})
    {
        const qmomkit::Quadrature1D quadrature =
            qmomkit::compute_quadrature(moments_from_nodes({100.0, 200.0}, {0.5 * density_scale, 0.5 * density_scale}), 2, options);

        assert(quadrature.ok());
        assert(quadrature.weights.size() == 2);
        assert_vector_near_relative(reconstruct_moments(quadrature, 4),
                                    moments_from_nodes({100.0, 200.0}, {0.5 * density_scale, 0.5 * density_scale}).values(), 1.0e-13);
    }
}

void test_cutoff_remains_the_absolute_population_gate()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments_from_nodes({100.0, 200.0}, {0.25e-30, 0.25e-30}), 2, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::not_realizable);
    assert(quadrature.message == "Moment sequence has m0 < cutoff.");
}

void test_adaptive_three_node_relative_separation_uses_quadrature_span()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    // The global pairwise span gives 0.1 / 1.1 < eabs, while normalization
    // by the largest abscissa magnitude or largest adjacent spacing gives 0.1.
    options.eabs = 0.095;

    const qmomkit::Quadrature1D quadrature =
        qmomkit::compute_quadrature(moments_from_nodes({-1.0, -0.9, 0.1}, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}), 3, options);

    assert(quadrature.ok());
    assert(quadrature.weights.size() == 2);
}

void test_adaptive_near_duplicate_nodes_collapse()
{
    const qmomkit::MomentSet moments{1.0, 1.0000000000005, 1.000000000001, 1.0000000000015001};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert_vector_near(quadrature.abscissas, {1.0000000000005}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_adaptive_tiny_weight_node_collapse()
{
    const qmomkit::MomentSet moments{1.000000000001, 1.999999999999, 4.000000000001, 7.999999999999};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert_vector_near(quadrature.abscissas, {1.9999999999969997}, 1.0e-12);
    assert_vector_near(quadrature.weights, {1.000000000001}, 1.0e-12);
}

void test_scaled_weights_transform_quadrature()
{
    const qmomkit::MomentSet moments{37.5, 41.374999999999993, 199.31249999999997, 411.24874999999992, 1400.1131249999999, 3497.4708874999988};

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 3);

    assert(quadrature.ok());
    assert_sorted_ascending(quadrature.abscissas);
    assert_vector_near(quadrature.abscissas, {-1.7000000000000013, 0.19999999999999335, 2.799999999999998}, 1.0e-12);
    assert_vector_near(quadrature.weights, {11.249999999999989, 5.0000000000000142, 21.250000000000011}, 1.0e-11);
    assert_vector_near_relative(reconstruct_moments(quadrature, moments.size()), moments.values(), 1.0e-13);
}

void test_scaled_abscissas_transform_quadrature()
{
    const qmomkit::MomentSet moments{3.0, 8.2750000000000004, 99.65625, 514.06093750000002, 4375.353515625, 27323.991308593748};

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 3);

    assert(quadrature.ok());
    assert_sorted_ascending(quadrature.abscissas);
    assert_vector_near(quadrature.abscissas, {-4.2500000000000036, 0.49999999999999301, 7.0000000000000009}, 1.0e-11);
    assert_vector_near(quadrature.weights, {0.89999999999999947, 0.4000000000000008, 1.6999999999999997}, 1.0e-11);
    assert_vector_near_relative(reconstruct_moments(quadrature, moments.size()), moments.values(), 1.0e-13);
}

void test_adaptive_exact_degenerate_sequence_reduces_before_finite_check()
{
    const qmomkit::MomentSet moments{1.0, 1.0, 1.0, 1.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert_vector_near(quadrature.abscissas, {1.0}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_adaptive_exact_large_abscissa_degenerate_sequence_reduces()
{
    const qmomkit::MomentSet moments{1.0, 7.0, 49.0, 343.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert_vector_near(quadrature.abscissas, {7.0}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_adaptive_roundoff_positive_degenerate_sequence_reduces()
{
    // Conditional moments of a single point at zero, on a coordinate of unit
    // scale, with the rounding of the solve that produced them: the variance
    // 2.2e-15 is rounding relative to that scale. As data, the same moments
    // describe a genuine spread of about 5e-8 and keep two nodes.
    const qmomkit::MomentSet moments{1.0000000000000007, -5.4825828376551026e-16, 2.193033135062041e-15, 0.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    assert(qmomkit::compute_quadrature(moments, 2, options).weights.size() == 2);
    const qmomkit::Quadrature1D quadrature = qmomkit::internal::compute_conditional_quadrature(moments, 2, options, 1.0);

    assert(quadrature.ok());
    assert_vector_near(quadrature.abscissas, {-5.4825828376550987e-16}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0000000000000007}, 1.0e-14);
}

void test_adaptive_node_count_does_not_depend_on_units_or_number_density()
{
    // sigma(k, k) and the roundoff bound it is compared with both scale as m0
    // times the coordinate to the power 2k, so neither the unit of the
    // coordinate nor the number density may change the adaptive node count.
    // The conditioning of the cluster limits the nodes to about 1e-5, in fixed
    // mode as well, far below their separation of 0.03.
    const std::vector<double> reference_points{0.95, 0.98, 1.01, 1.04};
    const std::vector<double> reference_weights{0.2, 0.3, 0.3, 0.2};
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    for (const double unit : {1.0e-9, 1.0e-6, 1.0, 1.0e4, 1.0e9})
    {
        for (const double number_density : {1.0e-14, 1.0, 1.0e10})
        {
            std::vector<double> points = reference_points;
            std::vector<double> weights = reference_weights;
            for (std::size_t node = 0; node < points.size(); ++node)
            {
                points[node] *= unit;
                weights[node] *= number_density;
            }
            const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments_from_nodes(points, weights), 4, options);
            assert(quadrature.ok());
            assert(quadrature.weights.size() == 4);
            for (std::size_t node = 0; node < points.size(); ++node)
            {
                assert_near(quadrature.abscissas[node] / unit, reference_points[node], 1.0e-4);
            }
        }
    }
}

void test_adaptive_degenerate_sequences_reduce_at_any_unit_and_location()
{
    // Two points requested as four nodes, and one point requested as three,
    // must reduce to the points they are, in any unit and wherever they sit:
    // the rounding of their moments stays within the bound, which grows with
    // the cancellation far from the origin.
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    for (const double unit : {1.0e-6, 1.0, 1.0e4})
    {
        for (const double location : {0.0, 10.0, 100.0})
        {
            const std::vector<double> two_points{unit * (location - 0.5), unit * (location + 0.5)};
            const qmomkit::Quadrature1D two =
                qmomkit::compute_quadrature(qmomkit::MomentSet(reconstruct_moments(qmomkit::Quadrature1D{two_points, {0.4, 0.6}}, 8)), 4, options);
            assert(two.ok());
            assert(two.weights.size() == 2);

            const std::vector<double> one_point{unit * (location + 0.3)};
            const qmomkit::Quadrature1D one =
                qmomkit::compute_quadrature(qmomkit::MomentSet(reconstruct_moments(qmomkit::Quadrature1D{one_point, {1.0}}, 6)), 3, options);
            assert(one.ok());
            assert(one.weights.size() == 1);
        }
    }
}

void test_adaptive_relative_weight_threshold_rejection_falls_back_to_one_node()
{
    qmomkit::WheelerOptions options;
    options.adaptive = true;
    options.rmin = 0.25;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments_from_nodes({-1.0, 2.0}, {0.2, 0.8}), 2, options);

    assert(quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::success);
    assert_vector_near(quadrature.abscissas, {1.4}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_adaptive_requested_two_node_negative_variance_recovers_one_node()
{
    const qmomkit::MomentSet moments{1.0, 0.0, -1.0, 0.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    // For a two-node request, the failing sigma diagonal is the variance
    // numerator m0*m2 - m1*m1. The adaptive reduction keeps the one-node rule
    // and is not expected to reproduce the discarded inconsistent m2.
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::success);
    assert(quadrature.abscissas.size() == 1);
    assert(quadrature.weights.size() == 1);
    assert(std::isfinite(quadrature.abscissas.front()));
    assert(std::isfinite(quadrature.weights.front()));
    assert_vector_near(reconstruct_moments(quadrature, 2), {moments[0], moments[1]}, 1.0e-14);
}

void test_adaptive_requested_three_node_high_rank_sigma_recovers_two_nodes()
{
    const qmomkit::MomentSet moments{1.0, 0.8, 2.8, 4.4, 0.0, 0.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    // The first four moments support a two-node quadrature, but the higher-rank
    // sigma condition needed by the requested three-node inversion fails.
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 3, options);

    assert(quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::success);
    assert(quadrature.abscissas.size() == 2);
    assert(quadrature.weights.size() == 2);
    assert_vector_near_relative(reconstruct_moments(quadrature, 4), {1.0, 0.8, 2.8, 4.4}, 1.0e-13);
}

void test_nonadaptive_singular_sequence_reports_failure()
{
    const qmomkit::MomentSet moments{1.0, 1.0, 1.0, 1.0};
    qmomkit::WheelerOptions options;
    options.adaptive = false;

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::not_realizable);
    assert(!quadrature.message.empty());
    assert_vector_near(quadrature.abscissas, {1.0}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_fixed_count_negative_variance_remains_strict_failure()
{
    const qmomkit::MomentSet moments{1.0, 0.0, -1.0, 0.0};

    qmomkit::WheelerOptions options;
    options.adaptive = false;

    // Without adaptive mode, a negative two-node variance numerator remains a
    // not-realizable failure even though diagnostic one-node data is available.
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::not_realizable);
    assert(!quadrature.message.empty());
    assert_vector_near(quadrature.abscissas, {0.0}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
}

void test_adaptive_scaled_requested_two_node_negative_variance_recovers_one_node()
{
    const qmomkit::MomentSet moments{1.0, 100.0, 9999.0, 999900.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    // The variance numerator is materially negative at large abscissa scale.
    // The one-node rule of the adaptive reduction reproduces only m0 and m1.
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::success);
    assert_vector_near(quadrature.abscissas, {100.0}, 1.0e-14);
    assert_vector_near(quadrature.weights, {1.0}, 1.0e-14);
    assert_vector_near(reconstruct_moments(quadrature, 2), {moments[0], moments[1]}, 1.0e-14);
}

void test_adaptive_negative_mass_remains_failure()
{
    const qmomkit::MomentSet moments{-1.0, 0.0, 1.0, 0.0};
    qmomkit::WheelerOptions options;
    options.adaptive = true;

    // Adaptive rank reduction must not reinterpret a negative mass moment as a
    // valid lower-rank quadrature.
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::not_realizable);
    assert(!quadrature.message.empty());
}

void test_invalid_input_requires_two_moments_per_node()
{
    const qmomkit::MomentSet moments{1.0, 0.0, 1.0};

    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 2);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());
    assert(quadrature.abscissas.empty());
    assert(quadrature.weights.empty());
}

void test_zero_requested_nodes_reports_invalid_input()
{
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(qmomkit::MomentSet{1.0, 0.0}, 0);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());
    assert(quadrature.abscissas.empty());
    assert(quadrature.weights.empty());
}

void test_nonfinite_moment_reports_invalid_input()
{
    const qmomkit::MomentSet moments{1.0, std::numeric_limits<double>::quiet_NaN()};
    const qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(moments, 1);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());
    assert(quadrature.abscissas.empty());
    assert(quadrature.weights.empty());
}

void test_fixed_count_refuses_sequences_supporting_fewer_nodes()
{
    // Moments of a rule with fewer weighted points than requested lie on the
    // boundary, where a recurrence entry is zero up to roundoff. A fixed count
    // must refuse them whatever sign that roundoff takes, which changes with
    // the unit and the number density, and name the count the moments support.
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (const double unit : {1.0e-6, 0.37, 1.0, 3.0, 1.0e6})
    {
        for (const double number_density : {1.0e-12, 1.0, 1.0e12})
        {
            const qmomkit::Quadrature1D dirac{{0.4 * unit}, {number_density}};
            const qmomkit::Quadrature1D two_points{{-0.75 * unit, 1.25 * unit}, {0.4 * number_density, 0.6 * number_density}};
            for (const auto& [rule, requested, message] :
                 {std::tuple{dirac, std::size_t{2}, "supports at most 1 node:"}, std::tuple{two_points, std::size_t{3}, "supports at most 2 nodes:"},
                  std::tuple{two_points, std::size_t{4}, "supports at most 2 nodes:"}})
            {
                const qmomkit::Quadrature1D result =
                    qmomkit::compute_quadrature(qmomkit::MomentSet(reconstruct_moments(rule, 2 * requested)), requested, fixed);
                assert(result.status == qmomkit::QuadratureStatus::not_realizable);
                assert(result.message.find(message) != std::string::npos);
            }

            // A rule with as many points as requested is still recovered.
            const std::vector<double> abscissas{-0.75 * unit, 0.25 * unit, 1.25 * unit};
            const std::vector<double> weights{0.3 * number_density, 0.3 * number_density, 0.4 * number_density};
            const qmomkit::Quadrature1D recovered = qmomkit::compute_quadrature(moments_from_nodes(abscissas, weights), 3, fixed);
            assert(recovered.ok());
            assert_vector_near_relative(recovered.abscissas, abscissas, 1.0e-12);
            assert_vector_near_relative(recovered.weights, weights, 1.0e-12);
        }
    }
}

// The rounding bound tau_k of docs/developer/qmom.md at coordinate scale zero,
// from the full sigma table of the moments and its absolute-value counterpart.
// Row j of both is stored at index j + 1, so that row -1 is the zero row 0.
double documented_rounding_bound(const std::vector<double>& moments, const std::size_t k)
{
    const std::size_t count = moments.size();
    std::vector<std::vector<double>> sigma(k + 2, std::vector<double>(count, 0.0));
    std::vector<std::vector<double>> bound = sigma;
    std::vector<double> a(k + 1, 0.0);
    std::vector<double> b(k + 1, 0.0);
    for (std::size_t l = 0; l < count; ++l)
    {
        sigma[1][l] = moments[l];
        bound[1][l] = std::abs(moments[l]);
    }
    a[0] = moments[1] / moments[0];
    for (std::size_t j = 1; j <= k; ++j)
    {
        for (std::size_t l = j; l + j < count; ++l)
        {
            sigma[j + 1][l] = sigma[j][l + 1] - a[j - 1] * sigma[j][l] - b[j - 1] * sigma[j - 1][l];
            bound[j + 1][l] = bound[j][l + 1] + std::abs(a[j - 1]) * bound[j][l] + std::abs(b[j - 1]) * bound[j - 1][l];
        }
        a[j] = sigma[j + 1][j + 1] / sigma[j + 1][j] - sigma[j][j] / sigma[j][j - 1];
        b[j] = sigma[j + 1][j] / sigma[j][j - 1];
    }
    return 100.0 * std::numeric_limits<double>::epsilon() * bound[k + 1][k];
}

void test_fixed_count_reports_the_documented_rounding_bound()
{
    // Three weighted points requested as four nodes are refused at sigma(3, 3),
    // whose bound tau_3 takes every term of the bound recurrence, b_2 included,
    // from rows 1 and 2. The refusal prints tau_3, which must be the documented
    // bound, near the origin and at 10, where it carries the cancellation.
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (const double location : {0.0, 10.0})
    {
        const qmomkit::Quadrature1D points{{location - 0.75, location + 0.25, location + 1.25}, {0.3, 0.3, 0.4}};
        const std::vector<double> moments = reconstruct_moments(points, 8);
        const qmomkit::Quadrature1D result = qmomkit::compute_quadrature(qmomkit::MomentSet(moments), 4, fixed);
        assert(result.status == qmomkit::QuadratureStatus::not_realizable);
        assert(result.message.find("supports at most 3 nodes: sigma(3, 3) = ") != std::string::npos);

        const std::string marker = "within the tolerance ";
        const std::size_t position = result.message.find(marker);
        assert(position != std::string::npos);
        const double printed = std::stod(result.message.substr(position + marker.size()));
        const double expected = documented_rounding_bound(moments, 3);
        assert(std::abs(printed - expected) <= 1.0e-12 * expected);
    }
}

void test_invalid_wheeler_options_fail_before_inversion()
{
    qmomkit::WheelerOptions options;
    options.cutoff = 0.0;
    qmomkit::Quadrature1D quadrature = qmomkit::compute_quadrature(qmomkit::MomentSet{1.0, 0.0}, 1, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());
    assert(quadrature.abscissas.empty());
    assert(quadrature.weights.empty());

    options.cutoff = 1.0e-30;
    options.rmin = -1.0;
    quadrature = qmomkit::compute_quadrature(qmomkit::MomentSet{1.0, 0.0}, 1, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());

    options.rmin = 1.0e-10;
    options.eabs = std::numeric_limits<double>::quiet_NaN();
    quadrature = qmomkit::compute_quadrature(qmomkit::MomentSet{1.0, 0.0}, 1, options);

    assert(!quadrature.ok());
    assert(quadrature.status == qmomkit::QuadratureStatus::invalid_input);
    assert(!quadrature.message.empty());
}

void assert_failed_recurrence(const qmomkit::WheelerRecurrence& recurrence, const qmomkit::QuadratureStatus status, const std::string& message)
{
    assert(!recurrence.ok());
    assert(recurrence.status == status);
    assert(recurrence.message == message);
    assert(recurrence.a.empty());
    assert(recurrence.b.empty());
    assert(recurrence.sigma.empty());
    assert(recurrence.tolerance.empty());
}

void test_recurrence_reports_input_failures()
{
    using qmomkit::QuadratureStatus;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::MomentSet two_points = moments_from_nodes({-1.0, 2.0}, {0.4, 0.6});

    assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(two_points, 0), QuadratureStatus::invalid_input, "node_count must be positive.");
    assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(two_points, std::numeric_limits<std::size_t>::max()),
                             QuadratureStatus::invalid_input, "node_count is too large to derive the required moment count.");
    assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{1.0, 0.8, 2.8}, 2), QuadratureStatus::invalid_input,
                             "Moment sequence has fewer than 2*n entries.");
    assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{1.0, 0.8, nan, 4.4}, 2), QuadratureStatus::invalid_input,
                             "Moment sequence contains non-finite values.");
    assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{-1.0, 0.8, 2.8, 4.4}, 2), QuadratureStatus::not_realizable,
                             "Moment sequence is not realizable: m0 < 0.");
    for (const double zero : {0.0, -0.0})
    {
        assert_failed_recurrence(qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{zero, 0.8, 2.8, 4.4}, 2), QuadratureStatus::not_realizable,
                                 "Moment sequence has m0 = 0.");
    }

    // Moments beyond m_{2n-1} are not read.
    assert(qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{1.0, 0.8, 2.8, 4.4, nan}, 2).ok());
}

void test_recurrence_entry_zero_and_lengths()
{
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    const qmomkit::MomentSet moments = moments_from_nodes(points, weights);
    for (std::size_t n = 1; n <= points.size(); ++n)
    {
        const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(moments, n);
        assert(recurrence.ok());
        assert(recurrence.message.empty());
        assert(recurrence.a.size() == n);
        assert(recurrence.b.size() == n);
        assert(recurrence.sigma.size() == n);
        assert(recurrence.tolerance.size() == n);
        assert(recurrence.a[0] == moments[1] / moments[0]);
        assert(recurrence.b[0] == 0.0);
        assert(recurrence.sigma[0] == moments[0]);
        assert(recurrence.tolerance[0] == 0.0);
    }
}

void test_recurrence_tolerance_is_the_documented_bound()
{
    // tau_k = 100 epsilon sigma-bar(k, k) at coordinate scale zero, as the
    // documented formula evaluates it independently. At scale 1e-3 the bound
    // lies far below m0, so a floor m0 s^(2k) with s of order one would show.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    for (const double scale : {1.0e-3, 1.0, 1.0e3})
    {
        std::vector<double> scaled = points;
        for (double& point : scaled)
        {
            point *= scale;
        }
        const qmomkit::MomentSet moments = moments_from_nodes(scaled, weights);
        const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(moments, points.size());
        assert(recurrence.ok());
        for (std::size_t k = 1; k < points.size(); ++k)
        {
            const double expected = documented_rounding_bound(moments.values(), k);
            assert(std::abs(recurrence.tolerance[k] - expected) <= 1.0e-12 * expected);
        }
    }
}

// The usable count of adaptive inversion: the first k >= 1 with
// sigma(k, k) <= tau_k, or n if there is none. For distinct points of positive
// weight and rmin = eabs = 0, it is the count returned.
std::size_t count_from_recurrence(const qmomkit::WheelerRecurrence& recurrence)
{
    for (std::size_t k = 1; k < recurrence.sigma.size(); ++k)
    {
        if (recurrence.sigma[k] <= recurrence.tolerance[k])
        {
            return k;
        }
    }
    return recurrence.sigma.size();
}

// The k of a fixed-count refusal: the first k >= 1 with a finite tau_k and
// |sigma(k, k)| <= tau_k, or zero if there is none.
std::size_t refusal_from_recurrence(const qmomkit::WheelerRecurrence& recurrence)
{
    for (std::size_t k = 1; k < recurrence.sigma.size(); ++k)
    {
        if (std::isfinite(recurrence.tolerance[k]) && std::abs(recurrence.sigma[k]) <= recurrence.tolerance[k])
        {
            return k;
        }
    }
    return 0;
}

void test_recurrence_decides_the_node_count()
{
    // Two nodes merge, alone (two requested, sigma(1, 1) crosses tau_1) or
    // beside a third (three requested, sigma(2, 2) crosses tau_2), with the
    // separation shrinking through the threshold. The adaptive count and the
    // fixed-count refusal must follow the recurrence on both sides of it, for
    // each configuration.
    qmomkit::WheelerOptions adaptive;
    adaptive.rmin = 0.0;
    adaptive.eabs = 0.0;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;

    for (const auto& [base_points, weights] : {std::pair<std::vector<double>, std::vector<double>>{{1.0, 1.0}, {0.4, 0.6}},
                                               std::pair<std::vector<double>, std::vector<double>>{{-1.0, 1.0, 1.0}, {0.3, 0.3, 0.4}}})
    {
        bool merged = false;
        bool separated = false;
        for (int exponent = 1; exponent <= 12; ++exponent)
        {
            std::vector<double> points = base_points;
            points.back() += std::pow(10.0, -exponent);
            const std::size_t n = points.size();
            const qmomkit::MomentSet moments = moments_from_nodes(points, weights);
            const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(moments, n);
            assert(recurrence.ok());

            const std::size_t count = count_from_recurrence(recurrence);
            if (count < n)
            {
                merged = true;
            }
            else
            {
                separated = true;
            }
            const qmomkit::Quadrature1D adaptive_rule = qmomkit::compute_quadrature(moments, n, adaptive);
            assert(adaptive_rule.ok());
            assert(adaptive_rule.weights.size() == count);

            const std::size_t refusal = refusal_from_recurrence(recurrence);
            const qmomkit::Quadrature1D fixed_rule = qmomkit::compute_quadrature(moments, n, fixed);
            if (refusal == 0)
            {
                assert(fixed_rule.ok());
                assert(fixed_rule.weights.size() == n);
            }
            else
            {
                const std::string expected = "Moment sequence supports at most " + std::to_string(refusal) + (refusal == 1 ? " node:" : " nodes:");
                assert(fixed_rule.status == qmomkit::QuadratureStatus::not_realizable);
                assert(fixed_rule.message.rfind(expected, 0) == 0);
            }
        }
        assert(merged);
        assert(separated);
    }
}

// The first count moments of the weighted points, exact in double for short
// binary fractions.
qmomkit::MomentSet moments_of(const std::vector<double>& abscissas, const std::vector<double>& weights, const std::size_t count)
{
    return qmomkit::MomentSet(reconstruct_moments(qmomkit::Quadrature1D{abscissas, weights}, count));
}

void assert_identical(const qmomkit::Quadrature1D& actual, const qmomkit::Quadrature1D& expected)
{
    assert(actual.abscissas == expected.abscissas);
    assert(actual.weights == expected.weights);
    assert(actual.status == expected.status);
    assert(actual.message == expected.message);
}

void test_hyperbolic_reports_input_failures()
{
    using qmomkit::QuadratureStatus;
    using qmomkit::internal::compute_hyperbolic_quadrature;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::MomentSet moments{1.0, 0.25, 1.0, 0.5, 2.0};
    const qmomkit::WheelerOptions options;

    qmomkit::WheelerOptions invalid;
    invalid.rmin = -1.0;
    const qmomkit::Quadrature1D invalid_options = compute_hyperbolic_quadrature(moments, 2, invalid);
    assert(invalid_options.status == QuadratureStatus::invalid_input);
    assert(invalid_options.message == "Invalid Wheeler numerical option.");
    assert(invalid_options.abscissas.empty() && invalid_options.weights.empty());
    // The options are checked before the node count, as in compute_quadrature.
    assert(compute_hyperbolic_quadrature(moments, 0, invalid).message == "Invalid Wheeler numerical option.");

    const std::vector<std::pair<qmomkit::Quadrature1D, std::string>> invalid_inputs{
        {compute_hyperbolic_quadrature(moments, 0, options), "node_count must be positive."},
        {compute_hyperbolic_quadrature(moments, std::numeric_limits<std::size_t>::max(), options),
         "node_count is too large to derive the required moment count."},
        {compute_hyperbolic_quadrature(qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5}, 2, options), "Moment sequence has fewer than 2*n+1 entries."},
        {compute_hyperbolic_quadrature(qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5, nan}, 2, options), "Moment sequence contains non-finite values."},
    };
    for (const auto& [result, message] : invalid_inputs)
    {
        assert(result.status == QuadratureStatus::invalid_input);
        assert(result.message == message);
        assert(result.abscissas.empty() && result.weights.empty());
    }

    // m0 < 0 and m0 < cutoff fail as in compute_quadrature, with its diagnostic
    // vectors.
    for (const qmomkit::MomentSet& failing : {qmomkit::MomentSet{-1.0, 0.25, 1.0, 0.5, 2.0}, qmomkit::MomentSet{1.0e-31, 0.0, 1.0e-31, 0.0, 1.0e-31}})
    {
        const qmomkit::Quadrature1D result = compute_hyperbolic_quadrature(failing, 2, options);
        assert(result.status == QuadratureStatus::not_realizable);
        assert_identical(result, qmomkit::compute_quadrature(failing, 2, options));
    }
}

void test_hyperbolic_reads_no_moments_beyond_m2n()
{
    // Moments beyond m_{2n} are not read, also where they would decide the
    // node count: at n = 1, fixed mode returns the two nodes of m_0, m_1, m_2,
    // and their speeds, whether m_3 and m_4 put the moments on the boundary or
    // outside the realizable set.
    using qmomkit::QuadratureStatus;
    using qmomkit::internal::compute_hyperbolic_quadrature;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    const qmomkit::MomentSet three{1.0, 0.0, 1.0};
    const qmomkit::Quadrature1D expected = compute_hyperbolic_quadrature(three, 1, fixed);
    assert(expected.ok() && expected.weights.size() == 2);
    const std::vector<double> expected_speeds = qmomkit::internal::compute_hyperbolic_characteristic_speeds(three, 1, fixed).speeds;
    for (const qmomkit::MomentSet& longer : {qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, 1.0}, qmomkit::MomentSet{1.0, 0.0, 1.0, 0.0, 0.5}})
    {
        assert_identical(compute_hyperbolic_quadrature(longer, 1, fixed), expected);
        const qmomkit::internal::HyperbolicCharacteristicSpeeds speeds =
            qmomkit::internal::compute_hyperbolic_characteristic_speeds(longer, 1, fixed);
        assert(speeds.status == QuadratureStatus::success);
        assert(speeds.speeds == expected_speeds);
    }

    // A NaN beyond m_{2n} changes nothing either.
    const qmomkit::WheelerOptions adaptive;
    const qmomkit::MomentSet five{1.0, 0.25, 1.0, 0.5, 2.0};
    const qmomkit::MomentSet with_nan{1.0, 0.25, 1.0, 0.5, 2.0, std::numeric_limits<double>::quiet_NaN()};
    assert(compute_hyperbolic_quadrature(five, 2, adaptive).ok());
    assert_identical(compute_hyperbolic_quadrature(with_nan, 2, adaptive), compute_hyperbolic_quadrature(five, 2, adaptive));
}

void test_hyperbolic_on_the_boundary_returns_the_classical_rule()
{
    // k <= n weighted points put m_0, ..., m_{2n} on the boundary at k. Adaptive
    // mode returns exactly the classical selection for n nodes, which still
    // applies rmin: from three points on, the weight ratio 1/3 is below
    // rmin = 0.5, and the selection reduces. Fixed mode refuses at k.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    qmomkit::WheelerOptions strict;
    strict.rmin = 0.5;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (std::size_t n = 2; n <= 4; ++n)
    {
        for (std::size_t k = 1; k <= n; ++k)
        {
            const std::vector<double> x(points.begin(), points.begin() + static_cast<std::ptrdiff_t>(k));
            const std::vector<double> w(weights.begin(), weights.begin() + static_cast<std::ptrdiff_t>(k));
            const qmomkit::MomentSet moments = moments_of(x, w, 2 * n + 1);
            const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, {});
            assert(result.ok());
            assert(result.weights.size() == k);
            assert_identical(result, qmomkit::compute_quadrature(moments, n, {}));

            const qmomkit::Quadrature1D reduced = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, strict);
            assert(reduced.ok());
            assert_identical(reduced, qmomkit::compute_quadrature(moments, n, strict));
            if (k >= 3)
            {
                assert(reduced.weights.size() < k);
            }

            const qmomkit::Quadrature1D refused = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, fixed);
            const std::string expected = "Moment sequence supports at most " + std::to_string(k) + (k == 1 ? " node:" : " nodes:");
            assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
            assert(refused.message.rfind(expected, 0) == 0);
        }
    }
}

void test_hyperbolic_below_the_boundary_returns_the_classical_rule()
{
    // sigma(n, n) depends on m_{2n} with coefficient one, so lowering m_{2n} by
    // 2 sigma(n, n) makes it -sigma(n, n), far below -tau_n. Adaptive mode
    // returns the classical rule of m_0, ..., m_{2n-1}; fixed mode reports the
    // negative b_n.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (std::size_t n = 1; n <= 3; ++n)
    {
        std::vector<double> values = moments_of(points, weights, 2 * n + 2).values();
        values[2 * n] -= 2.0 * qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet(values), n + 1).sigma[n];
        const qmomkit::MomentSet lowered(values);
        const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(lowered, n + 1);
        assert(recurrence.sigma[n] < -recurrence.tolerance[n]);

        const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(lowered, n, {});
        assert(result.ok());
        assert_identical(result, qmomkit::compute_quadrature(lowered, n, {}));

        const qmomkit::Quadrature1D refused = qmomkit::internal::compute_hyperbolic_quadrature(lowered, n, fixed);
        assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
        assert(refused.message.rfind("Moment sequence has negative recurrence b = ", 0) == 0);
    }
}

void test_hyperbolic_overflow_of_the_extra_row()
{
    // With finite moments {1, 1e200, 1e308}, sigma(1, 1) = m2 - a0 m1 overflows to
    // -inf, and so does tau_1 to inf. Adaptive mode then finds sigma(1, 1) <=
    // tau_1 and returns the classical rule; fixed mode skips the non-finite
    // tau_1 and reports the non-finite recurrence, where the classical fixed
    // rule of n = 1 succeeds without reading m2.
    const qmomkit::MomentSet moments{1.0, 1.0e200, 1.0e308};
    const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{1.0, 1.0e200, 1.0e308, 0.0}, 2);
    assert(std::isinf(recurrence.sigma[1]) && std::isinf(recurrence.tolerance[1]));

    const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, 1, {});
    assert(result.ok());
    assert_identical(result, qmomkit::compute_quadrature(moments, 1, {}));

    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    assert(qmomkit::compute_quadrature(moments, 1, fixed).ok());
    const qmomkit::Quadrature1D refused = qmomkit::internal::compute_hyperbolic_quadrature(moments, 1, fixed);
    assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
    assert(refused.message == "Wheeler recurrence produced non-finite values.");

    // With finite moments {1, 1e120, 2e240, -1e300, 1} at n = 2, sigma(2, 2) is
    // NaN and tau_2 inf. A NaN fails sigma(2, 2) <= tau_2, so adaptive mode
    // does not take the classical selection either, and in both modes the
    // reconstruction and the speeds report the non-finite recurrence.
    const qmomkit::MomentSet nan_row{1.0, 1.0e120, 2.0e240, -1.0e300, 1.0};
    const qmomkit::WheelerRecurrence nan_recurrence =
        qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet{1.0, 1.0e120, 2.0e240, -1.0e300, 1.0, 0.0}, 3);
    assert(std::isnan(nan_recurrence.sigma[2]) && std::isinf(nan_recurrence.tolerance[2]));
    for (const bool adaptive : {true, false})
    {
        qmomkit::WheelerOptions options;
        options.adaptive = adaptive;
        const qmomkit::Quadrature1D failed = qmomkit::internal::compute_hyperbolic_quadrature(nan_row, 2, options);
        assert(failed.status == qmomkit::QuadratureStatus::not_realizable);
        assert(failed.message == "Wheeler recurrence produced non-finite values.");
        const qmomkit::internal::HyperbolicCharacteristicSpeeds speeds =
            qmomkit::internal::compute_hyperbolic_characteristic_speeds(nan_row, 2, options);
        assert(speeds.status == qmomkit::QuadratureStatus::not_realizable);
        assert(speeds.message == failed.message);
        assert(speeds.speeds.empty());
    }
}

void test_hyperbolic_keeps_a_small_weight_in_the_interior()
{
    // Points -1 and 1 with weight 1/2 and 2 with weight 1e-12 are interior at
    // n = 2, sigma(2, 2) about 200 tau_2. The J_3 rule has a weight ratio of
    // about 2e-11, below the default rmin, and adaptive mode returns it as
    // fixed mode does.
    const qmomkit::MomentSet moments = moments_of({-1.0, 1.0, 2.0}, {0.5, 0.5, 1.0e-12}, 6);
    const qmomkit::WheelerRecurrence recurrence = qmomkit::compute_wheeler_recurrence(moments, 3);
    assert(recurrence.sigma[1] > recurrence.tolerance[1]);
    assert(recurrence.sigma[2] > 100.0 * recurrence.tolerance[2]);

    const qmomkit::WheelerOptions options;
    const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, 2, options);
    assert(result.ok());
    assert(result.weights.size() == 3);
    const auto [smallest, largest] = std::minmax_element(result.weights.begin(), result.weights.end());
    assert(*smallest / *largest < options.rmin);

    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    assert_identical(result, qmomkit::internal::compute_hyperbolic_quadrature(moments, 2, fixed));
}

// Whether a rule passes the weight-ratio and separation tests of adaptive
// inversion (docs/developer/qmom.md, "Adaptive reduction").
bool passes_acceptance(const qmomkit::Quadrature1D& rule, const qmomkit::WheelerOptions& options)
{
    const auto [smallest_weight, largest_weight] = std::minmax_element(rule.weights.begin(), rule.weights.end());
    const std::vector<double>& x = rule.abscissas;
    double separation = 0.0;
    if (x.size() == 2)
    {
        separation = std::abs(x[1] - x[0]) / std::max(std::abs(x[0]), std::abs(x[1]));
    }
    else
    {
        double smallest_gap = x[1] - x[0];
        for (std::size_t i = 2; i < x.size(); ++i)
        {
            smallest_gap = std::min(smallest_gap, x[i] - x[i - 1]);
        }
        separation = smallest_gap / (x.back() - x.front());
    }
    return *smallest_weight / *largest_weight > options.rmin && separation > options.eabs;
}

void test_hyperbolic_does_not_apply_rmin_or_eabs()
{
    // With rmin = 0.99 and eabs = 0.9, the classical rules of these moments
    // reduce, and the J_{n+1} rule of the same interior moments fails the
    // tests too, but is returned whole, as fixed mode returns it. The points
    // lie away from the origin, so that the two equal weights of J_2 still
    // fail the two-node separation test.
    const std::vector<double> points{6.75, 8.5, 9.0, 10.75, 11.0};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25, 0.0625};
    qmomkit::WheelerOptions strict;
    strict.rmin = 0.99;
    strict.eabs = 0.9;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (std::size_t n = 1; n <= 3; ++n)
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, 2 * n + 2);
        assert(qmomkit::compute_quadrature(moments, n + 1, strict).weights.size() < n + 1);

        const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, strict);
        assert(result.ok());
        assert(result.weights.size() == n + 1);
        assert(!passes_acceptance(result, strict));
        assert_identical(result, qmomkit::internal::compute_hyperbolic_quadrature(moments, n, fixed));
    }
}

void test_hyperbolic_n_equal_one_gives_two_nodes_or_refuses_zero_variance()
{
    // Two nodes at mu -+ s with weights m0 / 2 have a_1 = a_0, so J_2 returns
    // them; zero variance is the boundary at one node.
    const qmomkit::MomentSet moments = moments_of({0.25, 1.25}, {2.5, 2.5}, 3);
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (const qmomkit::WheelerOptions& options : {qmomkit::WheelerOptions{}, fixed})
    {
        const qmomkit::Quadrature1D result = qmomkit::internal::compute_hyperbolic_quadrature(moments, 1, options);
        assert(result.ok());
        assert_vector_near(result.abscissas, {0.25, 1.25}, 1.0e-15);
        assert_vector_near(result.weights, {2.5, 2.5}, 1.0e-14);
    }

    const qmomkit::MomentSet zero_variance{2.0, 1.5, 1.125};
    const qmomkit::Quadrature1D one_node = qmomkit::internal::compute_hyperbolic_quadrature(zero_variance, 1, {});
    assert(one_node.ok());
    assert_identical(one_node, qmomkit::compute_quadrature(zero_variance, 1, {}));
    const qmomkit::Quadrature1D refused = qmomkit::internal::compute_hyperbolic_quadrature(zero_variance, 1, fixed);
    assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
    assert(refused.message.rfind("Moment sequence supports at most 1 node:", 0) == 0);
}

// The standardized moments S_3, S_4 and S_5 of a rule.
std::vector<double> standardized_moments(const qmomkit::Quadrature1D& rule)
{
    double mass = 0.0;
    double mean = 0.0;
    for (std::size_t i = 0; i < rule.weights.size(); ++i)
    {
        mass += rule.weights[i];
        mean += rule.weights[i] * rule.abscissas[i];
    }
    mean /= mass;
    std::vector<double> central(6, 0.0);
    for (std::size_t order = 2; order < central.size(); ++order)
    {
        for (std::size_t i = 0; i < rule.weights.size(); ++i)
        {
            central[order] += rule.weights[i] * std::pow(rule.abscissas[i] - mean, static_cast<double>(order)) / mass;
        }
    }
    return {central[3] / std::pow(central[2], 1.5), central[4] / (central[2] * central[2]), central[5] / std::pow(central[2], 2.5)};
}

void test_hyperbolic_rule_closes_the_next_moment_as_fox_and_laurent_state()
{
    // The closure gives S_3 = 0 for n = 1 (Fox & Laurent 2022, Section 5.1) and
    // S_5 = S_3 (5 S_4 - 3 S_3^2 - 1) / 2 for n = 2 (Section 5.2). The rules
    // reproduce m_0, ..., m_{2n}.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    for (std::size_t n = 1; n <= 2; ++n)
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, 2 * n + 1);
        const qmomkit::Quadrature1D rule = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, {});
        assert(rule.ok());
        assert(rule.weights.size() == n + 1);
        assert_vector_near_relative(reconstruct_moments(rule, 2 * n + 1), moments.values(), 1.0e-13);

        const std::vector<double> standardized = standardized_moments(rule);
        if (n == 1)
        {
            assert_near(standardized[0], 0.0, 1.0e-13);
        }
        else
        {
            const double s3 = standardized[0];
            const double s4 = standardized[1];
            assert_near_relative(standardized[2], 0.5 * s3 * (5.0 * s4 - 3.0 * s3 * s3 - 1.0), 1.0e-12);
        }
    }
}

void test_hyperbolic_speeds_of_interior_moments_interlace_the_classical_nodes()
{
    // Moments that give n + 1 nodes give the n eigenvalues of J_n, the nodes of
    // the classical quadrature of n nodes, each strictly between two of the
    // n + 1 eigenvalues of K_{n+1} (Fox & Laurent 2022, Theorem 4.8). These sum
    // to the trace of K_{n+1}, a_0 + ... + a_{n-1} plus the closure a_n, so
    // (n + 1) / n times the sum of the classical nodes.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (std::size_t n = 1; n <= 3; ++n)
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, (2 * n) + 1);
        assert(qmomkit::internal::compute_hyperbolic_quadrature(moments, n, {}).weights.size() == n + 1);
        const qmomkit::internal::HyperbolicCharacteristicSpeeds result = qmomkit::internal::compute_hyperbolic_characteristic_speeds(moments, n, {});
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(result.message.empty());
        assert(result.speeds.size() == (2 * n) + 1);

        const qmomkit::Quadrature1D classical = qmomkit::compute_quadrature(moments, n, fixed);
        assert(classical.ok());
        const double scale = std::max(std::abs(result.speeds.front()), std::abs(result.speeds.back()));
        double k_sum = result.speeds[2 * n];
        for (std::size_t i = 0; i < n; ++i)
        {
            assert(result.speeds[2 * i] < result.speeds[(2 * i) + 1]);
            assert(result.speeds[(2 * i) + 1] < result.speeds[(2 * i) + 2]);
            assert_near(result.speeds[(2 * i) + 1], classical.abscissas[i], 1.0e-14 * scale);
            k_sum += result.speeds[2 * i];
        }
        const double classical_sum = std::accumulate(classical.abscissas.begin(), classical.abscissas.end(), 0.0);
        assert_near(k_sum, static_cast<double>(n + 1) * classical_sum / static_cast<double>(n), 1.0e-13 * scale);
    }
}

void test_hyperbolic_speeds_on_the_boundary_are_those_of_the_classical_quadrature()
{
    // Moments that the reconstruction takes to a classical quadrature of k <= n
    // nodes, two points at n = 2 and n = 3 and one point at n = 2, give its k
    // abscissas, each twice, and their arithmetic mean.
    const std::vector<std::tuple<std::vector<double>, std::vector<double>, std::size_t>> cases{
        {{-1.25, 2.75}, {0.25, 0.75}, 2}, {{-1.25, 2.75}, {0.25, 0.75}, 3}, {{0.5}, {2.0}, 2}};
    for (const auto& [points, weights, n] : cases)
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, (2 * n) + 1);
        const qmomkit::Quadrature1D quadrature = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, {});
        assert(quadrature.ok());
        assert(quadrature.weights.size() == points.size());
        std::vector<double> expected;
        for (const double abscissa : quadrature.abscissas)
        {
            expected.push_back(abscissa);
            expected.push_back(abscissa);
        }
        expected.push_back(std::accumulate(quadrature.abscissas.begin(), quadrature.abscissas.end(), 0.0) /
                           static_cast<double>(quadrature.abscissas.size()));
        std::sort(expected.begin(), expected.end());

        const qmomkit::internal::HyperbolicCharacteristicSpeeds result = qmomkit::internal::compute_hyperbolic_characteristic_speeds(moments, n, {});
        assert(result.status == qmomkit::QuadratureStatus::success);
        assert(result.speeds == expected);
    }
}

void test_hyperbolic_speeds_report_the_failures_of_the_reconstruction()
{
    // A failed reconstruction gives its status and message and no speeds: an
    // invalid option, node count zero, too few or non-finite moments, m0 below
    // the cutoff, and in fixed mode two points, which support fewer than
    // n + 1 nodes. A reconstruction that succeeds can still give no speeds:
    // for a variance of 1e308 at n = 1, beta_1 = 3 b_1 overflows, and for a
    // mean of 1e150, the closure moment overflows.
    const qmomkit::MomentSet interior = moments_of({-1.25, 0.5, 1.0, 2.75}, {0.25, 0.375, 0.125, 0.25}, 5);
    qmomkit::WheelerOptions negative_rmin;
    negative_rmin.rmin = -1.0;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    const double infinity = std::numeric_limits<double>::infinity();
    const std::vector<std::tuple<qmomkit::MomentSet, std::size_t, qmomkit::WheelerOptions>> cases{
        {interior, 2, negative_rmin},
        {interior, 0, {}},
        {qmomkit::MomentSet{1.0, 0.0, 1.0}, 2, {}},
        {qmomkit::MomentSet{1.0, 0.0, infinity, 0.0, 1.0}, 2, {}},
        {qmomkit::MomentSet{0.0, 0.0, 0.0}, 1, {}},
        {moments_of({-1.25, 2.75}, {0.25, 0.75}, 5), 2, fixed}};
    for (const auto& [moments, n, options] : cases)
    {
        const qmomkit::Quadrature1D quadrature = qmomkit::internal::compute_hyperbolic_quadrature(moments, n, options);
        assert(!quadrature.ok());
        const qmomkit::internal::HyperbolicCharacteristicSpeeds result =
            qmomkit::internal::compute_hyperbolic_characteristic_speeds(moments, n, options);
        assert(result.status == quadrature.status);
        assert(result.message == quadrature.message);
        assert(result.speeds.empty());
        assert(result.weights.empty());
        assert(result.closure_moment == 0.0);
    }

    const qmomkit::MomentSet huge_variance{1.0, 0.0, 1.0e308};
    assert(qmomkit::internal::compute_hyperbolic_quadrature(huge_variance, 1, {}).ok());
    const qmomkit::internal::HyperbolicCharacteristicSpeeds overflow =
        qmomkit::internal::compute_hyperbolic_characteristic_speeds(huge_variance, 1, {});
    assert(overflow.status == qmomkit::QuadratureStatus::not_realizable);
    assert(overflow.message == "Characteristic speeds exceed the range of a double.");
    assert(overflow.speeds.empty());
    assert(overflow.weights.empty());
    assert(overflow.closure_moment == 0.0);

    // With mean 1e150 and variance 1e300 at n = 1, the speeds are finite, but
    // the closure m_3 is about 1e450 and overflows.
    const qmomkit::MomentSet huge_mean{1.0, 1.0e150, 2.0e300};
    assert(qmomkit::internal::compute_hyperbolic_quadrature(huge_mean, 1, {}).ok());
    const qmomkit::internal::HyperbolicCharacteristicSpeeds closure_overflow =
        qmomkit::internal::compute_hyperbolic_characteristic_speeds(huge_mean, 1, {});
    assert(closure_overflow.status == qmomkit::QuadratureStatus::not_realizable);
    assert(closure_overflow.message == "Closure moment exceeds the range of a double.");
    assert(closure_overflow.speeds.empty());
    assert(closure_overflow.weights.empty());
    assert(closure_overflow.closure_moment == 0.0);
}

void test_hyperbolic_speed_weights_are_continuous_at_the_boundary()
{
    // m_0, ..., m_4 = 1, 0, 1, -1, 2 lie on the boundary at n = 2: two points
    // with their mean, -0.5, between them, so the speeds are the points, each
    // twice, and the mean. Raising m_4 by 1e-9 moves the moments inside,
    // where the speeds are those of J_2 and K_3. Every speed and every weight
    // stays within 1e-6 of its value on the boundary, also for the two copies
    // of the point below the mean, whose eigenvalue of K_3 approaches it from
    // below.
    const qmomkit::MomentSet boundary{1.0, 0.0, 1.0, -1.0, 2.0};
    const qmomkit::MomentSet inside{1.0, 0.0, 1.0, -1.0, 2.0 + 1.0e-9};
    assert(qmomkit::internal::compute_hyperbolic_quadrature(boundary, 2, {}).weights.size() == 2);
    assert(qmomkit::internal::compute_hyperbolic_quadrature(inside, 2, {}).weights.size() == 3);
    const qmomkit::internal::HyperbolicCharacteristicSpeeds on = qmomkit::internal::compute_hyperbolic_characteristic_speeds(boundary, 2, {});
    const qmomkit::internal::HyperbolicCharacteristicSpeeds in = qmomkit::internal::compute_hyperbolic_characteristic_speeds(inside, 2, {});
    assert(on.status == qmomkit::QuadratureStatus::success);
    assert(in.status == qmomkit::QuadratureStatus::success);
    assert(on.speeds.size() == 5);
    assert(in.speeds.size() == 5);
    for (std::size_t i = 0; i < 5; ++i)
    {
        assert_near(in.speeds[i], on.speeds[i], 1.0e-6);
        assert_near(in.weights[i], on.weights[i], 1.0e-6);
    }
}

// mean_of returns the mean of weighted points, and central_moment_of returns
// the central moment of the given order of weighted points, both divided by the
// total weight.
double mean_of(const std::vector<double>& abscissas, const std::vector<double>& weights)
{
    double total = 0.0;
    double first = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i)
    {
        total += weights[i];
        first += weights[i] * abscissas[i];
    }
    return first / total;
}

double central_moment_of(const std::vector<double>& abscissas, const std::vector<double>& weights, const int order)
{
    const double mean = mean_of(abscissas, weights);
    double total = 0.0;
    double sum = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i)
    {
        total += weights[i];
        sum += weights[i] * std::pow(abscissas[i] - mean, order);
    }
    return sum / total;
}

// The mean, variance, skewness and flatness of weighted points.
qmomkit::internal::ThreeNodeStatistics statistics_of(const std::vector<double>& abscissas, const std::vector<double>& weights)
{
    const double c2 = central_moment_of(abscissas, weights, 2);
    return {mean_of(abscissas, weights), c2, central_moment_of(abscissas, weights, 3) / std::pow(c2, 1.5),
            central_moment_of(abscissas, weights, 4) / (c2 * c2)};
}

// Skewed weighted points with short binary fractions, so that their moments
// are exact in double.
const std::vector<std::pair<std::vector<double>, std::vector<double>>>& skewed_point_sets()
{
    static const std::vector<std::pair<std::vector<double>, std::vector<double>>> sets{
        {{-1.25, 0.5, 1.0, 2.75}, {0.25, 0.375, 0.125, 0.25}},
        {{0.5, 1.0, 1.5, 4.0, 6.5}, {0.125, 0.25, 0.25, 0.25, 0.125}},
        {{4.25, 4.5, 5.0, 6.75}, {0.5, 0.25, 0.125, 0.125}},
    };
    return sets;
}

void test_three_node_hyqmom_of_gaussian_moments_is_gauss_hermite()
{
    // The moments of a normal distribution with mean mu, standard deviation
    // sigma and total m0 give the three-point Gauss-Hermite rule, mu and
    // mu -+ sqrt(3) sigma with the weights m0/6, 2 m0/3 and m0/6 (Fox, Laurent &
    // Vie 2018, section 2.4, with q = 0 and eta = 3). The means lie at most
    // seven standard deviations from zero, so that the rounding of the moments
    // moves the nodes by less than 1e-12 sigma.
    for (const auto& [mu, sigma, m0] :
         {std::tuple{0.0, 1.0, 1.0}, std::tuple{3.5, 0.5, 2.5}, std::tuple{-1.25, 0.25, 1.0e-3}, std::tuple{8.0, 1.5, 4.0e3}})
    {
        const double variance = sigma * sigma;
        const qmomkit::MomentSet moments{m0, m0 * mu, m0 * ((mu * mu) + variance), m0 * ((mu * mu * mu) + (3.0 * mu * variance)),
                                         m0 * ((mu * mu * mu * mu) + (6.0 * mu * mu * variance) + (3.0 * variance * variance))};
        const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(moments, {});
        assert(result.quadrature.ok());
        assert(result.quadrature.weights.size() == 3);
        const std::vector<double> abscissas{mu - (std::sqrt(3.0) * sigma), mu, mu + (std::sqrt(3.0) * sigma)};
        const std::vector<double> weights{m0 / 6.0, 2.0 * m0 / 3.0, m0 / 6.0};
        for (std::size_t i = 0; i < 3; ++i)
        {
            assert_near(result.quadrature.abscissas[i], abscissas[i], 1.0e-12 * sigma);
            assert_near(result.quadrature.weights[i], weights[i], 1.0e-12 * m0);
        }
    }
}

void test_three_node_hyqmom_puts_the_middle_node_at_the_mean()
{
    // Three nodes are fixed by m_0, ..., m_4 and the closure of C_5. The rule
    // reproduces the moments, its middle node lies at the mean, and its fifth
    // central moment is C_5 = (C_3 / C_2^2) (2 C_2 C_4 - C_3^2) (Fox, Laurent &
    // Vie 2018, eq. 17), each to rounding. A node error delta changes C_5 by
    // about 5 C_4 delta, which for node errors of 1e-12 standard deviations is
    // about 5 eta 1e-12 C_2^(5/2). The tolerance 1e-11 (C_2^(5/2) + |C_5|)
    // covers that for each of these sets, whose flatness is at most 5.14.
    for (const auto& [points, weights] : skewed_point_sets())
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, 5);
        const qmomkit::Quadrature1D rule = qmomkit::internal::compute_three_node_hyqmom(moments, {}).quadrature;
        assert(rule.ok());
        assert(rule.weights.size() == 3);

        const std::vector<double> reproduced = reconstruct_moments(rule, 5);
        std::vector<double> absolute_points(points.size());
        std::transform(points.begin(), points.end(), absolute_points.begin(), [](const double x) { return std::abs(x); });
        const std::vector<double> scales = moments_of(absolute_points, weights, 5).values();
        for (std::size_t k = 0; k < 5; ++k)
        {
            assert_near(reproduced[k], moments[k], 1.0e-12 * scales[k]);
        }

        const double mean = mean_of(points, weights);
        const double c2 = central_moment_of(points, weights, 2);
        const double c3 = central_moment_of(points, weights, 3);
        const double c4 = central_moment_of(points, weights, 4);
        const double deviation = std::sqrt(c2);
        assert_near(rule.abscissas[1], mean, 1.0e-12 * (std::abs(mean) + deviation));
        const double closure = c3 / (c2 * c2) * ((2.0 * c2 * c4) - (c3 * c3));
        const double fifth = central_moment_of(rule.abscissas, rule.weights, 5);
        assert_near(fifth, closure, 1.0e-11 * (std::pow(deviation, 5) + std::abs(closure)));
    }
}

void test_three_node_hyqmom_differs_from_the_2022_closure_for_skewed_moments()
{
    // The hyperbolic family closes the recurrence with a_2 = (a_0 + a_1) / 2
    // (Fox & Laurent 2022, eq. 4.16), and the three-node rule closes the
    // recurrence with a_2 = a_0. For skewed moments, a_1 differs from a_0, and
    // the middle nodes of the two rules differ. For symmetric moments, a_1
    // equals a_0, and the two rules agree to rounding.
    for (const auto& [points, weights] : skewed_point_sets())
    {
        const qmomkit::MomentSet moments = moments_of(points, weights, 5);
        const qmomkit::Quadrature1D three_node = qmomkit::internal::compute_three_node_hyqmom(moments, {}).quadrature;
        const qmomkit::Quadrature1D hyperbolic = qmomkit::internal::compute_hyperbolic_quadrature(moments, 2, {});
        assert(three_node.weights.size() == 3 && hyperbolic.weights.size() == 3);
        const double deviation = std::sqrt(central_moment_of(points, weights, 2));
        assert(std::abs(three_node.abscissas[1] - hyperbolic.abscissas[1]) > 1.0e-3 * deviation);
    }

    const std::vector<double> points{-1.0, 0.5, 1.5, 3.0};
    const std::vector<double> weights{0.25, 0.25, 0.25, 0.25};
    const qmomkit::MomentSet symmetric = moments_of(points, weights, 5);
    const qmomkit::Quadrature1D three_node = qmomkit::internal::compute_three_node_hyqmom(symmetric, {}).quadrature;
    const qmomkit::Quadrature1D hyperbolic = qmomkit::internal::compute_hyperbolic_quadrature(symmetric, 2, {});
    assert(three_node.weights.size() == 3 && hyperbolic.weights.size() == 3);
    const double deviation = std::sqrt(central_moment_of(points, weights, 2));
    for (std::size_t i = 0; i < 3; ++i)
    {
        assert_near(three_node.abscissas[i], hyperbolic.abscissas[i], 1.0e-12 * deviation);
        assert_near(three_node.weights[i], hyperbolic.weights[i], 1.0e-12);
    }
}

void test_three_node_hyqmom_on_the_boundary_returns_the_classical_rule()
{
    // Two weighted points put m_0, ..., m_4 on the boundary. Adaptive mode
    // returns exactly the classical selection of compute_quadrature for two
    // nodes. That selection applies rmin, so with rmin = 0.5 above the weight
    // ratio 1/3 it reduces to one node. Fixed mode reports that the moments
    // support only two nodes. The rounding test of the recurrence finds the
    // boundary also far from the origin and in large and small units, where the
    // moments are rounded.
    qmomkit::WheelerOptions strict;
    strict.rmin = 0.5;
    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    for (const double offset : {0.0, 1000.0})
    {
        for (const double unit : {1.0e-6, 1.0, 1.0e6})
        {
            const std::vector<double> points{unit * (offset - 0.75), unit * (offset + 1.25)};
            const qmomkit::MomentSet moments = moments_of(points, {0.25, 0.75}, 5);
            const qmomkit::Quadrature1D result = qmomkit::internal::compute_three_node_hyqmom(moments, {}).quadrature;
            assert(result.ok());
            assert(result.weights.size() == 2);
            assert_identical(result, qmomkit::compute_quadrature(moments, 2, {}));

            const qmomkit::Quadrature1D reduced = qmomkit::internal::compute_three_node_hyqmom(moments, strict).quadrature;
            assert(reduced.weights.size() == 1);
            assert_identical(reduced, qmomkit::compute_quadrature(moments, 2, strict));

            const qmomkit::Quadrature1D refused = qmomkit::internal::compute_three_node_hyqmom(moments, fixed).quadrature;
            assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
            assert(refused.message.rfind("Moment sequence supports at most 2 nodes:", 0) == 0);
        }
    }
}

void test_three_node_hyqmom_of_one_point_returns_one_node()
{
    // One weighted point has zero variance, which the rounding test finds also
    // far from the origin and in large and small units.
    for (const double offset : {0.0, 1000.0})
    {
        for (const double unit : {1.0e-6, 1.0, 1.0e6})
        {
            const qmomkit::MomentSet moments = moments_of({unit * (offset + 0.375)}, {2.0}, 5);
            const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(moments, {});
            assert(result.quadrature.ok());
            assert(result.quadrature.weights.size() == 1);
            assert_identical(result.quadrature, qmomkit::compute_quadrature(moments, 2, {}));
            assert(result.statistics.variance == 0.0);
        }
    }
}

void test_three_node_hyqmom_below_the_boundary_returns_the_classical_rule()
{
    // Lowering m_4 by 2 sigma(2, 2) makes sigma(2, 2) negative, far below
    // -tau_2. Adaptive mode returns the classical rule of m_0, ..., m_3, as every
    // family does, and fixed mode reports the negative b_2.
    const std::vector<double> points{-1.25, 0.5, 1.0, 2.75};
    const std::vector<double> weights{0.25, 0.375, 0.125, 0.25};
    std::vector<double> values = moments_of(points, weights, 6).values();
    values[4] -= 2.0 * qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet(values), 3).sigma[2];
    const qmomkit::MomentSet lowered(std::vector<double>(values.begin(), values.begin() + 5));

    const qmomkit::Quadrature1D result = qmomkit::internal::compute_three_node_hyqmom(lowered, {}).quadrature;
    assert(result.ok());
    assert(result.weights.size() == 2);
    assert_identical(result, qmomkit::compute_quadrature(lowered, 2, {}));

    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    const qmomkit::Quadrature1D refused = qmomkit::internal::compute_three_node_hyqmom(lowered, fixed).quadrature;
    assert(refused.status == qmomkit::QuadratureStatus::not_realizable);
    assert(refused.message.rfind("Moment sequence has negative recurrence b = ", 0) == 0);
}

void test_three_node_hyqmom_reports_input_failures()
{
    // The three-node rule checks its input as the hyperbolic family does and
    // reports the same messages.
    using qmomkit::QuadratureStatus;
    using qmomkit::internal::compute_three_node_hyqmom;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const qmomkit::WheelerOptions options;
    qmomkit::WheelerOptions invalid;
    invalid.rmin = -1.0;
    const std::vector<std::pair<qmomkit::Quadrature1D, std::string>> invalid_inputs{
        {compute_three_node_hyqmom(qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5, 2.0}, invalid).quadrature, "Invalid Wheeler numerical option."},
        {compute_three_node_hyqmom(qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5}, options).quadrature, "Moment sequence has fewer than 2*n+1 entries."},
        {compute_three_node_hyqmom(qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5, nan}, options).quadrature, "Moment sequence contains non-finite values."},
    };
    for (const auto& [result, message] : invalid_inputs)
    {
        assert(result.status == QuadratureStatus::invalid_input);
        assert(result.message == message);
        assert(result.abscissas.empty() && result.weights.empty());
    }

    // m0 < 0 and m0 < cutoff fail as in compute_quadrature.
    for (const qmomkit::MomentSet& failing : {qmomkit::MomentSet{-1.0, 0.25, 1.0, 0.5, 2.0}, qmomkit::MomentSet{1.0e-31, 0.0, 1.0e-31, 0.0, 1.0e-31}})
    {
        const qmomkit::Quadrature1D result = compute_three_node_hyqmom(failing, options).quadrature;
        assert(result.status == QuadratureStatus::not_realizable);
        assert_identical(result, qmomkit::compute_quadrature(failing, 2, options));
    }
}

void test_three_node_hyqmom_reads_no_moments_beyond_m4()
{
    // m_5 is not read, whether it is a NaN or would put the moments outside the
    // realizable set.
    const qmomkit::MomentSet five{1.0, 0.25, 1.0, 0.5, 2.0};
    const qmomkit::internal::ThreeNodeHyqmom expected = qmomkit::internal::compute_three_node_hyqmom(five, {});
    assert(expected.quadrature.ok() && expected.quadrature.weights.size() == 3);
    for (const qmomkit::MomentSet& longer : {qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5, 2.0, std::numeric_limits<double>::quiet_NaN()},
                                             qmomkit::MomentSet{1.0, 0.25, 1.0, 0.5, 2.0, -1.0e6}})
    {
        const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(longer, {});
        assert_identical(result.quadrature, expected.quadrature);
        assert(result.statistics.mean == expected.statistics.mean);
        assert(result.statistics.variance == expected.statistics.variance);
        assert(result.statistics.skewness == expected.statistics.skewness);
        assert(result.statistics.flatness == expected.statistics.flatness);
    }
}

void test_three_node_hyqmom_returns_the_statistics_of_its_quadrature()
{
    // With three nodes, the statistics computed from the recurrence equal the
    // statistics of the rule, which reproduces the moments. With two nodes, the
    // statistics are those of the two points, whose flatness is 1 + q^2. With
    // one node, the mean is the point, and the variance, skewness and flatness
    // are 0, 0 and 1.
    for (const auto& [points, weights] : skewed_point_sets())
    {
        const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(moments_of(points, weights, 5), {});
        assert(result.quadrature.weights.size() == 3);
        const qmomkit::internal::ThreeNodeStatistics rule = statistics_of(result.quadrature.abscissas, result.quadrature.weights);
        assert_near(result.statistics.mean, rule.mean, 1.0e-12 * (std::abs(rule.mean) + std::sqrt(rule.variance)));
        assert_near_relative(result.statistics.variance, rule.variance, 1.0e-12);
        assert_near(result.statistics.skewness, rule.skewness, 1.0e-12 * (1.0 + std::abs(rule.skewness)));
        assert_near(result.statistics.flatness, rule.flatness, 1.0e-12 * rule.flatness);
    }

    const std::vector<double> points{-0.75, 1.25};
    const std::vector<double> weights{0.25, 0.75};
    const qmomkit::internal::ThreeNodeHyqmom two = qmomkit::internal::compute_three_node_hyqmom(moments_of(points, weights, 5), {});
    assert(two.quadrature.weights.size() == 2);
    const qmomkit::internal::ThreeNodeStatistics expected = statistics_of(points, weights);
    const double boundary = 1.0 + (expected.skewness * expected.skewness);
    assert_near(two.statistics.mean, expected.mean, 1.0e-12);
    assert_near_relative(two.statistics.variance, expected.variance, 1.0e-12);
    assert_near(two.statistics.skewness, expected.skewness, 1.0e-12 * (1.0 + std::abs(expected.skewness)));
    assert_near(two.statistics.flatness, boundary, 1.0e-12 * boundary);

    const qmomkit::internal::ThreeNodeHyqmom one = qmomkit::internal::compute_three_node_hyqmom(moments_of({0.375}, {2.0}, 5), {});
    assert(one.quadrature.weights.size() == 1);
    assert(one.statistics.mean == 0.375);
    assert(one.statistics.variance == 0.0);
    assert(one.statistics.skewness == 0.0);
    assert(one.statistics.flatness == 1.0);
}

void test_three_node_hyqmom_is_exact_under_power_of_two_scaling()
{
    // A power-of-two unit scales the moments exactly. The recurrence, its
    // rounding test and the eigensolve then scale exactly as well, so the nodes
    // scale exactly and the weights stay the same. A coordinate scale scaled
    // with the coordinate keeps this. At the scale 2^13, the rounding bound of
    // sigma(2, 2), 100 eps m_0 s^4 = 100 for these sets of total weight one,
    // lies above sigma(2, 2) of every set, so that the floor decides the
    // two-node rule.
    for (const auto& [points, weights] : skewed_point_sets())
    {
        for (const double scale : {0.0, 8192.0})
        {
            const qmomkit::Quadrature1D reference =
                qmomkit::internal::compute_three_node_hyqmom(moments_of(points, weights, 5), {}, scale).quadrature;
            assert(reference.weights.size() == (scale == 0.0 ? 3 : 2));
            for (const int exponent : {-20, 7})
            {
                std::vector<double> scaled(points.size());
                std::transform(points.begin(), points.end(), scaled.begin(), [exponent](const double x) { return std::ldexp(x, exponent); });
                const qmomkit::Quadrature1D result =
                    qmomkit::internal::compute_three_node_hyqmom(moments_of(scaled, weights, 5), {}, std::ldexp(scale, exponent)).quadrature;
                assert(result.weights == reference.weights);
                for (std::size_t i = 0; i < reference.abscissas.size(); ++i)
                {
                    assert(result.abscissas[i] == std::ldexp(reference.abscissas[i], exponent));
                }
            }
        }
    }
}

void test_three_node_hyqmom_at_a_coordinate_scale_removes_a_node_made_of_rounding()
{
    // Two points at 1 and 2 with weights 1/4 and 3/4 put m_0, ..., m_4 on the
    // boundary. Raising m_4 by 8 eps s^4, with s = 64, disturbs them as a solve
    // leaves conditional moments of a coordinate of that scale. As data, the
    // disturbance lies far above the rounding bound of these moments, so the
    // moments lie in the interior and the rule takes a third node, at the mean
    // 1.75 with a weight of 8.5e-7, which moves the other two by 1.6e-7. At the
    // scale s, the rounding bound of sigma(2, 2) grows to 100 eps m_0 s^4,
    // which lies above the disturbance, so the moments are on the boundary and
    // adaptive mode returns the classical rule of the two points.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    const double scale = 64.0;
    std::vector<double> values = moments_of({1.0, 2.0}, {0.25, 0.75}, 5).values();
    values[4] += 8.0 * epsilon * std::pow(scale, 4);
    const qmomkit::MomentSet moments(values);

    const qmomkit::Quadrature1D data = qmomkit::internal::compute_three_node_hyqmom(moments, {}).quadrature;
    assert(data.ok() && data.weights.size() == 3);
    assert(std::abs(data.abscissas[1] - 1.75) <= 1.0e-14 && data.weights[1] < 1.0e-6);

    const qmomkit::Quadrature1D conditional = qmomkit::internal::compute_three_node_hyqmom(moments, {}, scale).quadrature;
    assert(conditional.ok() && conditional.weights.size() == 2);
    assert_identical(conditional, qmomkit::compute_quadrature(moments, 2, {}));
    assert(std::abs(conditional.abscissas[0] - 1.0) <= 1.0e-14 && std::abs(conditional.abscissas[1] - 2.0) <= 1.0e-14);
}

void test_three_node_hyqmom_at_a_coordinate_scale_gives_one_node_for_a_constant()
{
    // One point at 3 has zero variance. Raising m_2 by 4 eps s^2 and m_4 by
    // 4 eps s^4, with s = 64, disturbs the moments as a solve leaves them. As
    // data, the disturbances lie above the rounding bound of these moments, so
    // the rule takes three nodes, two of them near -65 and 62 with weights of
    // 4e-16. At the scale s, the rounding bound of sigma(1, 1) grows
    // to 100 eps m_0 s^2, which lies above the disturbed variance, and adaptive
    // mode returns one node at the point, with variance zero.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    const double scale = 64.0;
    std::vector<double> values = moments_of({3.0}, {1.0}, 5).values();
    values[2] += 4.0 * epsilon * scale * scale;
    values[4] += 4.0 * epsilon * std::pow(scale, 4);
    const qmomkit::MomentSet moments(values);

    const qmomkit::Quadrature1D data = qmomkit::internal::compute_three_node_hyqmom(moments, {}).quadrature;
    assert(data.ok() && data.weights.size() == 3);
    assert(data.abscissas[0] < -50.0 && data.abscissas[2] > 50.0);

    const qmomkit::internal::ThreeNodeHyqmom conditional = qmomkit::internal::compute_three_node_hyqmom(moments, {}, scale);
    assert(conditional.quadrature.ok() && conditional.quadrature.weights.size() == 1);
    assert(conditional.quadrature.abscissas[0] == 3.0 && conditional.quadrature.weights[0] == 1.0);
    assert(conditional.statistics.variance == 0.0);
}

void test_three_node_hyqmom_of_data_is_unchanged_by_scales_up_to_the_root_mean_square()
{
    // For moments that are data, a coordinate scale s up to
    // sqrt(m_2 / m_0) changes no rule. The floor m_0 s^(2k) of the rounding
    // test never exceeds the absolute-value bound of sigma(k, k), which is
    // m_2 + m_1^2 / m_0 >= m_0 s^2 for k = 1 and holds |m_4| >= m_2^2 / m_0
    // >= m_0 s^4 for k = 2. This holds in the interior, on the boundary and
    // below it, far from the origin and for a single point.
    std::vector<qmomkit::MomentSet> sets;
    for (const auto& [points, weights] : skewed_point_sets())
    {
        sets.push_back(moments_of(points, weights, 5));
    }
    sets.push_back(moments_of({-0.75, 1.25}, {0.25, 0.75}, 5));
    sets.push_back(moments_of({999.25, 1001.25}, {0.25, 0.75}, 5));
    sets.push_back(moments_of({0.375}, {2.0}, 5));
    std::vector<double> lowered = moments_of({-1.25, 0.5, 1.0, 2.75}, {0.25, 0.375, 0.125, 0.25}, 6).values();
    lowered[4] -= 2.0 * qmomkit::compute_wheeler_recurrence(qmomkit::MomentSet(lowered), 3).sigma[2];
    sets.emplace_back(std::vector<double>(lowered.begin(), lowered.begin() + 5));

    for (const qmomkit::MomentSet& moments : sets)
    {
        const qmomkit::internal::ThreeNodeHyqmom reference = qmomkit::internal::compute_three_node_hyqmom(moments, {});
        assert(reference.quadrature.ok());
        const double root_mean_square = std::sqrt(moments[2] / moments[0]);
        for (const double scale : {root_mean_square / 1024.0, root_mean_square / 2.0, root_mean_square})
        {
            const qmomkit::internal::ThreeNodeHyqmom result = qmomkit::internal::compute_three_node_hyqmom(moments, {}, scale);
            assert_identical(result.quadrature, reference.quadrature);
            assert(result.statistics.mean == reference.statistics.mean && result.statistics.variance == reference.statistics.variance);
            assert(result.statistics.skewness == reference.statistics.skewness && result.statistics.flatness == reference.statistics.flatness);
        }
    }
}

void test_three_node_hyqmom_from_zero_variance_returns_one_node_at_the_mean()
{
    // With a zero variance, the skewness and flatness are not read.
    for (const bool on_boundary : {false, true})
    {
        const qmomkit::Quadrature1D result = qmomkit::internal::three_node_hyqmom_from_statistics({2.5, 0.0, 0.75, 4.0}, on_boundary);
        assert(result.ok());
        assert(result.abscissas == std::vector<double>{2.5});
        assert(result.weights == std::vector<double>{1.0});
    }
}

void test_three_node_hyqmom_from_boundary_statistics_returns_the_two_points()
{
    // The statistics of two weighted points lie on eta = 1 + q^2, and the
    // two-node rule of their mean, variance and skewness is the two points
    // with their weights, which sum to one. With on_boundary, the flatness is
    // not read, so a flatness off the curve gives the same rule.
    const std::vector<double> points{-0.75, 1.25};
    const std::vector<double> weights{0.25, 0.75};
    const qmomkit::internal::ThreeNodeStatistics statistics = statistics_of(points, weights);
    qmomkit::internal::ThreeNodeStatistics off_curve = statistics;
    off_curve.flatness = 10.0;
    const qmomkit::Quadrature1D result = qmomkit::internal::three_node_hyqmom_from_statistics(off_curve, true);
    assert(result.ok());
    assert(result.weights.size() == 2);
    const double deviation = std::sqrt(statistics.variance);
    for (std::size_t i = 0; i < 2; ++i)
    {
        assert_near(result.abscissas[i], points[i], 1.0e-12 * deviation);
        assert_near(result.weights[i], weights[i], 1.0e-12);
    }
    const qmomkit::internal::ThreeNodeStatistics reproduced = statistics_of(result.abscissas, result.weights);
    assert_near(reproduced.mean, statistics.mean, 1.0e-12 * deviation);
    assert_near_relative(reproduced.variance, statistics.variance, 1.0e-12);
    assert_near(reproduced.skewness, statistics.skewness, 1.0e-12 * (1.0 + std::abs(statistics.skewness)));
    const double boundary = 1.0 + (statistics.skewness * statistics.skewness);
    assert_near(reproduced.flatness, boundary, 1.0e-12 * boundary);
}

void test_three_node_hyqmom_from_interior_statistics_matches_the_rule_from_moments()
{
    // The statistics computed directly from the weighted points, whose weights
    // sum to one, give the rule that compute_three_node_hyqmom reconstructs from
    // the moments of the same points.
    for (const auto& [points, weights] : skewed_point_sets())
    {
        const qmomkit::internal::ThreeNodeStatistics statistics = statistics_of(points, weights);
        const qmomkit::Quadrature1D result = qmomkit::internal::three_node_hyqmom_from_statistics(statistics, false);
        const qmomkit::Quadrature1D reference = qmomkit::internal::compute_three_node_hyqmom(moments_of(points, weights, 5), {}).quadrature;
        assert(result.ok() && reference.ok());
        assert(result.weights.size() == 3 && reference.weights.size() == 3);
        const double deviation = std::sqrt(statistics.variance);
        for (std::size_t i = 0; i < 3; ++i)
        {
            assert_near(result.abscissas[i], reference.abscissas[i], 1.0e-12 * deviation);
            assert_near(result.weights[i], reference.weights[i], 1.0e-12);
        }
    }
}

void test_three_node_hyqmom_from_statistics_is_the_closed_form_for_any_mean()
{
    // The closed form of Fox, Laurent & Vie (2018, eqs. 16 and 19) gives the
    // nodes mean + u_i and the weights rho_i, with u_i and rho_i independent of
    // the mean. The rule built from the statistics has these weights to
    // rounding also for a mean of a million standard deviations, and its nodes
    // equal mean + u_i to the rounding of that sum.
    const double sigma = 0.5;
    for (const auto& [q, eta] : {std::pair{0.9, 3.2}, std::pair{-0.3, 1.5}})
    {
        const double root = std::sqrt((4.0 * eta) - (3.0 * q * q));
        const std::vector<double> u{0.5 * sigma * (q - root), 0.0, 0.5 * sigma * (q + root)};
        const double outer = 1.0 / (2.0 * (eta - (q * q)));
        const std::vector<double> rho{outer * (1.0 + (q / root)), 1.0 - (1.0 / (eta - (q * q))), outer * (1.0 - (q / root))};
        for (const double mean : {0.0, -2.5 * sigma, 1.0e6 * sigma})
        {
            const qmomkit::Quadrature1D result = qmomkit::internal::three_node_hyqmom_from_statistics({mean, sigma * sigma, q, eta}, false);
            assert(result.ok());
            assert(result.weights.size() == 3);
            for (std::size_t i = 0; i < 3; ++i)
            {
                assert_near(result.abscissas[i], mean + u[i], (1.0e-14 * sigma) + (std::numeric_limits<double>::epsilon() * std::abs(mean)));
                assert_near(result.weights[i], rho[i], 1.0e-14);
            }
        }
    }
}

void test_coordinate_scale_moves_the_hyperbolic_boundary_decision()
{
    // The moments have m_0 = 1, mean 0 and variance b_1 = 1e-20. As data, b_1
    // lies far above the rounding bound of these moments, so HyQMOM with node
    // count 1 returns two nodes at -1e-10 and 1e-10. As conditional moments of
    // a coordinate of scale 1, the rounding bound grows to 100 eps m_0 s^2,
    // which lies above b_1, so the moments are on the boundary and adaptive
    // mode returns one node.
    const qmomkit::MomentSet moments({1.0, 0.0, 1.0e-20});
    const qmomkit::Quadrature1D data = qmomkit::internal::compute_hyperbolic_quadrature(moments, 1, {});
    assert(data.ok() && data.weights.size() == 2);
    assert(std::abs(data.abscissas[1] - 1.0e-10) <= 1.0e-24);

    const qmomkit::Quadrature1D conditional = qmomkit::internal::compute_hyperbolic_conditional_quadrature(moments, 1, {}, 1.0);
    assert(conditional.ok() && conditional.weights.size() == 1);
    assert(conditional.weights[0] == 1.0 && conditional.abscissas[0] == 0.0);
}

void test_coordinate_scale_moves_the_generalized_continuation_decision()
{
    // Two points of equal weight at 1 and 3 have m_0 = 1, mean 2 and
    // sigma(1, 1) = b_1 = 1. As data, b_1 lies far above the rounding bound of
    // these moments, so GQMOM with node count 1 continues the one-node rule to
    // N_G = 3 nodes. As conditional moments of a coordinate of scale 1e10, the
    // rounding bound grows to 100 eps m_0 s^2, about 2e6, which lies above b_1,
    // so the moments are on the boundary and adaptive mode returns the one-node
    // rule. The bounded function decides alike, with the gamma continuation on
    // [0, 100].
    const qmomkit::MomentSet moments({1.0, 2.0, 5.0});
    const qmomkit::GeneralizedOptions normal{3, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::internal::GeneralizedQuadrature data = qmomkit::internal::compute_generalized_quadrature(moments, 1, {}, normal, false);
    assert(data.quadrature.ok() && data.quadrature.weights.size() == 3 && data.base_node_count == 1);

    const qmomkit::internal::GeneralizedQuadrature conditional =
        qmomkit::internal::compute_generalized_quadrature(moments, 1, {}, normal, false, 1.0e10);
    assert(conditional.quadrature.ok() && conditional.quadrature.weights.size() == 1 && conditional.base_node_count == 1);
    assert(conditional.quadrature.weights[0] == 1.0 && conditional.quadrature.abscissas[0] == 2.0);

    const qmomkit::GeneralizedOptions gamma{3, qmomkit::GeneralizedContinuation::gamma, 1.0};
    const qmomkit::AbscissaBounds bounds{0.0, 100.0};
    const qmomkit::internal::GeneralizedQuadrature bounded_data =
        qmomkit::internal::compute_bounded_generalized_quadrature(moments, 1, {}, gamma, bounds, false);
    assert(bounded_data.quadrature.ok() && bounded_data.quadrature.weights.size() == 3 && bounded_data.base_node_count == 1);

    const qmomkit::internal::GeneralizedQuadrature bounded_conditional =
        qmomkit::internal::compute_bounded_generalized_quadrature(moments, 1, {}, gamma, bounds, false, 1.0e10);
    assert(bounded_conditional.quadrature.ok() && bounded_conditional.quadrature.weights.size() == 1 && bounded_conditional.base_node_count == 1);
    assert(bounded_conditional.quadrature.weights[0] == 1.0 && bounded_conditional.quadrature.abscissas[0] == 2.0);
}

void test_coordinate_scale_moves_the_generalized_base_selection()
{
    // Three points at 1, 2 and 3 with weights 0.3, 0.4 and 0.3 have m_0 = 1 and
    // sigma(1, 1) = b_1 = 0.6, and their moments lie in the interior of moment
    // space at N = 2. As data, GQMOM selects two base nodes and continues them
    // to N_G = 6 nodes. As conditional moments of a coordinate of scale 1e10,
    // the rounding bound tau_1 of about 2e6 lies above b_1, so the adaptive
    // classical selection keeps one node, as compute_conditional_quadrature(...)
    // does at that scale, and GQMOM returns that one-node rule.
    const qmomkit::MomentSet moments = moments_of({1.0, 2.0, 3.0}, {0.3, 0.4, 0.3}, 5);
    const qmomkit::GeneralizedOptions normal{6, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::internal::GeneralizedQuadrature data = qmomkit::internal::compute_generalized_quadrature(moments, 2, {}, normal, false);
    assert(data.quadrature.ok() && data.quadrature.weights.size() == 6 && data.base_node_count == 2);

    const qmomkit::Quadrature1D expected = qmomkit::internal::compute_conditional_quadrature(moments, 2, {}, 1.0e10);
    assert(expected.ok() && expected.weights.size() == 1);
    const qmomkit::internal::GeneralizedQuadrature conditional =
        qmomkit::internal::compute_generalized_quadrature(moments, 2, {}, normal, false, 1.0e10);
    assert(conditional.quadrature.ok() && conditional.base_node_count == 1);
    assert(conditional.quadrature.weights == expected.weights && conditional.quadrature.abscissas == expected.abscissas);
}

void test_generalized_quadrature_returns_the_classical_rule_it_continues()
{
    // The moments of three points lie in the interior of moment space at N = 2,
    // so GQMOM continues the classical rule of two nodes to N_G = 6 nodes. Both
    // functions return that classical rule as compute_quadrature(...) computes
    // it from the same moments, bit for bit, in fixed and in adaptive mode.
    const qmomkit::MomentSet moments = moments_of({0.5, 1.5, 3.0}, {0.25, 0.375, 0.375}, 5);
    const qmomkit::GeneralizedOptions normal{6, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::GeneralizedOptions gamma{6, qmomkit::GeneralizedContinuation::gamma, 1.0};
    const qmomkit::AbscissaBounds support{0.0, std::numeric_limits<double>::max()};
    for (const bool adaptive : {false, true})
    {
        qmomkit::WheelerOptions options;
        options.adaptive = adaptive;
        const qmomkit::Quadrature1D expected = qmomkit::compute_quadrature(moments, 2, options);
        assert(expected.ok() && expected.weights.size() == 2);
        for (const qmomkit::internal::GeneralizedQuadrature& continued :
             {qmomkit::internal::compute_generalized_quadrature(moments, 2, options, normal, false),
              qmomkit::internal::compute_bounded_generalized_quadrature(moments, 2, options, gamma, support, false)})
        {
            assert(continued.quadrature.ok() && continued.quadrature.weights.size() == 6 && continued.base_node_count == 2);
            assert(continued.classical.ok());
            assert(continued.classical.weights == expected.weights && continued.classical.abscissas == expected.abscissas);
        }
    }
}

void test_generalized_quadrature_without_continuation_holds_no_classical_rule()
{
    // The moments of two points lie on the boundary of moment space at N = 2,
    // so the result of both functions is the classical rule of two nodes
    // itself, and no classical rule is held besides it. No classical rule is
    // held either when the continuation of three interior points fails or when
    // the bounds reject the continued rule. The normal continuation with
    // nu = 2000 fails, since its b_3 = (3/2)^2000 b_2 overflows, and the bounds
    // [0, 3.5] reject the continued rule of these points in fixed mode.
    const qmomkit::MomentSet boundary = moments_of({0.5, 3.0}, {0.25, 0.75}, 5);
    const qmomkit::GeneralizedOptions normal{6, qmomkit::GeneralizedContinuation::normal, 1.0};
    const qmomkit::GeneralizedOptions gamma{6, qmomkit::GeneralizedContinuation::gamma, 1.0};
    const qmomkit::AbscissaBounds support{0.0, std::numeric_limits<double>::max()};
    for (const bool adaptive : {false, true})
    {
        qmomkit::WheelerOptions options;
        options.adaptive = adaptive;
        for (const qmomkit::internal::GeneralizedQuadrature& classical :
             {qmomkit::internal::compute_generalized_quadrature(boundary, 2, options, normal, false),
              qmomkit::internal::compute_bounded_generalized_quadrature(boundary, 2, options, gamma, support, false)})
        {
            assert(classical.quadrature.ok() && classical.quadrature.weights.size() == 2 && classical.base_node_count == 2);
            assert(classical.classical.weights.empty() && classical.classical.abscissas.empty());
        }
    }

    const qmomkit::MomentSet interior = moments_of({0.5, 1.5, 3.0}, {0.25, 0.375, 0.375}, 5);
    const qmomkit::GeneralizedOptions overflowing{6, qmomkit::GeneralizedContinuation::normal, 2000.0};
    for (const bool adaptive : {false, true})
    {
        qmomkit::WheelerOptions options;
        options.adaptive = adaptive;
        const qmomkit::internal::GeneralizedQuadrature failed =
            qmomkit::internal::compute_generalized_quadrature(interior, 2, options, overflowing, false);
        assert(failed.quadrature.status == qmomkit::QuadratureStatus::not_realizable && failed.base_node_count == 0);
        assert(failed.classical.weights.empty() && failed.classical.abscissas.empty());
    }

    qmomkit::WheelerOptions fixed;
    fixed.adaptive = false;
    const qmomkit::internal::GeneralizedQuadrature rejected =
        qmomkit::internal::compute_bounded_generalized_quadrature(interior, 2, fixed, gamma, {0.0, 3.5}, false);
    assert(rejected.quadrature.status == qmomkit::QuadratureStatus::not_realizable && rejected.base_node_count == 0);
    assert(rejected.classical.weights.empty() && rejected.classical.abscissas.empty());
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"adaptive_two_node_span_separation_uses_larger_abscissa_magnitude",
             test_adaptive_two_node_span_separation_uses_larger_abscissa_magnitude},
            {"adaptive_two_node_span_separation_is_scale_invariant", test_adaptive_two_node_span_separation_is_scale_invariant},
            {"adaptive_two_node_relative_separation_accepts_small_symmetric_pair",
             test_adaptive_two_node_relative_separation_accepts_small_symmetric_pair},
            {"adaptive_two_node_zero_span_reduces_without_nonfinite_values", test_adaptive_two_node_zero_span_reduces_without_nonfinite_values},
            {"adaptive_density_above_cutoff_is_not_reduced_by_rmin", test_adaptive_density_above_cutoff_is_not_reduced_by_rmin},
            {"cutoff_remains_the_absolute_population_gate", test_cutoff_remains_the_absolute_population_gate},
            {"adaptive_three_node_relative_separation_uses_quadrature_span", test_adaptive_three_node_relative_separation_uses_quadrature_span},
            {"adaptive_near_duplicate_nodes_collapse", test_adaptive_near_duplicate_nodes_collapse},
            {"adaptive_tiny_weight_node_collapse", test_adaptive_tiny_weight_node_collapse},
            {"scaled_weights_transform_quadrature", test_scaled_weights_transform_quadrature},
            {"scaled_abscissas_transform_quadrature", test_scaled_abscissas_transform_quadrature},
            {"adaptive_exact_degenerate_sequence_reduces_before_finite_check", test_adaptive_exact_degenerate_sequence_reduces_before_finite_check},
            {"adaptive_exact_large_abscissa_degenerate_sequence_reduces", test_adaptive_exact_large_abscissa_degenerate_sequence_reduces},
            {"adaptive_roundoff_positive_degenerate_sequence_reduces", test_adaptive_roundoff_positive_degenerate_sequence_reduces},
            {"adaptive_node_count_does_not_depend_on_units_or_number_density", test_adaptive_node_count_does_not_depend_on_units_or_number_density},
            {"adaptive_degenerate_sequences_reduce_at_any_unit_and_location", test_adaptive_degenerate_sequences_reduce_at_any_unit_and_location},
            {"adaptive_relative_weight_threshold_rejection_falls_back_to_one_node",
             test_adaptive_relative_weight_threshold_rejection_falls_back_to_one_node},
            {"adaptive_requested_two_node_negative_variance_recovers_one_node", test_adaptive_requested_two_node_negative_variance_recovers_one_node},
            {"adaptive_requested_three_node_high_rank_sigma_recovers_two_nodes",
             test_adaptive_requested_three_node_high_rank_sigma_recovers_two_nodes},
            {"nonadaptive_singular_sequence_reports_failure", test_nonadaptive_singular_sequence_reports_failure},
            {"fixed_count_negative_variance_remains_strict_failure", test_fixed_count_negative_variance_remains_strict_failure},
            {"adaptive_scaled_requested_two_node_negative_variance_recovers_one_node",
             test_adaptive_scaled_requested_two_node_negative_variance_recovers_one_node},
            {"adaptive_negative_mass_remains_failure", test_adaptive_negative_mass_remains_failure},
            {"invalid_input_requires_two_moments_per_node", test_invalid_input_requires_two_moments_per_node},
            {"zero_requested_nodes_reports_invalid_input", test_zero_requested_nodes_reports_invalid_input},
            {"nonfinite_moment_reports_invalid_input", test_nonfinite_moment_reports_invalid_input},
            {"fixed_count_refuses_sequences_supporting_fewer_nodes", test_fixed_count_refuses_sequences_supporting_fewer_nodes},
            {"fixed_count_reports_the_documented_rounding_bound", test_fixed_count_reports_the_documented_rounding_bound},
            {"invalid_wheeler_options_fail_before_inversion", test_invalid_wheeler_options_fail_before_inversion},
            {"recurrence_reports_input_failures", test_recurrence_reports_input_failures},
            {"recurrence_entry_zero_and_lengths", test_recurrence_entry_zero_and_lengths},
            {"recurrence_tolerance_is_the_documented_bound", test_recurrence_tolerance_is_the_documented_bound},
            {"recurrence_decides_the_node_count", test_recurrence_decides_the_node_count},
            {"hyperbolic_reports_input_failures", test_hyperbolic_reports_input_failures},
            {"hyperbolic_reads_no_moments_beyond_m2n", test_hyperbolic_reads_no_moments_beyond_m2n},
            {"hyperbolic_on_the_boundary_returns_the_classical_rule", test_hyperbolic_on_the_boundary_returns_the_classical_rule},
            {"hyperbolic_below_the_boundary_returns_the_classical_rule", test_hyperbolic_below_the_boundary_returns_the_classical_rule},
            {"hyperbolic_overflow_of_the_extra_row", test_hyperbolic_overflow_of_the_extra_row},
            {"hyperbolic_keeps_a_small_weight_in_the_interior", test_hyperbolic_keeps_a_small_weight_in_the_interior},
            {"hyperbolic_does_not_apply_rmin_or_eabs", test_hyperbolic_does_not_apply_rmin_or_eabs},
            {"hyperbolic_n_equal_one_gives_two_nodes_or_refuses_zero_variance", test_hyperbolic_n_equal_one_gives_two_nodes_or_refuses_zero_variance},
            {"hyperbolic_rule_closes_the_next_moment_as_fox_and_laurent_state", test_hyperbolic_rule_closes_the_next_moment_as_fox_and_laurent_state},
            {"hyperbolic_speeds_of_interior_moments_interlace_the_classical_nodes",
             test_hyperbolic_speeds_of_interior_moments_interlace_the_classical_nodes},
            {"hyperbolic_speeds_on_the_boundary_are_those_of_the_classical_quadrature",
             test_hyperbolic_speeds_on_the_boundary_are_those_of_the_classical_quadrature},
            {"hyperbolic_speeds_report_the_failures_of_the_reconstruction", test_hyperbolic_speeds_report_the_failures_of_the_reconstruction},
            {"hyperbolic_speed_weights_are_continuous_at_the_boundary", test_hyperbolic_speed_weights_are_continuous_at_the_boundary},
            {"three_node_hyqmom_of_gaussian_moments_is_gauss_hermite", test_three_node_hyqmom_of_gaussian_moments_is_gauss_hermite},
            {"three_node_hyqmom_puts_the_middle_node_at_the_mean", test_three_node_hyqmom_puts_the_middle_node_at_the_mean},
            {"three_node_hyqmom_differs_from_the_2022_closure_for_skewed_moments",
             test_three_node_hyqmom_differs_from_the_2022_closure_for_skewed_moments},
            {"three_node_hyqmom_on_the_boundary_returns_the_classical_rule", test_three_node_hyqmom_on_the_boundary_returns_the_classical_rule},
            {"three_node_hyqmom_of_one_point_returns_one_node", test_three_node_hyqmom_of_one_point_returns_one_node},
            {"three_node_hyqmom_below_the_boundary_returns_the_classical_rule", test_three_node_hyqmom_below_the_boundary_returns_the_classical_rule},
            {"three_node_hyqmom_reports_input_failures", test_three_node_hyqmom_reports_input_failures},
            {"three_node_hyqmom_reads_no_moments_beyond_m4", test_three_node_hyqmom_reads_no_moments_beyond_m4},
            {"three_node_hyqmom_returns_the_statistics_of_its_quadrature", test_three_node_hyqmom_returns_the_statistics_of_its_quadrature},
            {"three_node_hyqmom_is_exact_under_power_of_two_scaling", test_three_node_hyqmom_is_exact_under_power_of_two_scaling},
            {"three_node_hyqmom_at_a_coordinate_scale_removes_a_node_made_of_rounding",
             test_three_node_hyqmom_at_a_coordinate_scale_removes_a_node_made_of_rounding},
            {"three_node_hyqmom_at_a_coordinate_scale_gives_one_node_for_a_constant",
             test_three_node_hyqmom_at_a_coordinate_scale_gives_one_node_for_a_constant},
            {"three_node_hyqmom_of_data_is_unchanged_by_scales_up_to_the_root_mean_square",
             test_three_node_hyqmom_of_data_is_unchanged_by_scales_up_to_the_root_mean_square},
            {"three_node_hyqmom_from_zero_variance_returns_one_node_at_the_mean",
             test_three_node_hyqmom_from_zero_variance_returns_one_node_at_the_mean},
            {"three_node_hyqmom_from_boundary_statistics_returns_the_two_points",
             test_three_node_hyqmom_from_boundary_statistics_returns_the_two_points},
            {"three_node_hyqmom_from_interior_statistics_matches_the_rule_from_moments",
             test_three_node_hyqmom_from_interior_statistics_matches_the_rule_from_moments},
            {"three_node_hyqmom_from_statistics_is_the_closed_form_for_any_mean",
             test_three_node_hyqmom_from_statistics_is_the_closed_form_for_any_mean},
            {"coordinate_scale_moves_the_hyperbolic_boundary_decision", test_coordinate_scale_moves_the_hyperbolic_boundary_decision},
            {"coordinate_scale_moves_the_generalized_continuation_decision", test_coordinate_scale_moves_the_generalized_continuation_decision},
            {"coordinate_scale_moves_the_generalized_base_selection", test_coordinate_scale_moves_the_generalized_base_selection},
            {"generalized_quadrature_returns_the_classical_rule_it_continues", test_generalized_quadrature_returns_the_classical_rule_it_continues},
            {"generalized_quadrature_without_continuation_holds_no_classical_rule",
             test_generalized_quadrature_without_continuation_holds_no_classical_rule},
        });
}
