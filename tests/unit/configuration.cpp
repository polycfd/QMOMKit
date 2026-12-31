#include "qmomkit/configuration.hpp"

#include "internal/cqmom_case.hpp"
#include "internal/recursive_quadrature.hpp"
#include "qmomkit/distributions.hpp"
#include "qmomkit/moment_reconstruction.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cassert>
#include <clocale>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace
{

const char* qmom_text = R"(
    # leading comment
    [phase_space]
    names = size
    node_counts = 2

    [qmom]
    adaptive = false

    [moments]
    values = 1.0, 0.5, 0.5, 0.5
)";

const char* cqmom_text = R"(
[phase_space]
names = size, velocity
node_counts = 1, 1
conditioning_order = 1, 0

[qmom]
adaptive = true

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 1.5
M[1,0] = 0.5
M[1,1] = 0.75
)";

std::string qmom_case_text_with_runtime(const std::string& runtime)
{
    return R"(
[phase_space]
node_counts = 1

[moments]
values = 1.0, 0.0
)" + runtime;
}

std::string cqmom_case_text_with_runtime(const std::string& runtime)
{
    return R"(
[phase_space]
node_counts = 1, 1

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)" + runtime;
}

template <class T> bool has_failure(const qmomkit::config::ConfigurationResult<T>& result)
{
    return !result && !result.error().empty();
}

template <class T> bool has_message_fragment(const qmomkit::config::ConfigurationResult<T>& result, const std::string& fragment)
{
    return result.error().find(fragment) != std::string::npos;
}

template <class T, class = void> struct has_public_value_member : std::false_type
{
};

template <class T> struct has_public_value_member<T, std::void_t<decltype(std::declval<T&>().value)>> : std::true_type
{
};

void assert_near(const double actual, const double expected)
{
    assert(std::abs(actual - expected) <= 1.0e-13);
}

void assert_moments_near(const qmomkit::MomentSet& actual, const qmomkit::MomentSet& expected)
{
    assert(actual.size() == expected.size());
    for (std::size_t order = 0; order < actual.size(); ++order)
    {
        assert_near(actual[order], expected[order]);
    }
}

void assert_tensor_near(const qmomkit::RawMomentTensor& actual, const qmomkit::RawMomentTensor& expected)
{
    assert(actual.extents == expected.extents);
    assert(actual.values.size() == expected.values.size());
    for (std::size_t flat_index = 0; flat_index < actual.values.size(); ++flat_index)
    {
        assert_near(actual.values[flat_index], expected.values[flat_index]);
    }
}

std::vector<double> raw_moments_from_terminals_2d(const std::vector<double>& weights, const std::vector<std::vector<double>>& abscissas)
{
    std::vector<double> moments(16, 0.0);
    for (std::size_t ix = 0; ix < 4; ++ix)
    {
        for (std::size_t iy = 0; iy < 4; ++iy)
        {
            double moment = 0.0;
            for (std::size_t node = 0; node < weights.size(); ++node)
            {
                moment += weights[node] * std::pow(abscissas[0][node], static_cast<int>(ix)) * std::pow(abscissas[1][node], static_cast<int>(iy));
            }
            moments[4 * ix + iy] = moment;
        }
    }
    return moments;
}

std::string cqmom_adaptive_text(const std::vector<double>& weights, const std::vector<std::vector<double>>& abscissas,
                                const std::vector<std::size_t>& conditioning_order)
{
    const std::vector<double> moments = raw_moments_from_terminals_2d(weights, abscissas);
    std::ostringstream text;
    text.precision(17);
    text << "[phase_space]\n"
         << "node_counts = 2, 2\n"
         << "conditioning_order = " << conditioning_order[0] << ", " << conditioning_order[1] << "\n\n"
         << "[qmom]\n"
         << "adaptive = true\n\n"
         << "[cqmom]\n"
         << "diagnostic_level = basic\n\n"
         << "[moments]\n"
         << "extents = 4, 4\n";
    for (std::size_t ix = 0; ix < 4; ++ix)
    {
        for (std::size_t iy = 0; iy < 4; ++iy)
        {
            text << "M[" << ix << "," << iy << "] = " << moments[4 * ix + iy] << '\n';
        }
    }
    return text.str();
}

void assert_cqmom_moments_near(const qmomkit::CqmomMomentData& actual, const qmomkit::CqmomMomentData& expected)
{
    assert(actual.layout.hierarchy.node_counts() == expected.layout.hierarchy.node_counts());
    assert(actual.layout.hierarchy.conditioning_order() == expected.layout.hierarchy.conditioning_order());
    assert(actual.layout.required_indices == expected.layout.required_indices);
    assert(actual.values.size() == expected.values.size());
    for (std::size_t index = 0; index < actual.values.size(); ++index)
    {
        assert_near(actual.values[index], expected.values[index]);
    }
}

// Compare CQMOM moments against an analytically computed full tensor. Only the
// moments the hierarchy reconstructs from are held by a case, so the expected
// tensor is reduced the same way before comparison; entries outside that set
// are not part of the case and are deliberately not checked here.
void assert_cqmom_moments_near_tensor(const qmomkit::CqmomMomentData& actual, const qmomkit::RawMomentTensor& expected_tensor)
{
    assert_cqmom_moments_near(actual, qmomkit::extract_cqmom_moments(expected_tensor, actual.layout));
}

void assert_cqmom_quadratures_near(const qmomkit::CqmomQuadrature& actual, const qmomkit::CqmomQuadrature& expected)
{
    assert(actual.hierarchy().node_counts() == expected.hierarchy().node_counts());
    assert(actual.hierarchy().conditioning_order() == expected.hierarchy().conditioning_order());
    assert(actual.weights().size() == expected.weights().size());
    assert(actual.abscissas().size() == expected.abscissas().size());
    for (std::size_t node = 0; node < actual.weights().size(); ++node)
    {
        assert_near(actual.weights()[node], expected.weights()[node]);
    }
    for (std::size_t dimension = 0; dimension < actual.abscissas().size(); ++dimension)
    {
        assert(actual.abscissas()[dimension].size() == expected.abscissas()[dimension].size());
        for (std::size_t node = 0; node < actual.abscissas()[dimension].size(); ++node)
        {
            assert_near(actual.abscissas()[dimension][node], expected.abscissas()[dimension][node]);
        }
    }
}

void assert_coordinate_support_matches_shifted_interval(const qmomkit::CqmomAbscissaBounds& support)
{
    assert(support.size() == 2);
    assert(!support[0].has_value());
    assert(support[1].has_value());
    assert_near(support[1]->lower, 2.0);
    assert_near(support[1]->upper, 5.0);
}

void assert_realizability_policies_match(const qmomkit::RealizabilityPolicy& actual, const qmomkit::RealizabilityPolicy& expected)
{
    assert(actual.check_mode == expected.check_mode);
    assert(actual.support == expected.support);
    assert(actual.accept_boundary == expected.accept_boundary);
    assert(actual.accept_indeterminate == expected.accept_indeterminate);
    assert_near(actual.options.tolerance, expected.options.tolerance);
    assert(actual.interval.has_value() == expected.interval.has_value());
    if (actual.interval.has_value())
    {
        assert_near(actual.interval->lower, expected.interval->lower);
        assert_near(actual.interval->upper, expected.interval->upper);
    }
}

struct MoveOnlyValue
{
    explicit MoveOnlyValue(const int input) : value(std::make_unique<int>(input)) {}
    MoveOnlyValue(MoveOnlyValue&&) noexcept = default;
    MoveOnlyValue& operator=(MoveOnlyValue&&) noexcept = default;
    MoveOnlyValue(const MoveOnlyValue&) = delete;
    MoveOnlyValue& operator=(const MoveOnlyValue&) = delete;

    std::unique_ptr<int> value;
};

void test_configuration_result_api()
{
    qmomkit::config::ConfigurationResult<std::string> success{"moments"};
    static_assert(!has_public_value_member<decltype(success)>::value, "ConfigurationResult must not expose a public value field.");
    assert(success);
    assert(success.ok());
    assert(success.error().empty());
    success.value() = "quadrature";
    const auto& const_success = success;
    assert(const_success.value() == "quadrature");
    assert(std::move(success).value() == "quadrature");

    qmomkit::config::ConfigurationResult<MoveOnlyValue> move_only{MoveOnlyValue{7}};
    MoveOnlyValue moved = std::move(move_only).value();
    assert(*moved.value == 7);

    const auto failed = qmomkit::config::ConfigurationResult<int>::failure("configuration failed");
    assert(!failed);
    assert(!failed.ok());
    assert(failed.error() == "configuration failed");
}

void test_valid_qmom_matches_programmatic_case()
{
    const auto configured = qmomkit::config::parse_qmom(qmom_text, "qmom-test");
    assert(configured.ok());
    const qmomkit::QmomCase direct_qmom_case{qmomkit::MomentSet({1.0, 0.5, 0.5, 0.5}), 2, {}};
    assert(configured.value().node_count == direct_qmom_case.node_count);
    assert(configured.value().moments.values() == direct_qmom_case.moments.values());
    assert(!configured.value().qmom_options.adaptive);

    const auto configured_result = qmomkit::compute_qmom(configured.value());
    const auto direct_result = qmomkit::compute_qmom(direct_qmom_case);
    assert(configured_result.ok());
    assert(direct_result.ok());
    assert(configured_result.weights == direct_result.weights);
    assert(configured_result.abscissas == direct_result.abscissas);

    const auto adaptive = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[qmom]\nadaptive=true\n[moments]\nvalues=1,0\n");
    assert(adaptive.ok());
    assert(adaptive.value().qmom_options.adaptive);

    const std::size_t impossible_node_count = std::numeric_limits<std::size_t>::max() / 2 + 1;
    const auto impossible =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=" + std::to_string(impossible_node_count) + "\n[moments]\nvalues=1,0\n");
    assert(!impossible.ok());
    assert(has_message_fragment(impossible, "too large"));
}

void test_qmom_case_parses_abscissa_bounds()
{
    const auto unbounded = qmomkit::config::parse_qmom(qmom_text, "qmom-unbounded");
    assert(unbounded.ok());
    assert(!unbounded.value().abscissa_bounds.has_value());

    const auto bounded = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2
support_lower = 0.0
support_upper = 1.0

[moments]
values = 1.0, 0.5, 0.3125, 0.21875
)",
                                                     "qmom-bounded");
    assert(bounded.ok());
    assert(bounded.value().abscissa_bounds.has_value());
    assert_near(bounded.value().abscissa_bounds->lower, 0.0);
    assert_near(bounded.value().abscissa_bounds->upper, 1.0);

    const auto explicitly_unbounded = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1
support_lower = none
support_upper = none

[moments]
values = 1.0, 0.5
)");
    assert(explicitly_unbounded.ok());
    assert(!explicitly_unbounded.value().abscissa_bounds.has_value());

    const auto rejected = [](const char* support_entries)
    {
        const auto result = qmomkit::config::parse_qmom(std::string(R"(
[phase_space]
node_counts = 1
)") + support_entries + R"(
[moments]
values = 1.0, 0.5
)");
        assert(!result.ok());
    };
    rejected("support_lower = 0.0\n");
    rejected("support_lower = none\nsupport_upper = 1.0\n");
    rejected("support_lower = 0.0, 1.0\nsupport_upper = 1.0, 2.0\n");
    rejected("support_lower = 1.0\nsupport_upper = 1.0\n");
}

// A QMOM file for n = 2 with the given [phase_space] lines before its moments
// or initialization.
std::string qmom_file(const std::string& phase_space_lines, const std::string& rest)
{
    return "[phase_space]\nnode_counts = 2\n" + phase_space_lines + rest;
}

const std::string normal_initialization = "[initial]\ntype = distribution\nfamily = normal\nmean = 0\nstandard_deviation = 1\n";

void test_qmom_family_key_selects_the_quadrature_family()
{
    // [phase_space] qmom_family sets QmomCase::family, with explicit moments
    // and with [initial]; without the key the family is classical.
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    for (const std::string& rest : {five_moments, normal_initialization})
    {
        const auto hyperbolic = qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n", rest));
        assert(hyperbolic.ok());
        assert(hyperbolic.value().family == qmomkit::QmomFamily::hyperbolic);
        assert(hyperbolic.value().node_count == 2);

        const auto classical = qmomkit::config::parse_qmom(qmom_file("qmom_family = classical\n", rest));
        assert(classical.ok());
        assert(classical.value().family == qmomkit::QmomFamily::classical);
    }
    const auto without_key = qmomkit::config::parse_qmom(qmom_text, "qmom-test");
    assert(without_key.ok());
    assert(without_key.value().family == qmomkit::QmomFamily::classical);
}

void test_qmom_family_rejects_other_values()
{
    // Another value or a list is invalid at the key's line, also where the
    // initial condition alone is parsed and no order is inferred.
    const std::string message = "f.qmom:3: phase_space.qmom_family must be classical, hyperbolic or generalized.";
    for (const char* value : {"qmom_family = bogus\n", "qmom_family = hyperbolic, classical\n"})
    {
        const std::string text = qmom_file(value, "[moments]\nvalues = 1, 0, 1, 0, 3\n");
        assert(qmomkit::config::parse_qmom(text, "f.qmom").error() == message);
        assert(qmomkit::config::parse_qmom_initial_condition(text, "f.qmom").error() == message);
        assert(qmomkit::config::parse_qmom_initial_condition(qmom_file(value, normal_initialization + "maximum_order = 4\n"), "f.qmom").error() ==
               message);
    }
}

void test_qmom_file_refuses_the_chyqmom_family()
{
    // The chyqmom family declares CQMOM coordinates that CHyQMOM reconstructs
    // together, so a QMOM file refuses it at the line of qmom_family with the
    // message of a QMOM case of that family.
    const std::string message =
        "f.qmom:3: The chyqmom family declares CQMOM coordinates that CHyQMOM reconstructs together and is not a QMOM family.";
    const std::string text = qmom_file("qmom_family = chyqmom\n", "[moments]\nvalues = 1, 0, 1, 0, 3\n");
    assert(qmomkit::config::parse_qmom(text, "f.qmom").error() == message);
    assert(qmomkit::config::parse_qmom_initial_condition(text, "f.qmom").error() == message);
}

void test_qmom_family_sets_the_inferred_maximum_order()
{
    // Without initial.maximum_order, the order is the highest the family
    // reads: 2N = 4 for the hyperbolic and generalized families, 2N - 1 = 3 for
    // the classical one.
    for (const auto& [family_line, order] : {std::pair<std::string, std::size_t>{"qmom_family = hyperbolic\n", 4},
                                             std::pair<std::string, std::size_t>{"qmom_family = generalized\ngeneralized_node_counts = 6\n", 4},
                                             std::pair<std::string, std::size_t>{"", 3}})
    {
        const std::string text = qmom_file(family_line, normal_initialization);
        const auto initial_condition = qmomkit::config::parse_qmom_initial_condition(text);
        assert(initial_condition.ok());
        assert(std::get<qmomkit::config::DistributionInitialization>(initial_condition.value()).maximum_order == order);

        const auto configured = qmomkit::config::parse_qmom(text);
        assert(configured.ok());
        assert(configured.value().moments.size() == order + 1);

        // A mixture infers its order the same way.
        const std::string mixture = qmom_file(family_line, "[initial]\ntype = mixture\n[initial.mixture.component.0]\nfamily = normal\n"
                                                           "number_density = 1.0\nmean = 0\nstandard_deviation = 1\n");
        const auto mixture_condition = qmomkit::config::parse_qmom_initial_condition(mixture);
        assert(mixture_condition.ok());
        assert(std::get<qmomkit::config::MixtureInitialization>(mixture_condition.value()).maximum_order == order);
    }
}

void test_qmom_family_needs_two_n_plus_one_moments()
{
    // Four moments, given or generated, are too few for the hyperbolic family
    // with n = 2. Three, fewer than even the classical family reads, give the
    // message of the hyperbolic family too.
    const std::string message = "f.qmom: QMOM requires at least 2 * node_count + 1 moments for the hyperbolic family.";
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n", "[moments]\nvalues = 1, 0, 1, 0\n"), "f.qmom").error() == message);
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n", "[moments]\nvalues = 1, 0, 1\n"), "f.qmom").error() == message);
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n", normal_initialization + "maximum_order = 3\n"), "f.qmom").error() ==
           message);
    assert(qmomkit::config::parse_qmom(qmom_file("", "[moments]\nvalues = 1, 0, 1, 0\n")).ok());
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\ngeneralized_node_counts = 6\n", "[moments]\nvalues = 1, 0, 1, 0\n"),
                                       "f.qmom")
               .error() == "f.qmom: QMOM requires at least 2 * node_count + 1 moments for the generalized family.");
}

void test_qmom_family_takes_no_abscissa_bounds()
{
    // Bounds with the hyperbolic family are refused from a file at the line of
    // support_lower, also before too few moments are reported. The classical
    // family keeps them. Supports of `none` are no bounds, so the hyperbolic
    // family takes them.
    const std::string message = "The hyperbolic QMOM family takes no abscissa bounds.";
    const std::string bounds = "support_lower = -5\nsupport_upper = 5\n";
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n" + bounds, five_moments), "f.qmom").error() == "f.qmom:4: " + message);
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\n" + bounds, "[moments]\nvalues = 1, 0, 1, 0\n"), "f.qmom").error() ==
           "f.qmom:4: " + message);
    assert(qmomkit::config::parse_qmom(qmom_file(bounds, five_moments)).ok());
    const auto unbounded =
        qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\nsupport_lower = none\nsupport_upper = none\n", five_moments));
    assert(unbounded.ok());
    assert(!unbounded.value().abscissa_bounds.has_value());
}

void test_qmom_absorbing_lower_key_sets_the_case()
{
    // [phase_space] absorbing_lower sets QmomCase::absorbing_lower, with
    // explicit moments and with [initial]. Without the key, it is false.
    const std::string bounds = "support_lower = 0\nsupport_upper = 10\n";
    for (const std::string& rest : {std::string("[moments]\nvalues = 1, 1, 2, 6\n"), normal_initialization})
    {
        const auto on = qmomkit::config::parse_qmom(qmom_file(bounds + "absorbing_lower = true\n", rest));
        assert(on.ok());
        assert(on.value().absorbing_lower);
        const auto off = qmomkit::config::parse_qmom(qmom_file(bounds + "absorbing_lower = false\n", rest));
        assert(off.ok());
        assert(!off.value().absorbing_lower);
        const auto absent = qmomkit::config::parse_qmom(qmom_file(bounds, rest));
        assert(absent.ok());
        assert(!absent.value().absorbing_lower);
    }
}

void test_qmom_absorbing_lower_key_must_be_true_or_false()
{
    const auto parsed = qmomkit::config::parse_qmom(
        qmom_file("support_lower = 0\nsupport_upper = 10\nabsorbing_lower = yes\n", "[moments]\nvalues = 1, 1, 2, 6\n"), "f.qmom");
    assert(parsed.error() == "f.qmom:5: Key 'phase_space.absorbing_lower' must be true or false.");
}

void test_qmom_absorbing_lower_key_reports_its_refusals_at_its_line()
{
    // Without abscissa bounds, and with fixed node counts, a file with the
    // switch is refused at the line of absorbing_lower, with the messages of
    // state_candidate.
    const std::string four_moments = "[moments]\nvalues = 1, 1, 2, 6\n";
    assert(qmomkit::config::parse_qmom(qmom_file("absorbing_lower = true\n", four_moments), "f.qmom").error() ==
           "f.qmom:3: An absorbing lower boundary requires abscissa bounds.");
    assert(qmomkit::config::parse_qmom(
               qmom_file("support_lower = 0\nsupport_upper = 10\nabsorbing_lower = true\n", four_moments + "\n[qmom]\nadaptive = false\n"), "f.qmom")
               .error() == "f.qmom:5: An absorbing lower boundary requires adaptive node counts.");
}

void test_cqmom_files_reject_the_absorbing_lower_key()
{
    // CQMOM states have no absorbing lower boundary, so both CQMOM loaders
    // report the key as unknown.
    std::string with_key = cqmom_text;
    const std::string conditioning = "conditioning_order = 1, 0\n";
    with_key.insert(with_key.find(conditioning) + conditioning.size(), "absorbing_lower = true\n");
    assert(has_message_fragment(qmomkit::config::parse_cqmom_prepared(with_key, "cqmom-test"), "Unknown key 'phase_space.absorbing_lower'."));
    assert(has_message_fragment(qmomkit::config::parse_cqmom(with_key, "cqmom-test"), "Unknown key 'phase_space.absorbing_lower'."));
}

void test_qmom_generalized_keys_set_the_generalized_options()
{
    // qmom_family = generalized reads generalized_node_counts, and
    // generalized_continuation and generalized_nu, which default to normal
    // and 1.
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    const auto configured = qmomkit::config::parse_qmom(qmom_file(
        "qmom_family = generalized\ngeneralized_node_counts = 6\ngeneralized_continuation = normal\ngeneralized_nu = -0.5\n", five_moments));
    assert(configured.ok());
    const qmomkit::QmomCase& qmom_case = configured.value();
    assert(qmom_case.family == qmomkit::QmomFamily::generalized);
    assert(qmom_case.generalized_options.node_count == 6);
    assert(qmom_case.generalized_options.continuation == qmomkit::GeneralizedContinuation::normal);
    assert(qmom_case.generalized_options.nu == -0.5);

    const auto defaults = qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\ngeneralized_node_counts = 3\n", five_moments));
    assert(defaults.ok());
    assert(defaults.value().generalized_options.continuation == qmomkit::GeneralizedContinuation::normal);
    assert(defaults.value().generalized_options.nu == 1.0);
    assert(qmomkit::compute_qmom(defaults.value()).weights.size() == 3);

    const auto gamma = qmomkit::config::parse_qmom(
        qmom_file("qmom_family = generalized\ngeneralized_node_counts = 6\ngeneralized_continuation = gamma\n", five_moments));
    assert(gamma.ok());
    assert(gamma.value().generalized_options.continuation == qmomkit::GeneralizedContinuation::gamma);

    const auto lognormal = qmomkit::config::parse_qmom(
        qmom_file("qmom_family = generalized\ngeneralized_node_counts = 6\ngeneralized_continuation = lognormal\n", five_moments));
    assert(lognormal.ok());
    assert(lognormal.value().generalized_options.continuation == qmomkit::GeneralizedContinuation::lognormal);

    const auto beta = qmomkit::config::parse_qmom(
        qmom_file("qmom_family = generalized\ngeneralized_node_counts = 6\ngeneralized_continuation = beta\n", five_moments));
    assert(beta.ok());
    assert(beta.value().generalized_options.continuation == qmomkit::GeneralizedContinuation::beta);
}

void test_qmom_generalized_node_counts_is_required_and_exceeds_node_counts()
{
    // N has no default, and it must be one positive integer above node_counts.
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\n", five_moments), "f.qmom").error() ==
           "f.qmom: Missing required key 'phase_space.generalized_node_counts'.");
    for (const char* value : {"generalized_node_counts = 2\n", "generalized_node_counts = 1\n"})
    {
        assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\n" + std::string(value), five_moments), "f.qmom").error() ==
               "f.qmom:4: phase_space.generalized_node_counts must exceed phase_space.node_counts.");
    }
    for (const char* value : {"generalized_node_counts = 0\n", "generalized_node_counts = 6, 7\n", "generalized_node_counts = many\n"})
    {
        assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\n" + std::string(value), five_moments), "f.qmom").error() ==
               "f.qmom:4: QMOM generalized_node_counts must contain exactly one positive integer.");
    }
}

void test_qmom_generalized_continuation_and_nu_take_valid_values()
{
    // The continuation is normal, gamma, lognormal or beta, and nu is a finite
    // number.
    const std::string lines = "qmom_family = generalized\ngeneralized_node_counts = 6\n";
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    assert(qmomkit::config::parse_qmom(qmom_file(lines + "generalized_continuation = uniform\n", five_moments), "f.qmom").error() ==
           "f.qmom:5: phase_space.generalized_continuation must be normal, gamma, lognormal or beta.");
    assert(qmomkit::config::parse_qmom(qmom_file(lines + "generalized_nu = inf\n", five_moments), "f.qmom").error() ==
           "f.qmom:5: Key 'phase_space.generalized_nu' must be a finite number.");
}

void test_qmom_generalized_keys_need_the_generalized_family()
{
    // With another family, a key of the generalized family would have no
    // effect.
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    assert(qmomkit::config::parse_qmom(qmom_file("generalized_node_counts = 6\n", five_moments), "f.qmom").error() ==
           "f.qmom:3: Key 'phase_space.generalized_node_counts' has no effect with 'qmom_family = classical'.");
    assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = hyperbolic\ngeneralized_nu = 2\n", five_moments), "f.qmom").error() ==
           "f.qmom:4: Key 'phase_space.generalized_nu' has no effect with 'qmom_family = hyperbolic'.");

    // The initial condition alone is refused the same way, with explicit
    // moments and with [initial].
    for (const std::string& rest : {five_moments, normal_initialization})
    {
        assert(qmomkit::config::parse_qmom_initial_condition(qmom_file("generalized_node_counts = 6\n", rest), "f.qmom").error() ==
               "f.qmom:3: Key 'phase_space.generalized_node_counts' has no effect with 'qmom_family = classical'.");
    }
    assert(qmomkit::config::parse_qmom_initial_condition(qmom_file("qmom_family = generalized\ngeneralized_nu = 2\n", five_moments)).ok());
}

void test_qmom_generalized_nu_has_no_effect_without_the_normal_continuation()
{
    // Only the normal continuation reads nu, so nu is an error with the gamma,
    // lognormal and beta continuations.
    const std::string five_moments = "[moments]\nvalues = 1, 0, 1, 0, 3\n";
    for (const std::string continuation : {"gamma", "lognormal", "beta"})
    {
        assert(qmomkit::config::parse_qmom(qmom_file("qmom_family = generalized\ngeneralized_node_counts = 6\ngeneralized_continuation = " +
                                                         continuation + "\ngeneralized_nu = 2\n",
                                                     five_moments),
                                           "f.qmom")
                   .error() == "f.qmom:6: Key 'phase_space.generalized_nu' has no effect with 'generalized_continuation = " + continuation + "'.");
    }
}

void test_qmom_generalized_abscissa_bounds_are_refused_only_with_the_normal_continuation()
{
    // Bounds with the normal continuation are refused from a file at the line
    // of support_lower. The gamma, lognormal and beta continuations keep them:
    // the moments of the exponential number density give the six gamma nodes
    // within [0, 100], those of a lognormal number density with eta = 1.1 the
    // six lognormal nodes, and those of the beta number density
    // x^(-1/2) (1 - x)^(1/2) mapped to [0, 2] the six beta nodes within [0, 2].
    const std::string message = "The normal continuation of the generalized QMOM family takes no abscissa bounds.";
    const std::string lines = "qmom_family = generalized\ngeneralized_node_counts = 6\n";
    const std::string bounds = "support_lower = 0\nsupport_upper = 100\n";
    const std::string exponential = "[moments]\nvalues = 1, 1, 2, 6, 24\n";
    assert(qmomkit::config::parse_qmom(qmom_file(lines + bounds, exponential), "f.qmom").error() == "f.qmom:5: " + message);
    const auto gamma = qmomkit::config::parse_qmom(qmom_file(lines + "generalized_continuation = gamma\n" + bounds, exponential));
    assert(gamma.ok());
    assert(gamma.value().abscissa_bounds.has_value() && gamma.value().abscissa_bounds->lower == 0.0 && gamma.value().abscissa_bounds->upper == 100.0);
    const qmomkit::QmomResult result = qmomkit::compute_qmom(gamma.value());
    assert(result.ok() && result.weights.size() == 6);

    const std::string lognormal_moments = "[moments]\nvalues = 1, 1.1, 1.4641, 2.357947691, 4.59497298635722\n";
    const auto lognormal = qmomkit::config::parse_qmom(qmom_file(lines + "generalized_continuation = lognormal\n" + bounds, lognormal_moments));
    assert(lognormal.ok());
    assert(lognormal.value().abscissa_bounds.has_value() && lognormal.value().abscissa_bounds->lower == 0.0 &&
           lognormal.value().abscissa_bounds->upper == 100.0);
    const qmomkit::QmomResult lognormal_result = qmomkit::compute_qmom(lognormal.value());
    assert(lognormal_result.ok() && lognormal_result.weights.size() == 6);

    const std::string beta_moments = "[moments]\nvalues = 1, 0.5, 0.5, 0.625, 0.875\n";
    const auto beta =
        qmomkit::config::parse_qmom(qmom_file(lines + "generalized_continuation = beta\nsupport_lower = 0\nsupport_upper = 2\n", beta_moments));
    assert(beta.ok());
    assert(beta.value().abscissa_bounds.has_value() && beta.value().abscissa_bounds->lower == 0.0 && beta.value().abscissa_bounds->upper == 2.0);
    const qmomkit::QmomResult beta_result = qmomkit::compute_qmom(beta.value());
    assert(beta_result.ok() && beta_result.weights.size() == 6);
    assert(beta_result.abscissas.front() > 0.0 && beta_result.abscissas.back() < 2.0);
}

// The full tensor of the raw moments of weighted points over the given
// extents. points[q] holds the coordinates of point q in phase-space order.
qmomkit::RawMomentTensor tensor_of_points(const std::vector<std::size_t>& extents, const std::vector<double>& weights,
                                          const std::vector<std::vector<double>>& points)
{
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (std::size_t point = 0; point < weights.size(); ++point)
        {
            double contribution = weights[point];
            for (std::size_t dimension = 0; dimension < extents.size(); ++dimension)
            {
                contribution *= std::pow(points[point][dimension], static_cast<int>(index[dimension]));
            }
            values[flat] += contribution;
        }
    }
    return {extents, values};
}

// A CQMOM file with node counts 2, 2, the given [phase_space] lines from line
// 3 on, and the full tensor as explicit moments, printed so that every value
// reads back exactly.
std::string cqmom_file_with_tensor(const std::string& phase_space_lines, const qmomkit::RawMomentTensor& tensor)
{
    std::ostringstream text;
    text.precision(17);
    text << "[phase_space]\nnode_counts = 2, 2\n"
         << phase_space_lines << "\n[moments]\nextents = " << tensor.extents[0] << ", " << tensor.extents[1] << '\n';
    for (std::size_t flat = 0; flat < tensor.values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, tensor.extents);
        text << "M[" << index[0] << "," << index[1] << "] = " << tensor.values[flat] << '\n';
    }
    return text.str();
}

// Four points of the second coordinate at each of two values of the first,
// over the extents of a classical first and a hyperbolic second coordinate
// with node count 2.
qmomkit::RawMomentTensor hyperbolic_last_tensor()
{
    return tensor_of_points({4, 5}, std::vector<double>(8, 0.125),
                            {{-0.5, -1.0}, {-0.5, 0.0}, {-0.5, 0.5}, {-0.5, 2.0}, {1.5, -2.0}, {1.5, -0.5}, {1.5, 1.0}, {1.5, 1.5}});
}

qmomkit::PhaseSpaceHierarchy hierarchy_with_families(const std::vector<qmomkit::QmomFamily>& families,
                                                     std::vector<std::size_t> conditioning_order = {0, 1})
{
    qmomkit::HierarchyFamilies hierarchy_families;
    for (const qmomkit::QmomFamily family : families)
    {
        hierarchy_families.coordinates.push_back({family});
    }
    return qmomkit::PhaseSpaceHierarchy({2, 2}, std::move(conditioning_order), hierarchy_families);
}

void test_cqmom_qmom_family_key_sets_the_coordinate_families()
{
    // A CQMOM file gives the family of each coordinate in phase-space order. A
    // hyperbolic coordinate with node count 2 holds up to three nodes and its
    // layout reads its moment of order 4. Classical entries give the hierarchy
    // of a file without the key.
    const qmomkit::RawMomentTensor tensor = hyperbolic_last_tensor();
    const std::string text = cqmom_file_with_tensor("qmom_family = classical, hyperbolic\n", tensor);
    const auto configured = qmomkit::config::parse_cqmom(text, "f.qmom");
    const auto prepared = qmomkit::config::parse_cqmom_prepared(text, "f.qmom");
    assert(configured.ok() && prepared.ok());
    for (const qmomkit::PhaseSpaceHierarchy* hierarchy : {&configured.value().moments.layout.hierarchy, &prepared.value().hierarchy()})
    {
        assert(hierarchy->families().coordinates.size() == 2);
        assert(hierarchy->families().coordinates[0].family == qmomkit::QmomFamily::classical);
        assert(hierarchy->families().coordinates[1].family == qmomkit::QmomFamily::hyperbolic);
        assert(hierarchy->maximum_node_counts() == std::vector<std::size_t>({2, 3}));
    }
    const qmomkit::CqmomMomentLayout expected_layout =
        qmomkit::create_cqmom_moment_layout(hierarchy_with_families({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}));
    assert(configured.value().moments.layout.required_indices == expected_layout.required_indices);
    assert(configured.value().moments.moment({0, 4}) == tensor.values[4]);

    const auto classical = qmomkit::config::parse_cqmom(cqmom_file_with_tensor("qmom_family = classical, classical\n", tensor), "f.qmom");
    const auto without_key = qmomkit::config::parse_cqmom(cqmom_file_with_tensor("", tensor), "f.qmom");
    assert(classical.ok() && without_key.ok());
    const qmomkit::PhaseSpaceHierarchy& classical_hierarchy = classical.value().moments.layout.hierarchy;
    assert(classical_hierarchy.families().coordinates.empty());
    assert(classical_hierarchy.maximum_node_counts() == without_key.value().moments.layout.hierarchy.maximum_node_counts());
    assert(classical.value().moments.layout.required_indices == without_key.value().moments.layout.required_indices);
    assert(classical.value().moments.values == without_key.value().moments.values);
}

void test_cqmom_file_with_hyperbolic_coordinates_matches_the_case_built_in_code()
{
    // The case of a file and the case built in code from the same moments
    // agree bit for bit in their moments, their quadrature and their initial
    // state, for a hyperbolic parent and for a hyperbolic last coordinate.
    struct Case
    {
        std::string families_line;
        qmomkit::PhaseSpaceHierarchy hierarchy;
        qmomkit::RawMomentTensor tensor;
    };
    const std::vector<Case> cases{
        {"qmom_family = hyperbolic, classical\n", hierarchy_with_families({qmomkit::QmomFamily::hyperbolic, qmomkit::QmomFamily::classical}),
         tensor_of_points({5, 4}, {0.15, 0.15, 0.225, 0.225, 0.125, 0.125},
                          {{-1.0, -1.0}, {-1.0, 0.0}, {0.25, -0.375}, {0.25, 0.625}, {1.5, 0.25}, {1.5, 1.25}})},
        {"qmom_family = classical, hyperbolic\n", hierarchy_with_families({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}),
         hyperbolic_last_tensor()},
    };
    for (const Case& c : cases)
    {
        const auto configured = qmomkit::config::parse_cqmom_prepared(cqmom_file_with_tensor(c.families_line, c.tensor), "f.qmom");
        assert(configured.ok());
        const qmomkit::CqmomCase built{qmomkit::extract_cqmom_moments(c.tensor, qmomkit::create_cqmom_moment_layout(c.hierarchy))};
        const qmomkit::CqmomPreparedCase prepared{built};

        const qmomkit::CqmomResult from_file = qmomkit::compute_cqmom(configured.value());
        const qmomkit::CqmomResult in_code = qmomkit::compute_cqmom(prepared);
        assert(from_file.ok() && in_code.ok());
        assert(from_file.quadrature.weights() == in_code.quadrature.weights());
        assert(from_file.quadrature.abscissas() == in_code.quadrature.abscissas());
        assert(from_file.quadrature.terminal_paths() == in_code.quadrature.terminal_paths());
        assert(configured.value().initial_state().moment_values() == prepared.initial_state().moment_values());
        assert(qmomkit::config::parse_cqmom(cqmom_file_with_tensor(c.families_line, c.tensor)).value().moments.values == built.moments.values);
    }
}

void test_cqmom_initial_condition_reads_the_moments_of_a_hyperbolic_coordinate()
{
    // An independent product initializes the moments of the hierarchy with the
    // families of the file, the moment of order 4 of the hyperbolic coordinate
    // included: number_density (mu^4 + 6 mu^2 sigma^2 + 3 sigma^4) for the
    // normal distribution of the second coordinate.
    const std::string text = R"(
[phase_space]
node_counts = 2, 2
qmom_family = classical, hyperbolic

[initial]
type = independent_product
number_density = 2.5

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)";
    const auto configured = qmomkit::config::parse_cqmom(text);
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(text);
    assert(configured.ok() && initial.ok());
    const auto expected = qmomkit::config::initialize_cqmom_moments(
        initial.value(), hierarchy_with_families({qmomkit::QmomFamily::classical, qmomkit::QmomFamily::hyperbolic}));
    assert(expected.ok());
    assert(configured.value().moments.layout.required_indices == expected.value().layout.required_indices);
    assert(configured.value().moments.values == expected.value().values);
    assert(std::abs(configured.value().moments.moment({0, 4}) - 2.5 * 9.73046875) <= 1.0e-13 * 2.5 * 9.73046875);
}

void test_cqmom_qmom_family_needs_one_entry_per_dimension()
{
    const std::string message = "f.qmom:3: phase_space.qmom_family must contain one entry per phase-space dimension.";
    for (const std::string line : {"qmom_family = hyperbolic\n", "qmom_family = classical, hyperbolic, classical\n"})
    {
        assert(qmomkit::config::parse_cqmom(cqmom_file_with_tensor(line, hyperbolic_last_tensor()), "f.qmom").error() == message);
        assert(qmomkit::config::parse_cqmom_prepared(cqmom_file_with_tensor(line, hyperbolic_last_tensor()), "f.qmom").error() == message);
    }
}

void test_cqmom_qmom_family_refuses_unknown_entries()
{
    // A misspelt name is refused, and a trailing comma like an empty entry, as
    // in node_counts and names.
    const std::string message = "f.qmom:3: phase_space.qmom_family must contain classical, hyperbolic, generalized or chyqmom entries.";
    for (const std::string line : {"qmom_family = classical, hyperbolical\n", "qmom_family = classical, hyperbolic,\n"})
    {
        assert(qmomkit::config::parse_cqmom(cqmom_file_with_tensor(line, hyperbolic_last_tensor()), "f.qmom").error() == message);
        assert(qmomkit::config::parse_cqmom_prepared(cqmom_file_with_tensor(line, hyperbolic_last_tensor()), "f.qmom").error() == message);
    }
}

void test_cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds_from_a_file()
{
    // Bounds on the hyperbolic coordinate are refused at the line of
    // support_lower, as in a QMOM file. Bounds on the classical coordinate of
    // the same file are kept, and none on the hyperbolic coordinate is no
    // bound.
    const std::string families = "qmom_family = classical, hyperbolic\n";
    const qmomkit::RawMomentTensor tensor = hyperbolic_last_tensor();
    const auto bounded_hyperbolic =
        qmomkit::config::parse_cqmom(cqmom_file_with_tensor(families + "support_lower = none, -5\nsupport_upper = none, 5\n", tensor), "f.qmom");
    assert(bounded_hyperbolic.error() == "f.qmom:4: The hyperbolic QMOM family takes no abscissa bounds.");

    const auto bounded_classical =
        qmomkit::config::parse_cqmom_prepared(cqmom_file_with_tensor(families + "support_lower = -1, none\nsupport_upper = 2, none\n", tensor));
    assert(bounded_classical.ok());
    assert(bounded_classical.value().abscissa_bounds()[0].has_value() && !bounded_classical.value().abscissa_bounds()[1].has_value());
    assert(qmomkit::compute_cqmom(bounded_classical.value()).ok());

    assert(qmomkit::config::parse_cqmom(cqmom_file_with_tensor(families + "support_lower = none, none\nsupport_upper = none, none\n", tensor)).ok());
}

// The moments of four weighted points over the extents of two chyqmom
// coordinates, 5 in each coordinate.
qmomkit::RawMomentTensor chyqmom_moment_tensor()
{
    return tensor_of_points({5, 5}, {0.625, 0.125, 0.125, 0.125}, {{-0.75, -1.75}, {0.5, -1.0}, {1.0, -0.25}, {2.25, -3.0}});
}

void test_cqmom_file_declares_chyqmom_coordinates()
{
    // qmom_family = chyqmom, chyqmom declares two chyqmom coordinates, as the
    // family chyqmom of two coordinates does in code. In either conditioning
    // order, the case of the file and the case built in code from the same
    // moments agree bit for bit in their moments, their quadrature and their
    // initial state.
    const qmomkit::RawMomentTensor tensor = chyqmom_moment_tensor();
    for (const std::vector<std::size_t>& order : {std::vector<std::size_t>{0, 1}, std::vector<std::size_t>{1, 0}})
    {
        const std::string text = cqmom_file_with_tensor(
            "qmom_family = chyqmom, chyqmom\nconditioning_order = " + std::to_string(order[0]) + ", " + std::to_string(order[1]) + "\n", tensor);
        const auto configured = qmomkit::config::parse_cqmom_prepared(text, "f.qmom");
        assert(configured.ok());
        const qmomkit::PhaseSpaceHierarchy& hierarchy = configured.value().hierarchy();
        assert(hierarchy.conditioning_order() == order);
        assert(hierarchy.families().coordinates.size() == 2);
        assert(hierarchy.families().coordinates[0].family == qmomkit::QmomFamily::chyqmom);
        assert(hierarchy.families().coordinates[1].family == qmomkit::QmomFamily::chyqmom);

        const qmomkit::CqmomCase built{qmomkit::extract_cqmom_moments(
            tensor,
            qmomkit::create_cqmom_moment_layout(hierarchy_with_families({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom}, order)))};
        const qmomkit::CqmomPreparedCase prepared{built};
        const qmomkit::CqmomResult from_file = qmomkit::compute_cqmom(configured.value());
        const qmomkit::CqmomResult in_code = qmomkit::compute_cqmom(prepared);
        assert(from_file.ok() && in_code.ok());
        assert(from_file.quadrature.weights() == in_code.quadrature.weights());
        assert(from_file.quadrature.abscissas() == in_code.quadrature.abscissas());
        assert(from_file.quadrature.terminal_paths() == in_code.quadrature.terminal_paths());
        const qmomkit::CqmomState state_from_file = configured.value().initial_state();
        const qmomkit::CqmomState state_in_code = prepared.initial_state();
        assert(state_from_file.moment_values() == state_in_code.moment_values());
        assert(state_from_file.quadrature().weights() == state_in_code.quadrature().weights());
        assert(state_from_file.quadrature().abscissas() == state_in_code.quadrature().abscissas());
        assert(qmomkit::config::parse_cqmom(text).value().moments.values == built.moments.values);
    }
}

void test_cqmom_file_declares_three_chyqmom_coordinates()
{
    // qmom_family = chyqmom, chyqmom, chyqmom declares three chyqmom
    // coordinates, as the family chyqmom of three coordinates does in code. In
    // every conditioning order, the case of the file and the case built in code
    // from the same moments agree bit for bit in their moments and their
    // quadrature.
    const qmomkit::RawMomentTensor tensor = tensor_of_points({5, 5, 5}, {0.625, 0.125, 0.125, 0.125},
                                                             {{-0.75, -1.75, -2.75}, {0.5, -1.0, -1.25}, {1.0, -0.25, -3.0}, {2.25, -3.0, -3.0}});
    qmomkit::HierarchyFamilies families;
    families.coordinates.assign(3, {qmomkit::QmomFamily::chyqmom});
    std::vector<std::size_t> order{0, 1, 2};
    do
    {
        std::ostringstream text;
        text.precision(17);
        text << "[phase_space]\nnode_counts = 2, 2, 2\nqmom_family = chyqmom, chyqmom, chyqmom\nconditioning_order = " << order[0] << ", " << order[1]
             << ", " << order[2] << "\n\n[moments]\nextents = 5, 5, 5\n";
        for (std::size_t flat = 0; flat < tensor.values.size(); ++flat)
        {
            const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, tensor.extents);
            text << "M[" << index[0] << "," << index[1] << "," << index[2] << "] = " << tensor.values[flat] << '\n';
        }
        const auto configured = qmomkit::config::parse_cqmom_prepared(text.str(), "f.qmom");
        assert(configured.ok());
        const qmomkit::PhaseSpaceHierarchy& hierarchy = configured.value().hierarchy();
        assert(hierarchy.conditioning_order() == order);
        assert(hierarchy.families().coordinates.size() == 3);
        for (const qmomkit::CoordinateFamily& coordinate : hierarchy.families().coordinates)
        {
            assert(coordinate.family == qmomkit::QmomFamily::chyqmom);
        }

        const qmomkit::CqmomCase built{
            qmomkit::extract_cqmom_moments(tensor, qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2, 2}, order, families)))};
        const qmomkit::CqmomResult from_file = qmomkit::compute_cqmom(configured.value());
        const qmomkit::CqmomResult in_code = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{built});
        assert(from_file.ok() && in_code.ok());
        assert(from_file.quadrature.weights() == in_code.quadrature.weights());
        assert(from_file.quadrature.abscissas() == in_code.quadrature.abscissas());
        assert(from_file.quadrature.terminal_paths() == in_code.quadrature.terminal_paths());
        assert(qmomkit::config::parse_cqmom(text.str()).value().moments.values == built.moments.values);
    } while (std::next_permutation(order.begin(), order.end()));
}

void test_cqmom_file_declares_chyqmom_coordinates_under_a_classical_coordinate()
{
    // A classical coordinate of node count 2 may come before two or three
    // chyqmom coordinates, as in code. For points in two clusters at the
    // values -1/2 and 1 of the classical coordinate, in every order of the
    // chyqmom coordinates, the case of the file and the case built in code
    // from the same moments agree bit for bit in their moments and their
    // quadrature.
    const std::vector<double> weights{0.3125, 0.0625, 0.0625, 0.0625, 0.03125, 0.125, 0.03125, 0.0625};
    const std::vector<std::vector<double>> points{{-0.5, -0.75, -1.75, -2.75}, {-0.5, 0.5, -1.0, -1.25}, {-0.5, 1.0, -0.25, -3.0},
                                                  {-0.5, 2.25, -3.0, -3.0},    {1.0, 0.75, -0.75, -2.5}, {1.0, -2.5, 1.5, -2.75},
                                                  {1.0, -1.5, 2.75, -3.0},     {1.0, 3.0, -2.0, -3.0}};
    for (const std::size_t chyqmom_count : {std::size_t{2}, std::size_t{3}})
    {
        const std::size_t dimensions = 1 + chyqmom_count;
        std::vector<std::size_t> extents(dimensions, 5);
        extents[0] = 4;
        std::vector<std::vector<double>> used_points;
        for (const std::vector<double>& point : points)
        {
            used_points.emplace_back(point.begin(), point.begin() + static_cast<std::ptrdiff_t>(dimensions));
        }
        const qmomkit::RawMomentTensor tensor = tensor_of_points(extents, weights, used_points);
        qmomkit::HierarchyFamilies families;
        families.coordinates.assign(dimensions, {qmomkit::QmomFamily::chyqmom});
        families.coordinates[0].family = qmomkit::QmomFamily::classical;
        std::vector<std::size_t> order(dimensions);
        std::iota(order.begin(), order.end(), 0);
        do
        {
            std::ostringstream text;
            text.precision(17);
            text << "[phase_space]\nnode_counts = 2" << (chyqmom_count == 2 ? ", 2, 2" : ", 2, 2, 2") << "\nqmom_family = classical, chyqmom, chyqmom"
                 << (chyqmom_count == 2 ? "" : ", chyqmom") << "\nconditioning_order = ";
            for (std::size_t level = 0; level < dimensions; ++level)
            {
                text << (level == 0 ? "" : ", ") << order[level];
            }
            text << "\n\n[moments]\nextents = 4" << (chyqmom_count == 2 ? ", 5, 5" : ", 5, 5, 5") << '\n';
            for (std::size_t flat = 0; flat < tensor.values.size(); ++flat)
            {
                const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, tensor.extents);
                text << "M[";
                for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
                {
                    text << (dimension == 0 ? "" : ",") << index[dimension];
                }
                text << "] = " << tensor.values[flat] << '\n';
            }
            const auto configured = qmomkit::config::parse_cqmom_prepared(text.str(), "f.qmom");
            assert(configured.ok());
            const qmomkit::PhaseSpaceHierarchy& hierarchy = configured.value().hierarchy();
            assert(hierarchy.conditioning_order() == order);
            assert(hierarchy.families().coordinates.size() == dimensions);
            for (std::size_t dimension = 0; dimension < dimensions; ++dimension)
            {
                assert(hierarchy.families().coordinates[dimension].family == families.coordinates[dimension].family);
            }

            const std::vector<std::size_t> node_counts(dimensions, 2);
            const qmomkit::CqmomCase built{qmomkit::extract_cqmom_moments(
                tensor, qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy(node_counts, order, families)))};
            const qmomkit::CqmomResult from_file = qmomkit::compute_cqmom(configured.value());
            const qmomkit::CqmomResult in_code = qmomkit::compute_cqmom(qmomkit::CqmomPreparedCase{built});
            assert(from_file.ok() && in_code.ok());
            assert(from_file.quadrature.weights() == in_code.quadrature.weights());
            assert(from_file.quadrature.abscissas() == in_code.quadrature.abscissas());
            assert(from_file.quadrature.terminal_paths() == in_code.quadrature.terminal_paths());
            assert(qmomkit::config::parse_cqmom(text.str()).value().moments.values == built.moments.values);
        } while (std::next_permutation(order.begin() + 1, order.end()));
    }
}

void test_cqmom_file_checks_the_chyqmom_rules_only_for_a_valid_conditioning_order()
{
    // The rules of the chyqmom coordinates refer to the conditioning order, so
    // a file whose conditioning order repeats an index or names one beyond the
    // coordinates reports only that error, at its line. The error of a file is
    // the first one found, and that of the conditioning order is always found
    // first, so the case shows what a user sees rather than that the rules are
    // not checked: they would index the families with the invalid order.
    const std::string moments = "\n[moments]\nextents = 1, 1, 1\nM[0,0,0] = 1.0\n";
    for (const std::string& conditioning_order : {std::string("0, 0, 1"), std::string("0, 1, 7")})
    {
        const std::string text =
            "[phase_space]\nnode_counts = 2, 2, 2\nqmom_family = chyqmom, chyqmom, classical\nconditioning_order = " + conditioning_order + "\n" +
            moments;
        const std::string message = "f.qmom:4: conditioning_order must be a permutation of the phase-space dimensions.";
        assert(qmomkit::config::parse_cqmom(text, "f.qmom").error() == message);
        assert(qmomkit::config::parse_cqmom_prepared(text, "f.qmom").error() == message);
    }
}

void test_cqmom_initial_condition_reads_the_moments_of_chyqmom_coordinates()
{
    // An independent product initializes the ten moments of two chyqmom
    // coordinates. M_{0,4} is number_density (mu^4 + 6 mu^2 sigma^2 +
    // 3 sigma^4) of the normal distribution of v, and M_{1,1} is
    // number_density times the means of u and v.
    const std::string text = R"(
[phase_space]
node_counts = 2, 2
qmom_family = chyqmom, chyqmom

[initial]
type = independent_product
number_density = 2.5

[initial.dimension.0]
family = normal
mean = 0.5
standard_deviation = 0.75

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)";
    const auto configured = qmomkit::config::parse_cqmom(text);
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(text);
    assert(configured.ok() && initial.ok());
    const qmomkit::PhaseSpaceHierarchy hierarchy = hierarchy_with_families({qmomkit::QmomFamily::chyqmom, qmomkit::QmomFamily::chyqmom});
    const auto expected = qmomkit::config::initialize_cqmom_moments(initial.value(), hierarchy);
    assert(expected.ok());
    assert(configured.value().moments.layout.required_indices == qmomkit::create_cqmom_moment_layout(hierarchy).required_indices);
    assert(configured.value().moments.values == expected.value().values);
    assert(std::abs(configured.value().moments.moment({0, 4}) - 2.5 * 9.73046875) <= 1.0e-13 * 2.5 * 9.73046875);
    assert(std::abs(configured.value().moments.moment({1, 1}) + 0.625) <= 1.0e-15);
    assert(qmomkit::compute_cqmom(configured.value()).ok());
}

void test_cqmom_file_reports_the_rules_of_chyqmom_coordinates()
{
    // A file reports chyqmom coordinates that break the rules of CHyQMOM at the
    // line of qmom_family, bounds on a chyqmom coordinate at the line of
    // support_lower and fixed node counts with chyqmom coordinates at the line
    // of [qmom] adaptive, each with the message of a case built in code. An
    // error in the settings ends the parse before the moments are read.
    const std::string moments = "\n[moments]\nextents = 1, 1\nM[0,0] = 1.0\n";
    const std::vector<std::pair<std::string, std::string>> cases{
        {"node_counts = 2, 2\nqmom_family = classical, chyqmom\n", "f.qmom:3: A CQMOM hierarchy must have two or three chyqmom coordinates or none."},
        {"node_counts = 2, 2, 2, 2\nqmom_family = chyqmom, chyqmom, chyqmom, chyqmom\n",
         "f.qmom:3: A CQMOM hierarchy must have two or three chyqmom coordinates or none."},
        {"node_counts = 2, 2, 2\nqmom_family = classical, chyqmom, chyqmom\nconditioning_order = 1, 2, 0\n",
         "f.qmom:3: The chyqmom coordinates must be the last coordinates in conditioning order."},
        {"node_counts = 2, 2, 2\nqmom_family = hyperbolic, chyqmom, chyqmom\n",
         "f.qmom:3: The coordinates before the chyqmom coordinates must be classical."},
        {"node_counts = 2, 2, 2\nqmom_family = generalized, chyqmom, chyqmom\ngeneralized_node_counts = 6, none, none\n",
         "f.qmom:3: The coordinates before the chyqmom coordinates must be classical."},
        {"node_counts = 2, 3\nqmom_family = chyqmom, chyqmom\n", "f.qmom:3: The node count of a chyqmom coordinate must be 2."},
        {"node_counts = 2, 2\nqmom_family = chyqmom, chyqmom\nsupport_lower = none, -5\nsupport_upper = none, 5\n",
         "f.qmom:4: The chyqmom family takes no abscissa bounds."},
        {"node_counts = 2, 2\nqmom_family = chyqmom, chyqmom\n\n[qmom]\nadaptive = false\n",
         "f.qmom:6: The chyqmom family requires adaptive node counts."},
    };
    for (const auto& [phase_space, message] : cases)
    {
        const std::string text = "[phase_space]\n" + phase_space + moments;
        assert(qmomkit::config::parse_cqmom(text, "f.qmom").error() == message);
        assert(qmomkit::config::parse_cqmom_prepared(text, "f.qmom").error() == message);
    }
}

// The [phase_space] lines of a classical first and a generalized second
// coordinate with N_G = 6, followed by the given lines.
std::string generalized_last_lines(const std::string& more_lines)
{
    return "qmom_family = classical, generalized\ngeneralized_node_counts = none, 6\n" + more_lines;
}

void test_cqmom_generalized_keys_set_the_generalized_options()
{
    // A generalized coordinate takes N_G, its continuation and, with the
    // normal continuation, nu from lists with one entry per coordinate, with
    // none where the coordinate does not read the key. The continuation is
    // normal and nu is 1 without their keys.
    struct Case
    {
        std::string lines;
        qmomkit::GeneralizedContinuation continuation;
        double nu;
    };
    const std::vector<Case> cases{
        {generalized_last_lines(""), qmomkit::GeneralizedContinuation::normal, 1.0},
        {generalized_last_lines("generalized_continuation = none, normal\ngeneralized_nu = none, 2.5\n"), qmomkit::GeneralizedContinuation::normal,
         2.5},
        {generalized_last_lines("generalized_continuation = none, gamma\n"), qmomkit::GeneralizedContinuation::gamma, 1.0},
        {generalized_last_lines("generalized_continuation = none, lognormal\n"), qmomkit::GeneralizedContinuation::lognormal, 1.0},
    };
    for (const Case& c : cases)
    {
        const auto configured = qmomkit::config::parse_cqmom(cqmom_file_with_tensor(c.lines, hyperbolic_last_tensor()), "f.qmom");
        assert(configured.ok());
        const qmomkit::PhaseSpaceHierarchy& hierarchy = configured.value().moments.layout.hierarchy;
        assert(hierarchy.families().coordinates.size() == 2);
        assert(hierarchy.families().coordinates[1].family == qmomkit::QmomFamily::generalized);
        const qmomkit::GeneralizedOptions& options = hierarchy.families().coordinates[1].generalized_options;
        assert(options.node_count == 6 && options.continuation == c.continuation && options.nu == c.nu);
        assert(hierarchy.maximum_node_counts() == std::vector<std::size_t>({2, 6}));
    }
}

void test_cqmom_file_with_a_generalized_coordinate_matches_the_case_built_in_code()
{
    // The case of a file and the case built in code from the same moments
    // agree bit for bit in their quadrature and their initial state, with the
    // normal continuation and nu = 2, with the beta continuation on the bounds
    // [-3, 3], and with the generalized coordinate first in conditioning order,
    // where its eight distinct values give a continued GQMOM quadrature whose
    // children come from the GCQMOM solve.
    struct Case
    {
        std::string lines;
        qmomkit::GeneralizedOptions options;
        std::optional<qmomkit::AbscissaBounds> bounds;
        std::vector<std::size_t> conditioning_order;
    };
    const std::vector<Case> cases{
        {generalized_last_lines("generalized_nu = none, 2\n"), {6, qmomkit::GeneralizedContinuation::normal, 2.0}, std::nullopt, {0, 1}},
        {generalized_last_lines("generalized_continuation = none, beta\nsupport_lower = none, -3\nsupport_upper = none, 3\n"),
         {6, qmomkit::GeneralizedContinuation::beta, 1.0},
         qmomkit::AbscissaBounds{-3.0, 3.0},
         {0, 1}},
        {generalized_last_lines("conditioning_order = 1, 0\n"), {6, qmomkit::GeneralizedContinuation::normal, 1.0}, std::nullopt, {1, 0}},
    };
    const qmomkit::RawMomentTensor tensor = hyperbolic_last_tensor();
    for (const Case& c : cases)
    {
        const auto configured = qmomkit::config::parse_cqmom_prepared(cqmom_file_with_tensor(c.lines, tensor), "f.qmom");
        assert(configured.ok());
        qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
        families.coordinates[1] = {qmomkit::QmomFamily::generalized, c.options};
        const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, c.conditioning_order, families);
        qmomkit::CqmomCase built{qmomkit::extract_cqmom_moments(tensor, qmomkit::create_cqmom_moment_layout(hierarchy))};
        if (c.bounds.has_value())
        {
            built.abscissa_bounds = {std::nullopt, c.bounds};
        }
        const qmomkit::CqmomPreparedCase prepared{built};

        const qmomkit::CqmomResult from_file = qmomkit::compute_cqmom(configured.value());
        const qmomkit::CqmomResult in_code = qmomkit::compute_cqmom(prepared);
        assert(from_file.ok() && in_code.ok());
        assert(from_file.quadrature.total_nodes() == 12);
        assert(from_file.quadrature.weights() == in_code.quadrature.weights());
        assert(from_file.quadrature.abscissas() == in_code.quadrature.abscissas());
        assert(from_file.quadrature.terminal_paths() == in_code.quadrature.terminal_paths());
        assert(configured.value().initial_state().moment_values() == prepared.initial_state().moment_values());
    }
}

void test_cqmom_generalized_keys_take_none_exactly_where_a_coordinate_does_not_read_them()
{
    // Each generalized key holds one entry per coordinate: a value where the
    // coordinate reads the key, and none elsewhere. A trailing comma adds an
    // empty entry. Without a generalized coordinate, the keys have no effect
    // and are refused.
    const std::string node_counts = "phase_space.generalized_node_counts must hold a positive integer for each generalized coordinate and none for "
                                    "every other coordinate.";
    const std::string continuation = "phase_space.generalized_continuation must hold normal, gamma, lognormal or beta for each generalized "
                                     "coordinate and none for every other coordinate.";
    const std::string nu =
        "phase_space.generalized_nu must hold a number for each generalized coordinate with the normal continuation and none for every other "
        "coordinate.";
    const std::string family = "qmom_family = classical, generalized\n";
    const std::vector<std::pair<std::string, std::string>> cases{
        {family + "generalized_node_counts = 6, 6\n", "f.qmom:4: " + node_counts},
        {family + "generalized_node_counts = none, none\n", "f.qmom:4: " + node_counts},
        {family + "generalized_node_counts = none, 0\n", "f.qmom:4: " + node_counts},
        {family + "generalized_node_counts = 6\n", "f.qmom:4: phase_space.generalized_node_counts must contain one entry per phase-space dimension."},
        {generalized_last_lines("generalized_continuation = gamma, gamma\n"), "f.qmom:5: " + continuation},
        {generalized_last_lines("generalized_continuation = none, weibull\n"), "f.qmom:5: " + continuation},
        {generalized_last_lines("generalized_continuation = none, gamma,\n"),
         "f.qmom:5: phase_space.generalized_continuation must contain one entry per phase-space dimension."},
        {generalized_last_lines("generalized_nu = 2, 2\n"), "f.qmom:5: " + nu},
        {generalized_last_lines("generalized_continuation = none, gamma\ngeneralized_nu = none, 2\n"), "f.qmom:6: " + nu},
        {"qmom_family = classical, hyperbolic\ngeneralized_node_counts = none, 6\n",
         "f.qmom:4: Key 'phase_space.generalized_node_counts' has no effect without a generalized coordinate."},
        {"generalized_continuation = none, normal\n",
         "f.qmom:3: Key 'phase_space.generalized_continuation' has no effect without a generalized coordinate."},
        {"generalized_nu = none, 1\n", "f.qmom:3: Key 'phase_space.generalized_nu' has no effect without a generalized coordinate."},
    };
    for (const auto& [lines, message] : cases)
    {
        assert(qmomkit::config::parse_cqmom(cqmom_file_with_tensor(lines, hyperbolic_last_tensor()), "f.qmom").error() == message);
    }
}

void test_cqmom_generalized_node_counts_are_required()
{
    // N_G has no default.
    assert(
        qmomkit::config::parse_cqmom(cqmom_file_with_tensor("qmom_family = classical, generalized\n", hyperbolic_last_tensor()), "f.qmom").error() ==
        "f.qmom: Missing required key 'phase_space.generalized_node_counts'.");
}

void test_cqmom_normal_generalized_coordinate_takes_no_abscissa_bounds_from_a_file()
{
    // Bounds on a generalized coordinate with the normal continuation are
    // refused at the line of support_lower, as in a QMOM file.
    const auto bounded = qmomkit::config::parse_cqmom(
        cqmom_file_with_tensor(generalized_last_lines("support_lower = none, -5\nsupport_upper = none, 5\n"), hyperbolic_last_tensor()), "f.qmom");
    assert(bounded.error() == "f.qmom:5: The normal continuation of the generalized QMOM family takes no abscissa bounds.");
}

void test_cqmom_initial_condition_parser_accepts_the_qmom_family_key()
{
    // The initial condition needs no family, so its parser accepts the key and
    // leaves its value to the case parsers, as it does for conditioning_order.
    const std::string rest = "\n[initial]\ntype = independent_product\nnumber_density = 1.0\n\n[initial.dimension.0]\nfamily = normal\nmean = 0.0\n"
                             "standard_deviation = 1.0\n\n[initial.dimension.1]\nfamily = normal\nmean = 0.0\nstandard_deviation = 1.0\n";
    for (const std::string line : {"qmom_family = classical, hyperbolic\n", "qmom_family = hyperbolical\n"})
    {
        assert(qmomkit::config::parse_cqmom_initial_condition("[phase_space]\nnode_counts = 2, 2\n" + line + rest).ok());
    }
}

void test_qmom_distribution_initialization_matches_direct_api()
{
    const std::string omitted_order_text = R"(
[phase_space]
names = size
node_counts = 3

[initial]
type = distribution
family = lognormal
number_density = 2.5
mu_log = -0.2
sigma_log = 0.4
)";
    const std::string explicit_order_text = R"(
[phase_space]
names = size
node_counts = 3

[initial]
type = distribution
family = lognormal
number_density = 2.5
maximum_order = 5
mu_log = -0.2
sigma_log = 0.4
)";
    const auto omitted_order = qmomkit::config::parse_qmom(omitted_order_text);
    const auto explicit_order = qmomkit::config::parse_qmom(explicit_order_text);
    assert(omitted_order.ok());
    assert(explicit_order.ok());

    const qmomkit::RawMomentResult direct = qmomkit::compute_raw_moments(qmomkit::LogNormalDistribution{-0.2, 0.4}, 5, 2.5);
    assert(direct.ok());
    assert(omitted_order.value().node_count == 3);
    assert(omitted_order.value().node_count == explicit_order.value().node_count);
    assert(omitted_order.value().moments.size() == 6);
    assert(omitted_order.value().moments.size() == explicit_order.value().moments.size());
    assert_near(omitted_order.value().moments[0], 2.5);
    assert_moments_near(omitted_order.value().moments, explicit_order.value().moments);
    assert_moments_near(omitted_order.value().moments, direct.moments);

    const auto initial = qmomkit::config::parse_qmom_initial_condition(R"(
[phase_space]
node_counts = 2

[initial]
type = distribution
family = gamma
number_density = 4.0
maximum_order = 3
shape = 2.0
scale = 3.0
)");
    assert(initial.ok());
    const auto moments = qmomkit::config::initialize_qmom_moments(initial.value());
    assert(moments.ok());
    const qmomkit::RawMomentResult expected = qmomkit::compute_raw_moments(qmomkit::GammaDistribution{2.0, 3.0}, 3, 4.0);
    assert(expected.ok());
    assert_moments_near(moments.value(), expected.moments);

    const auto qmom_case_result = qmomkit::config::create_qmom_case(initial.value(), 2);
    assert(qmom_case_result.ok());
    assert(qmom_case_result.value().family == qmomkit::QmomFamily::classical);
    assert(qmom_case_result.value().moments.size() == 4);
    assert_near(qmom_case_result.value().moments[0], 4.0);
}

// Every family name the parser accepts, including the documented aliases, must
// give exactly the moments of that family built directly in C++. Both sides call
// compute_raw_moments with the same arguments, so any difference means the
// parser chose the wrong family or put a parameter in the wrong place. The
// parameters make each of those mistakes visible by order 3: swapping the two
// parameters of a family changes the moments (gamma only from m_2 on) or, for
// the log-normal, makes them invalid, and chi and chi-squared share
// degrees_of_freedom = 4 but differ from m_1 on.
void test_all_supported_distribution_families_parse()
{
    struct FamilyCase
    {
        std::string fields;
        qmomkit::DistributionSpecification distribution;
    };
    const std::vector<FamilyCase> cases{
        {"family=normal\nmean=1\nstandard_deviation=2\n", qmomkit::NormalDistribution{1.0, 2.0}},
        {"family=lognormal\nmu_log=-0.25\nsigma_log=0.5\n", qmomkit::LogNormalDistribution{-0.25, 0.5}},
        {"family=log-normal\nmu_log=-0.25\nsigma_log=0.5\n", qmomkit::LogNormalDistribution{-0.25, 0.5}},
        {"family=log_normal\nmu_log=-0.25\nsigma_log=0.5\n", qmomkit::LogNormalDistribution{-0.25, 0.5}},
        {"family=beta\nalpha=2\nbeta=5\n", qmomkit::BetaDistribution{2.0, 5.0}},
        {"family=gamma\nshape=2\nscale=3\n", qmomkit::GammaDistribution{2.0, 3.0}},
        {"family=chi\ndegrees_of_freedom=4\n", qmomkit::ChiDistribution{4.0}},
        {"family=chi-squared\ndegrees_of_freedom=4\n", qmomkit::ChiSquaredDistribution{4.0}},
        {"family=chi_squared\ndegrees_of_freedom=4\n", qmomkit::ChiSquaredDistribution{4.0}},
        {"family=chisquared\ndegrees_of_freedom=4\n", qmomkit::ChiSquaredDistribution{4.0}},
        {"family=weibull\nshape=2\nscale=3\n", qmomkit::WeibullDistribution{2.0, 3.0}},
    };

    for (const FamilyCase& family_case : cases)
    {
        const auto configured = qmomkit::config::parse_qmom(
            "[phase_space]\nnode_counts=2\n[initial]\ntype=distribution\nnumber_density=2\nmaximum_order=3\n" + family_case.fields);
        assert(configured.ok());
        const qmomkit::RawMomentResult expected = qmomkit::compute_raw_moments(family_case.distribution, 3, 2.0);
        assert(expected.ok());
        assert(configured.value().moments.values() == expected.moments.values());
    }
}

void test_qmom_mixture_initialization_matches_direct_api()
{
    const auto configured = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 4

[initial]
type = mixture
maximum_order = 7

[initial.mixture.component.0]
family = gamma
number_density = 1.5
shape = 2.0
scale = 0.4

[initial.mixture.component.1]
family = lognormal
number_density = 0.8
mu_log = -0.2
sigma_log = 0.5
)");
    assert(configured.ok());

    const qmomkit::DistributionMixture direct{{{qmomkit::GammaDistribution{2.0, 0.4}, 1.5}, {qmomkit::LogNormalDistribution{-0.2, 0.5}, 0.8}}};
    const qmomkit::RawMomentResult expected = qmomkit::compute_raw_moments(direct, 7);
    assert(expected.ok());
    assert(configured.value().node_count == 4);
    assert(configured.value().moments.size() == 8);
    assert_near(configured.value().moments[0], 2.3);
    assert_moments_near(configured.value().moments, expected.moments);
}

void test_mixture_zero_density_component_is_skipped()
{
    const auto configured = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[initial]
type = mixture
maximum_order = 3

[initial.mixture.component.0]
family = normal
number_density = 0.0
mean = 0.0
standard_deviation = 0.0

[initial.mixture.component.1]
family = gamma
number_density = 3.0
shape = 1.0
scale = 2.0
)");
    assert(configured.ok());
    assert_near(configured.value().moments[0], 3.0);
    assert_near(configured.value().moments[1], 6.0);
    assert_near(configured.value().moments[2], 24.0);
    assert_near(configured.value().moments[3], 144.0);
}

// A mixture takes each distribution and number density from its components,
// so the same keys at the mixture's own level would have no effect. They are
// reported for a QMOM mixture and for a CQMOM mixture marginal.
void test_mixture_level_distribution_keys_are_reported()
{
    const std::string components = R"(
[initial.mixture.component.0]
family = gamma
number_density = 1.5
shape = 2.0
scale = 0.4
)";
    for (const std::string& key : {std::string("number_density = 10.0"), std::string("mean = 3.0")})
    {
        const std::string text = "[phase_space]\nnode_counts = 1\n[initial]\ntype = mixture\n" + key + "\n" + components;
        const std::string message = "Key 'initial." + key.substr(0, key.find(' ')) + "' has no effect with 'type = mixture'";
        assert(has_message_fragment(qmomkit::config::parse_qmom(text), message));
        assert(has_message_fragment(qmomkit::config::parse_qmom_initial_condition(text), message));
    }
    assert(qmomkit::config::parse_qmom("[phase_space]\nnode_counts = 1\n[initial]\ntype = mixture\n" + components).ok());

    const std::string cqmom_text = R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 2.75

[initial.dimension.0]
family = normal
mean = -0.4
standard_deviation = 0.7

[initial.dimension.1]
type = mixture

[initial.dimension.1.mixture.component.0]
family = lognormal
number_density = 1.5
mu_log = -0.3
sigma_log = 0.25
)";
    assert(qmomkit::config::parse_cqmom_initial_condition(cqmom_text).ok());
    std::string with_family = cqmom_text;
    with_family.insert(with_family.find("type = mixture\n") + std::string("type = mixture\n").size(), "family = normal\n");
    assert(has_message_fragment(qmomkit::config::parse_cqmom_initial_condition(with_family),
                                "Key 'initial.dimension.1.family' has no effect with 'type = mixture'"));
}

// A distribution family reads only its own parameters, so a parameter of
// another family would have no effect. It is reported for every family, for a
// single distribution, a mixture component and a CQMOM marginal.
void test_distribution_parameters_of_another_family_are_reported()
{
    struct FamilyCase
    {
        std::string family;
        std::string parameters;
        std::string other_family_parameter;
    };
    const std::vector<FamilyCase> cases{
        {"normal", "mean = 0.5\nstandard_deviation = 0.2\n", "shape"},
        {"lognormal", "mu_log = -0.2\nsigma_log = 0.4\n", "mean"},
        {"beta", "alpha = 2.0\nbeta = 3.0\n", "scale"},
        {"gamma", "shape = 2.0\nscale = 0.4\n", "alpha"},
        {"chi", "degrees_of_freedom = 3.0\n", "scale"},
        {"chi-squared", "degrees_of_freedom = 3.0\n", "mean"},
        {"weibull", "shape = 2.0\nscale = 0.4\n", "beta"},
    };
    for (const FamilyCase& family_case : cases)
    {
        const std::string text =
            "[phase_space]\nnode_counts = 1\n[initial]\ntype = distribution\nfamily = " + family_case.family + "\n" + family_case.parameters;
        assert(qmomkit::config::parse_qmom(text).ok());
        const std::string with_other = text + family_case.other_family_parameter + " = 1.0\n";
        const std::string message =
            "Key 'initial." + family_case.other_family_parameter + "' has no effect with 'family = " + family_case.family + "'";
        assert(has_message_fragment(qmomkit::config::parse_qmom(with_other), message));
        assert(has_message_fragment(qmomkit::config::parse_qmom_initial_condition(with_other), message));
    }

    assert(has_message_fragment(qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[initial]
type = mixture

[initial.mixture.component.0]
family = gamma
number_density = 1.5
shape = 2.0
scale = 0.4
mean = 1.0
)"),
                                "Key 'initial.mixture.component.0.mean' has no effect with 'family = gamma'"));

    assert(has_message_fragment(qmomkit::config::parse_cqmom_initial_condition(R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 2.75

[initial.dimension.0]
family = normal
mean = -0.4
standard_deviation = 0.7

[initial.dimension.1]
family = lognormal
mu_log = -0.3
sigma_log = 0.25
standard_deviation = 0.1
)"),
                                "Key 'initial.dimension.1.standard_deviation' has no effect with 'family = lognormal'"));
}

// cqmom.moment_storage selected between two moment representations. Only one
// remains, so the key is no longer recognized and is rejected like any other
// unknown key, through every CQMOM loader.
void test_cqmom_rejects_the_removed_moment_storage_key()
{
    const std::string with_removed_key = std::string(cqmom_text) + "\n[cqmom]\nmoment_storage = lean\n";

    const auto configured = qmomkit::config::parse_cqmom_prepared(with_removed_key, "cqmom-test");
    assert(!configured.ok());
    assert(has_message_fragment(configured, "Unknown key 'cqmom.moment_storage'."));

    const auto cqmom_case_result = qmomkit::config::parse_cqmom(with_removed_key, "cqmom-test");
    assert(!cqmom_case_result.ok());
    assert(has_message_fragment(cqmom_case_result, "Unknown key 'cqmom.moment_storage'."));

    // The same configuration without the key still loads through both loaders.
    assert(qmomkit::config::parse_cqmom_prepared(cqmom_text, "cqmom-test").ok());
    assert(qmomkit::config::parse_cqmom(cqmom_text, "cqmom-test").ok());
}

void test_valid_cqmom_matches_programmatic_case()
{
    const auto configured = qmomkit::config::parse_cqmom(cqmom_text, "cqmom-test");
    assert(configured.ok());
    const qmomkit::PhaseSpaceHierarchy hierarchy({1, 1}, {1, 0});
    const qmomkit::CqmomCase direct_cqmom_case{
        qmomkit::extract_cqmom_moments({{2, 2}, {1.0, 1.5, 0.5, 0.75}}, qmomkit::create_cqmom_moment_layout(hierarchy)), {}, {true}};
    assert(configured.value().moments.layout.hierarchy.node_counts() == direct_cqmom_case.moments.layout.hierarchy.node_counts());
    assert(configured.value().moments.layout.hierarchy.conditioning_order() == direct_cqmom_case.moments.layout.hierarchy.conditioning_order());
    assert(configured.value().moments.values.size() == direct_cqmom_case.moments.values.size());
    for (std::size_t index = 0; index < direct_cqmom_case.moments.values.size(); ++index)
    {
        assert_near(configured.value().moments.values[index], direct_cqmom_case.moments.values[index]);
    }
    assert(configured.value().qmom_options.adaptive);

    const auto configured_result = qmomkit::compute_cqmom(configured.value());
    const auto direct_result = qmomkit::compute_cqmom(direct_cqmom_case);
    assert(configured_result.ok());
    assert(direct_result.ok());
    assert(configured_result.quadrature.weights() == direct_result.quadrature.weights());
    for (std::size_t dimension = 0; dimension < 2; ++dimension)
    {
        assert_near(configured_result.quadrature.abscissas()[dimension][0], direct_result.quadrature.abscissas()[dimension][0]);
    }
}

void test_cqmom_independent_product_initialization_matches_direct_api()
{
    const auto configured = qmomkit::config::parse_cqmom(R"(
[phase_space]
names = size, velocity
node_counts = 2, 2
conditioning_order = 1, 0

[qmom]
adaptive = true

[initial]
type = independent_product
number_density = 2.5
maximum_orders = 3, 3

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)");
    assert(configured.ok());

    const qmomkit::IndependentProductDistribution direct{{qmomkit::GammaDistribution{3.0, 0.2}, qmomkit::NormalDistribution{-0.5, 1.25}}, 2.5};
    const qmomkit::TensorMomentResult expected = qmomkit::compute_raw_moments(direct, {3, 3});
    assert(expected.ok());
    assert(configured.value().moments.layout.hierarchy.node_counts() == std::vector<std::size_t>({2, 2}));
    assert(configured.value().moments.layout.hierarchy.conditioning_order() == std::vector<std::size_t>({1, 0}));
    assert(configured.value().qmom_options.adaptive);
    assert_cqmom_moments_near_tensor(configured.value().moments, expected.moments);
    assert_near(configured.value().moments.moment({0, 0}), 2.5);

    const auto initial = qmomkit::config::parse_cqmom_initial_condition(R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 4.0
maximum_orders = 1, 1

[initial.dimension.0]
family = beta
alpha = 2.0
beta = 5.0

[initial.dimension.1]
family = lognormal
mu_log = 0.1
sigma_log = 0.2
)");
    assert(initial.ok());
    const auto tensor = qmomkit::config::initialize_cqmom_moment_tensor(initial.value());
    const qmomkit::TensorMomentResult expected_tensor = qmomkit::compute_raw_moments(
        qmomkit::IndependentProductDistribution{{qmomkit::BetaDistribution{2.0, 5.0}, qmomkit::LogNormalDistribution{0.1, 0.2}}, 4.0}, {1, 1});
    assert(expected_tensor.ok());
    assert(tensor.ok());
    assert_tensor_near(tensor.value(), expected_tensor.moments);

    const auto cqmom_case_result = qmomkit::config::create_cqmom_case(initial.value(), qmomkit::PhaseSpaceHierarchy({1, 1}));
    assert(cqmom_case_result.ok());
    assert_cqmom_moments_near_tensor(cqmom_case_result.value().moments, expected_tensor.moments);
}

void test_cqmom_independent_product_mixture_marginal_initialization()
{
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 2.75
maximum_orders = 1, 2

[initial.dimension.0]
family = normal
mean = -0.4
standard_deviation = 0.7

[initial.dimension.1]
type = mixture

[initial.dimension.1.mixture.component.0]
family = lognormal
number_density = 1.5
mu_log = -0.3
sigma_log = 0.25

[initial.dimension.1.mixture.component.1]
family = lognormal
number_density = 3.25
mu_log = 0.4
sigma_log = 0.45
)");
    assert(initial.ok());

    const auto* independent_product = std::get_if<qmomkit::config::IndependentProductInitialization>(&initial.value());
    assert(independent_product != nullptr);
    assert(independent_product->distribution.number_density == 2.75);
    assert(independent_product->distribution.marginals.size() == 2);
    const auto* normal = std::get_if<qmomkit::DistributionSpecification>(&independent_product->distribution.marginals[0]);
    const auto* mixture = std::get_if<qmomkit::DistributionMixture>(&independent_product->distribution.marginals[1]);
    assert(normal != nullptr);
    assert(mixture != nullptr);
    assert(std::get<qmomkit::NormalDistribution>(*normal).mean == -0.4);
    assert(std::get<qmomkit::NormalDistribution>(*normal).standard_deviation == 0.7);
    assert(mixture->components.size() == 2);
    assert(mixture->components[0].number_density == 1.5);
    assert(mixture->components[1].number_density == 3.25);
    assert(std::get<qmomkit::LogNormalDistribution>(mixture->components[0].distribution).normal_mean == -0.3);
    assert(std::get<qmomkit::LogNormalDistribution>(mixture->components[1].distribution).normal_standard_deviation == 0.45);

    // The reference is built from the configured values, not from the parsed
    // mixture, so a parameter read into the wrong field shows in the moments.
    const qmomkit::DistributionMixture expected_mixture{{qmomkit::DistributionComponent{qmomkit::LogNormalDistribution{-0.3, 0.25}, 1.5},
                                                         qmomkit::DistributionComponent{qmomkit::LogNormalDistribution{0.4, 0.45}, 3.25}}};
    const qmomkit::IndependentProductDistribution direct{
        {qmomkit::DistributionSpecification{qmomkit::NormalDistribution{-0.4, 0.7}}, expected_mixture}, 2.75};
    const qmomkit::TensorMomentResult expected = qmomkit::compute_raw_moments(direct, {1, 2});
    const auto initialized = qmomkit::config::initialize_cqmom_moment_tensor(initial.value());
    assert(expected.ok());
    assert(initialized.ok());
    assert_tensor_near(initialized.value(), expected.moments);
}

void test_cqmom_initialization_matches_example_flow()
{
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(R"(
[phase_space]
node_counts = 2, 2
conditioning_order = 0, 1

[initial]
type = independent_product
number_density = 2.5
maximum_orders = 3, 3

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)");
    assert(initial.ok());

    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1});
    const auto configured = qmomkit::config::initialize_cqmom_moments(initial.value(), hierarchy);
    assert(configured.ok());

    const qmomkit::IndependentProductDistribution distribution{{qmomkit::GammaDistribution{3.0, 0.2}, qmomkit::NormalDistribution{-0.5, 1.25}}, 2.5};
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    const qmomkit::RawMomentRequest moment_request{layout.required_indices.to_multi_indices()};
    const qmomkit::SelectedRawMomentResult selected = qmomkit::compute_raw_moments(distribution, moment_request);
    assert(selected.ok());
    const qmomkit::CqmomMomentData expected = qmomkit::create_cqmom_moment_data(layout, selected);

    assert_cqmom_moments_near(configured.value(), expected);
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(qmomkit::CqmomCase{configured.value()});
    assert(result.ok());
}

void test_cqmom_initialization_omits_maximum_orders()
{
    const std::string text = R"(
[phase_space]
names = size, velocity
node_counts = 2, 2
conditioning_order = 0, 1

[initial]
type = independent_product
number_density = 2.5

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)";

    const auto initial = qmomkit::config::parse_cqmom_initial_condition(text);
    assert(initial.ok());
    const auto* independent_product = std::get_if<qmomkit::config::IndependentProductInitialization>(&initial.value());
    assert(independent_product != nullptr);
    assert(!independent_product->maximum_orders.has_value());

    const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1});
    const auto initialized = qmomkit::config::initialize_cqmom_moments(initial.value(), hierarchy);
    assert(initialized.ok());
    assert(initialized.value().layout.hierarchy.node_counts() == std::vector<std::size_t>({2, 2}));
    assert_near(initialized.value().moment({0, 0}), 2.5);

    const auto cqmom_case_result = qmomkit::config::parse_cqmom(text);
    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(text);
    assert(cqmom_case_result.ok());
    assert(cqmom_prepared_case_result.ok());
    const qmomkit::CqmomResult cqmom_case_compute = qmomkit::compute_cqmom(cqmom_case_result.value());
    const qmomkit::CqmomResult cqmom_prepared_case_compute = qmomkit::compute_cqmom(cqmom_prepared_case_result.value());
    assert(cqmom_case_compute.ok());
    assert(cqmom_prepared_case_compute.ok());
    assert_cqmom_quadratures_near(cqmom_prepared_case_compute.quadrature, cqmom_case_compute.quadrature);
}

// The full tensor of raw moments has no extents of its own for an analytical
// distribution, so building it requires maximum_orders; the error says so.
void test_cqmom_moment_tensor_initialization_requires_maximum_orders()
{
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(R"(
[initial]
type = independent_product
number_density = 1.0

[initial.dimension.0]
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0
)",
                                                                        "initialization-test");
    assert(initial.ok());
    const auto moment_tensor = qmomkit::config::initialize_cqmom_moment_tensor(initial.value(), "initialization-test");
    assert(!moment_tensor.ok());
    assert(moment_tensor.error() == "initialization-test: initial.maximum_orders is required to initialize the full tensor of raw moments.");
}

// CQMOM moments and the full tensor of raw moments come from an explicit
// tensor or an independent product; both initializers reject a
// one-dimensional moment sequence with the same message naming both sources.
void test_cqmom_moment_initialization_rejects_one_dimensional_moments()
{
    const auto initial = qmomkit::config::parse_qmom_initial_condition("[moments]\nvalues = 1.0, 0.0, 1.0, 0.0\n", "initialization-test");
    assert(initial.ok());
    const std::string expected =
        "initialization-test: CQMOM initialization requires explicit tensor moments or an independent product specification.";
    const auto moments = qmomkit::config::initialize_cqmom_moments(initial.value(), qmomkit::PhaseSpaceHierarchy({2, 2}), "initialization-test");
    assert(!moments.ok());
    assert(moments.error() == expected);
    const auto moment_tensor = qmomkit::config::initialize_cqmom_moment_tensor(initial.value(), "initialization-test");
    assert(!moment_tensor.ok());
    assert(moment_tensor.error() == expected);
}

// Configured CQMOM loading builds the moment set implied by the hierarchy, so
// supplying initial.maximum_orders or omitting it must produce the same case.
// The orders used below are the hierarchy's own extents, used only to compute
// the analytical reference; the loader does not derive them.
void test_cqmom_initialization_ignores_maximum_orders()
{
    const std::string omitted_order_text = R"(
[phase_space]
node_counts = 1, 1
conditioning_order = 1, 0
support_lower = none, -2.0
support_upper = none, 2.0

[initial]
type = independent_product
number_density = 2.5

[initial.dimension.0]
family = beta
alpha = 2.0
beta = 5.0

[initial.dimension.1]
family = lognormal
mu_log = 0.1
sigma_log = 0.2
)";
    const std::string explicit_order_text = R"(
[phase_space]
node_counts = 1, 1
conditioning_order = 1, 0
support_lower = none, -2.0
support_upper = none, 2.0

[initial]
type = independent_product
number_density = 2.5
maximum_orders = 1, 1

[initial.dimension.0]
family = beta
alpha = 2.0
beta = 5.0

[initial.dimension.1]
family = lognormal
mu_log = 0.1
sigma_log = 0.2
)";

    const auto initial = qmomkit::config::parse_cqmom_initial_condition(omitted_order_text);
    assert(initial.ok());

    const qmomkit::PhaseSpaceHierarchy hierarchy({1, 1}, {1, 0});
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    const std::vector<std::size_t> hierarchy_orders{1, 1};
    assert(hierarchy_orders.size() == extents.size());
    for (std::size_t dimension = 0; dimension < extents.size(); ++dimension)
    {
        assert(hierarchy_orders[dimension] == extents[dimension] - 1);
    }

    const auto cqmom_case_result = qmomkit::config::create_cqmom_case(initial.value(), hierarchy);
    assert(cqmom_case_result.ok());

    const qmomkit::IndependentProductDistribution direct{{qmomkit::BetaDistribution{2.0, 5.0}, qmomkit::LogNormalDistribution{0.1, 0.2}}, 2.5};
    const qmomkit::TensorMomentResult expected = qmomkit::compute_raw_moments(direct, hierarchy_orders);
    assert(expected.ok());
    assert_cqmom_moments_near_tensor(cqmom_case_result.value().moments, expected.moments);

    const auto omitted_order = qmomkit::config::parse_cqmom(omitted_order_text);
    const auto explicit_order = qmomkit::config::parse_cqmom(explicit_order_text);
    assert(omitted_order.ok());
    assert(explicit_order.ok());
    assert(omitted_order.value().moments.layout.hierarchy.node_counts() == explicit_order.value().moments.layout.hierarchy.node_counts());
    assert(omitted_order.value().moments.layout.hierarchy.conditioning_order() ==
           explicit_order.value().moments.layout.hierarchy.conditioning_order());
    assert(omitted_order.value().abscissa_bounds.size() == explicit_order.value().abscissa_bounds.size());
    assert(!omitted_order.value().abscissa_bounds[0].has_value());
    assert(!explicit_order.value().abscissa_bounds[0].has_value());
    assert(omitted_order.value().abscissa_bounds[1].has_value());
    assert(explicit_order.value().abscissa_bounds[1].has_value());
    assert_near(omitted_order.value().abscissa_bounds[1]->lower, explicit_order.value().abscissa_bounds[1]->lower);
    assert_near(omitted_order.value().abscissa_bounds[1]->upper, explicit_order.value().abscissa_bounds[1]->upper);
    assert_cqmom_moments_near(omitted_order.value().moments, explicit_order.value().moments);
    assert_cqmom_moments_near_tensor(omitted_order.value().moments, expected.moments);
}

void test_cqmom_initialization_selects_explicit_moment_tensor()
{
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(cqmom_text, "cqmom-test");
    assert(initial.ok());

    const qmomkit::PhaseSpaceHierarchy hierarchy({1, 1}, {1, 0});
    const auto initialized = qmomkit::config::initialize_cqmom_moments(initial.value(), hierarchy);
    assert(initialized.ok());

    const qmomkit::RawMomentTensor moment_tensor{{2, 2}, {1.0, 1.5, 0.5, 0.75}};
    const qmomkit::CqmomMomentData expected = qmomkit::extract_cqmom_moments(moment_tensor, qmomkit::create_cqmom_moment_layout(hierarchy));
    assert_cqmom_moments_near(initialized.value(), expected);
}

void test_cqmom_case_selects_explicit_moment_tensor()
{
    const auto cqmom_case_result = qmomkit::config::parse_cqmom(cqmom_text, "cqmom-test");
    assert(cqmom_case_result.ok());
    assert(cqmom_case_result.value().qmom_options.adaptive);

    const qmomkit::PhaseSpaceHierarchy hierarchy({1, 1}, {1, 0});
    const qmomkit::RawMomentTensor moment_tensor{{2, 2}, {1.0, 1.5, 0.5, 0.75}};
    const qmomkit::CqmomMomentData expected = qmomkit::extract_cqmom_moments(moment_tensor, qmomkit::create_cqmom_moment_layout(hierarchy));
    assert_cqmom_moments_near(cqmom_case_result.value().moments, expected);

    const auto initial = qmomkit::config::parse_cqmom_initial_condition(cqmom_text, "cqmom-test");
    assert(initial.ok());
    const auto made = qmomkit::config::create_cqmom_case(initial.value(), hierarchy, {true});
    assert(made.ok());
    assert_cqmom_moments_near(made.value().moments, expected);
    assert(made.value().qmom_options.adaptive);
}

void test_cqmom_prepared_case_uses_selected_analytical_moments()
{
    const std::string text = R"(
[phase_space]
names = size, velocity
node_counts = 2, 2
conditioning_order = 1, 0

[cqmom]
diagnostic_level = basic

[initial]
type = independent_product
number_density = 2.5
maximum_orders = 1, 1

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)";

    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(text);
    const auto cqmom_case_result = qmomkit::config::parse_cqmom(text);
    assert(cqmom_prepared_case_result.ok());
    assert(cqmom_case_result.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case = cqmom_prepared_case_result.value();
    assert(cqmom_prepared_case.hierarchy().node_counts() == std::vector<std::size_t>({2, 2}));
    assert(cqmom_prepared_case.hierarchy().conditioning_order() == std::vector<std::size_t>({1, 0}));
    assert(cqmom_prepared_case.diagnostic_level() == qmomkit::CqmomDiagnosticLevel::basic);

    const qmomkit::CqmomResult cqmom_prepared_case_compute = qmomkit::compute_cqmom(cqmom_prepared_case);
    const qmomkit::CqmomResult cqmom_case_compute = qmomkit::compute_cqmom(cqmom_case_result.value());
    assert(cqmom_prepared_case_compute.ok());
    assert(cqmom_case_compute.ok());
    assert_cqmom_quadratures_near(cqmom_prepared_case_compute.quadrature, cqmom_case_compute.quadrature);
}

void test_cqmom_prepared_case_accepts_explicit_moment_tensor()
{
    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_text, "cqmom-test");
    const auto cqmom_case_result = qmomkit::config::parse_cqmom(cqmom_text, "cqmom-test");
    assert(cqmom_prepared_case_result.ok());
    assert(cqmom_case_result.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case = cqmom_prepared_case_result.value();
    assert(cqmom_prepared_case.hierarchy().node_counts() == std::vector<std::size_t>({1, 1}));
    assert(cqmom_prepared_case.hierarchy().conditioning_order() == std::vector<std::size_t>({1, 0}));
    assert(cqmom_prepared_case.qmom_options().adaptive);

    const qmomkit::CqmomResult cqmom_prepared_case_compute = qmomkit::compute_cqmom(cqmom_prepared_case);
    const qmomkit::CqmomResult cqmom_case_compute = qmomkit::compute_cqmom(cqmom_case_result.value());
    assert(cqmom_prepared_case_compute.ok());
    assert(cqmom_case_compute.ok());
    assert_cqmom_quadratures_near(cqmom_prepared_case_compute.quadrature, cqmom_case_compute.quadrature);
}

void test_cqmom_prepared_case_parses_coordinate_support()
{
    const std::string text = std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, 1.0
support_upper = none, 2.0

[cqmom]
diagnostic_level = basic
)";
    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(text, "cqmom-support");
    const auto cqmom_case_result = qmomkit::config::parse_cqmom(text, "cqmom-support");
    assert(cqmom_prepared_case_result.ok());
    assert(cqmom_case_result.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case = cqmom_prepared_case_result.value();
    assert(cqmom_prepared_case.abscissa_bounds().size() == 2);
    assert(!cqmom_prepared_case.abscissa_bounds()[0].has_value());
    assert(cqmom_prepared_case.abscissa_bounds()[1].has_value());
    assert_near(cqmom_prepared_case.abscissa_bounds()[1]->lower, 1.0);
    assert_near(cqmom_prepared_case.abscissa_bounds()[1]->upper, 2.0);
    assert(cqmom_case_result.value().abscissa_bounds.size() == cqmom_prepared_case.abscissa_bounds().size());

    const qmomkit::CqmomResult computed = qmomkit::compute_cqmom(cqmom_prepared_case);
    assert(computed.ok());
    assert(!computed.diagnostics.empty());
    assert(computed.diagnostics.front().phase_space_dimension == 1);
    assert(computed.diagnostics.front().bounded_support_checked);

    const qmomkit::CqmomState state = cqmom_prepared_case.initial_state();
    assert(state.abscissa_bounds().size() == 2);
    assert(state.abscissa_bounds()[1].has_value());
    assert_near(state.abscissa_bounds()[1]->lower, 1.0);
    assert_near(state.abscissa_bounds()[1]->upper, 2.0);
}

void test_cqmom_factories_preserve_coordinate_support()
{
    const auto initial = qmomkit::config::parse_cqmom_initial_condition(cqmom_text, "cqmom-factory-support");
    assert(initial.ok());

    const qmomkit::PhaseSpaceHierarchy hierarchy({1, 1}, {1, 0});
    const auto defaulted = qmomkit::config::create_cqmom_case(initial.value(), hierarchy);
    assert(defaulted.ok());
    assert(defaulted.value().abscissa_bounds.empty());

    qmomkit::CqmomAbscissaBounds support(2);
    support[1] = qmomkit::AbscissaBounds{2.0, 5.0};

    const auto configured = qmomkit::config::create_cqmom_case(initial.value(), hierarchy, qmomkit::QmomOptions{false}, "support-factory", support);
    assert(configured.ok());
    assert_coordinate_support_matches_shifted_interval(configured.value().abscissa_bounds);
}

void test_cqmom_prepared_case_rejects_invalid_coordinate_support()
{
    const auto missing_upper = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, 1.0
)",
                                                                     "cqmom-support");
    assert(!missing_upper.ok());
    assert(has_message_fragment(missing_upper, "support_lower and phase_space.support_upper must be configured together"));

    const auto wrong_size = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, 1.0, 2.0
support_upper = none, 2.0, 3.0
)",
                                                                  "cqmom-support");
    assert(!wrong_size.ok());
    assert(has_message_fragment(wrong_size, "one entry per phase-space dimension"));

    const auto invalid_interval = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, 2.0
support_upper = none, 1.0
)",
                                                                        "cqmom-support");
    assert(!invalid_interval.ok());
    assert(has_message_fragment(invalid_interval, "lower < upper"));

    const auto lower_nan = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, nan
support_upper = none, 2.0
)",
                                                                 "cqmom-support");
    assert(!lower_nan.ok());
    assert(has_message_fragment(lower_nan, "support_lower must contain finite numbers or none entries"));

    const auto upper_inf = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, 1.0
support_upper = none, inf
)",
                                                                 "cqmom-support");
    assert(!upper_inf.ok());
    assert(has_message_fragment(upper_inf, "support_upper must contain finite numbers or none entries"));

    const auto lower_negative_inf = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_text) + R"(
[phase_space]
support_lower = none, -inf
support_upper = none, 2.0
)",
                                                                          "cqmom-support");
    assert(!lower_negative_inf.ok());
    assert(has_message_fragment(lower_negative_inf, "support_lower must contain finite numbers or none entries"));
}

qmomkit::RawMomentTensor cqmom_replacement_tensor(const std::vector<double>& x_values)
{
    return {{4, 4}, raw_moments_from_terminals_2d({0.2, 0.3, 0.1, 0.4}, {x_values, {0.25, 1.5, 0.25, 1.5}})};
}

qmomkit::CqmomAbscissaBounds cqmom_replacement_support()
{
    qmomkit::CqmomAbscissaBounds support(2);
    support[1] = qmomkit::AbscissaBounds{0.0, 2.0};
    return support;
}

void assert_cqmom_case_policies_equal(const qmomkit::CqmomPreparedCase& actual_cqmom_prepared_case,
                                      const qmomkit::CqmomPreparedCase& expected_cqmom_prepared_case)
{
    assert(actual_cqmom_prepared_case.hierarchy().node_counts() == expected_cqmom_prepared_case.hierarchy().node_counts());
    assert(actual_cqmom_prepared_case.hierarchy().conditioning_order() == expected_cqmom_prepared_case.hierarchy().conditioning_order());
    assert(actual_cqmom_prepared_case.qmom_options().adaptive == expected_cqmom_prepared_case.qmom_options().adaptive);
    assert_near(actual_cqmom_prepared_case.qmom_options().rmin, expected_cqmom_prepared_case.qmom_options().rmin);
    assert_near(actual_cqmom_prepared_case.qmom_options().eabs, expected_cqmom_prepared_case.qmom_options().eabs);
    assert_near(actual_cqmom_prepared_case.qmom_options().cutoff, expected_cqmom_prepared_case.qmom_options().cutoff);
    assert_near(actual_cqmom_prepared_case.conditional_options().singular_tolerance,
                expected_cqmom_prepared_case.conditional_options().singular_tolerance);
    assert_near(actual_cqmom_prepared_case.conditional_options().conditioning_warning_threshold,
                expected_cqmom_prepared_case.conditional_options().conditioning_warning_threshold);
    assert(actual_cqmom_prepared_case.qmom_options().adaptive == expected_cqmom_prepared_case.qmom_options().adaptive);
    assert(actual_cqmom_prepared_case.diagnostic_level() == expected_cqmom_prepared_case.diagnostic_level());
    assert(actual_cqmom_prepared_case.vandermonde_solver() == expected_cqmom_prepared_case.vandermonde_solver());
    assert(actual_cqmom_prepared_case.abscissa_bounds().size() == expected_cqmom_prepared_case.abscissa_bounds().size());
    for (std::size_t dimension = 0; dimension < actual_cqmom_prepared_case.abscissa_bounds().size(); ++dimension)
    {
        assert(actual_cqmom_prepared_case.abscissa_bounds()[dimension].has_value() ==
               expected_cqmom_prepared_case.abscissa_bounds()[dimension].has_value());
        if (actual_cqmom_prepared_case.abscissa_bounds()[dimension].has_value())
        {
            assert_near(actual_cqmom_prepared_case.abscissa_bounds()[dimension]->lower,
                        expected_cqmom_prepared_case.abscissa_bounds()[dimension]->lower);
            assert_near(actual_cqmom_prepared_case.abscissa_bounds()[dimension]->upper,
                        expected_cqmom_prepared_case.abscissa_bounds()[dimension]->upper);
        }
    }
}

qmomkit::PhaseSpaceHierarchy cqmom_replacement_hierarchy()
{
    return qmomkit::PhaseSpaceHierarchy({2, 2}, {1, 0});
}

// A case carrying the moments its hierarchy reconstructs from, with every other
// setting pinned so that replacement and prepared-metadata tests can vary one
// thing at a time.
qmomkit::CqmomCase replacement_base_cqmom_case()
{
    const qmomkit::PhaseSpaceHierarchy hierarchy = cqmom_replacement_hierarchy();
    return {qmomkit::extract_cqmom_moments(cqmom_replacement_tensor({0.75, 0.75, 1.5, 1.5}), qmomkit::create_cqmom_moment_layout(hierarchy)),
            {1.0e-12, 1.0e9},
            {true, 1.0e-9, 1.0e-11, 1.0e-28},
            qmomkit::CqmomDiagnosticLevel::basic,
            qmomkit::VandermondeSolver::dense,
            cqmom_replacement_support()};
}

// The same case rebuilt for a different hierarchy. Prepared metadata is keyed on
// the hierarchy, so this is how an incompatible case is produced now that the
// hierarchy cannot be reassigned on its own.
qmomkit::CqmomCase replacement_cqmom_case_with_hierarchy(const qmomkit::PhaseSpaceHierarchy& hierarchy)
{
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(hierarchy);
    qmomkit::CqmomCase cqmom_case = replacement_base_cqmom_case();
    cqmom_case.moments = qmomkit::CqmomMomentData{layout, std::vector<double>(layout.required_indices.size(), 1.0)};
    return cqmom_case;
}

void test_cqmom_prepared_case_replaces_initial_moments_immutably()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(cqmom_replacement_hierarchy());
    const qmomkit::CqmomCase reassembled_base_cqmom_case{
        base_cqmom_case.moments,          base_cqmom_case.conditional_options, base_cqmom_case.qmom_options,
        base_cqmom_case.diagnostic_level, base_cqmom_case.vandermonde_solver,  base_cqmom_case.abscissa_bounds};
    const qmomkit::CqmomPreparedCase base_cqmom_prepared_case =
        qmomkit::internal::CqmomConstructionAccess::create_prepared_case(reassembled_base_cqmom_case);
    const qmomkit::RawMomentTensor replacement = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    const qmomkit::CqmomMomentData expected_moments = qmomkit::extract_cqmom_moments(replacement, layout);

    const auto transformed = qmomkit::config::with_initial_moments(base_cqmom_prepared_case, replacement);
    assert(transformed.ok());
    const qmomkit::CqmomPreparedCase replaced_cqmom_prepared_case = transformed.value();
    assert_cqmom_case_policies_equal(replaced_cqmom_prepared_case, base_cqmom_prepared_case);

    // The replaced case starts from the replacement moments and the base case
    // still from its own, which both come from exact weighted points.
    const qmomkit::CqmomState base_state = base_cqmom_prepared_case.initial_state();
    const qmomkit::CqmomState replaced_state = replaced_cqmom_prepared_case.initial_state();
    assert(base_state.moment_indices() == layout.required_indices.to_multi_indices());
    assert(replaced_state.moment_indices() == expected_moments.layout.required_indices.to_multi_indices());
    assert_cqmom_moments_near(qmomkit::CqmomMomentData{layout, replaced_state.moment_values()}, expected_moments);
    assert_cqmom_moments_near(qmomkit::CqmomMomentData{layout, base_state.moment_values()}, base_cqmom_case.moments);

    const qmomkit::CqmomResult base_result = qmomkit::compute_cqmom(base_cqmom_prepared_case);
    const qmomkit::CqmomResult replaced_result = qmomkit::compute_cqmom(replaced_cqmom_prepared_case);
    assert(base_result.ok());
    assert(replaced_result.ok());
    const qmomkit::CqmomMomentData canonical_base = qmomkit::extract_cqmom_moments(
        qmomkit::reconstruct_raw_moments(base_result.quadrature, cqmom_replacement_hierarchy().moment_extents()), layout);
    const qmomkit::CqmomMomentData canonical_replacement =
        qmomkit::extract_cqmom_moments(qmomkit::reconstruct_raw_moments(replaced_result.quadrature, replacement.extents), layout);
    assert(base_state.moment_values() == canonical_base.values);
    assert(replaced_state.moment_values() == canonical_replacement.values);

    // The replacement case shares the base case's prepared metadata rather than
    // building the branch structure again.
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(replaced_cqmom_prepared_case).get() ==
           qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(base_cqmom_prepared_case).get());
}

void test_cqmom_prepared_case_replaces_initial_moments_from_moment_data()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    const qmomkit::CqmomPreparedCase base_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(base_cqmom_case);
    const qmomkit::CqmomMomentLayout& layout = base_cqmom_case.moments.layout;
    const std::vector<double> base_values = base_cqmom_prepared_case.initial_state().moment_values();

    const qmomkit::RawMomentTensor replacement_tensor = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    const qmomkit::CqmomMomentData replacement = qmomkit::extract_cqmom_moments(replacement_tensor, layout);

    const auto transformed = qmomkit::config::with_initial_moments(base_cqmom_prepared_case, replacement);
    assert(transformed.ok());
    const qmomkit::CqmomPreparedCase replaced_cqmom_prepared_case = transformed.value();
    assert_cqmom_case_policies_equal(replaced_cqmom_prepared_case, base_cqmom_prepared_case);

    // The base case keeps its own moments.
    assert(base_cqmom_prepared_case.initial_state().moment_values() == base_values);

    const qmomkit::CqmomState replaced_state = replaced_cqmom_prepared_case.initial_state();
    assert(replaced_state.moment_indices() == layout.required_indices.to_multi_indices());
    assert_cqmom_moments_near(qmomkit::CqmomMomentData{layout, replaced_state.moment_values()}, replacement);

    // Replacing the moments from moment data must be indistinguishable from
    // supplying the same moments as a full tensor of raw moments: same
    // quadrature, same canonical state.
    const auto tensor_transformed = qmomkit::config::with_initial_moments(base_cqmom_prepared_case, replacement_tensor);
    assert(tensor_transformed.ok());
    const qmomkit::CqmomResult moment_data_result = qmomkit::compute_cqmom(replaced_cqmom_prepared_case);
    const qmomkit::CqmomResult tensor_result = qmomkit::compute_cqmom(tensor_transformed.value());
    assert(moment_data_result.ok());
    assert(tensor_result.ok());
    assert_cqmom_quadratures_near(moment_data_result.quadrature, tensor_result.quadrature);
    assert(replaced_state.moment_values() == tensor_transformed.value().initial_state().moment_values());

    const qmomkit::CqmomMomentData canonical_replacement =
        qmomkit::extract_cqmom_moments(qmomkit::reconstruct_raw_moments(moment_data_result.quadrature, replacement_tensor.extents), layout);
    assert(replaced_state.moment_values() == canonical_replacement.values);

    // A fixed lineage reuses the immutable prepared metadata rather than
    // rebuilding the branch graph for the replacement case.
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(replaced_cqmom_prepared_case).get() ==
           qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(base_cqmom_prepared_case).get());
}

void test_cqmom_prepared_case_moment_data_replacement_rejects_invalid_input()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    const qmomkit::CqmomPreparedCase cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(base_cqmom_case);
    const qmomkit::CqmomMomentLayout& layout = base_cqmom_case.moments.layout;
    const std::vector<double> base_values = cqmom_prepared_case.initial_state().moment_values();

    const qmomkit::CqmomMomentData valid = qmomkit::extract_cqmom_moments(cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0}), layout);

    // A layout built for a different conditioning order is not the required
    // layout of the base hierarchy.
    const qmomkit::CqmomMomentLayout other_layout = qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2}));
    const qmomkit::CqmomMomentData wrong_layout{other_layout, std::vector<double>(other_layout.required_indices.size(), 1.0)};
    const auto layout_mismatch = qmomkit::config::with_initial_moments(cqmom_prepared_case, wrong_layout);
    assert(!layout_mismatch.ok());
    // "layout" alone also appears in the value-count message, so the fragment
    // has to be specific enough to tell the two rejections apart.
    assert(has_message_fragment(layout_mismatch, "layout must match the required"));

    const qmomkit::CqmomMomentData wrong_value_count{layout, std::vector<double>(valid.values.size() + 1, 1.0)};
    const auto value_count = qmomkit::config::with_initial_moments(cqmom_prepared_case, wrong_value_count);
    assert(!value_count.ok());
    assert(has_message_fragment(value_count, "value count"));

    qmomkit::CqmomMomentData nonfinite = valid;
    nonfinite.values[0] = std::numeric_limits<double>::quiet_NaN();
    const auto finite = qmomkit::config::with_initial_moments(cqmom_prepared_case, nonfinite);
    assert(!finite.ok());
    assert(has_message_fragment(finite, "finite"));

    // Every rejection leaves the base case untouched.
    assert(cqmom_prepared_case.initial_state().moment_values() == base_values);
}

void test_cqmom_prepared_case_moment_data_replacement_defers_realizability()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    const qmomkit::CqmomPreparedCase base_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(base_cqmom_case);
    qmomkit::CqmomMomentData nonrealizable =
        qmomkit::extract_cqmom_moments(cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0}), base_cqmom_case.moments.layout);
    // The layout enumerates m_[0,0] first. It is the total number density, so a
    // negative value is structurally valid but not realizable: replacement must
    // accept it and reconstruction must reject it.
    assert(nonrealizable.layout.required_indices[0] == qmomkit::MultiIndex({0, 0}));
    nonrealizable.values[0] = -1.0;

    const auto transformed = qmomkit::config::with_initial_moments(base_cqmom_prepared_case, std::move(nonrealizable));
    assert(transformed.ok());
    const qmomkit::CqmomResult reconstruction = qmomkit::compute_cqmom(transformed.value());
    assert(!reconstruction.ok());
    assert(reconstruction.status == qmomkit::CqmomStatus::qmom_failed);
}

void test_fixed_cqmom_prepared_metadata_ownership()
{
    qmomkit::CqmomCase cqmom_case = replacement_base_cqmom_case();
    cqmom_case.qmom_options.adaptive = false;
    const qmomkit::CqmomPreparedCase fixed_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
    const auto& fixed_metadata = qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(fixed_cqmom_prepared_case);
    assert(fixed_metadata != nullptr);

    const qmomkit::CqmomPreparedCase copied_cqmom_prepared_case = fixed_cqmom_prepared_case;
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(copied_cqmom_prepared_case).get() == fixed_metadata.get());

    qmomkit::CqmomPreparedCase movable_cqmom_prepared_case = fixed_cqmom_prepared_case;
    qmomkit::CqmomPreparedCase moved_cqmom_prepared_case = std::move(movable_cqmom_prepared_case);
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(moved_cqmom_prepared_case).get() == fixed_metadata.get());

    const qmomkit::CqmomPreparedCase distinct_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(distinct_cqmom_prepared_case).get() != fixed_metadata.get());

    const auto replaced = qmomkit::config::with_initial_moments(fixed_cqmom_prepared_case, cqmom_case.moments);
    assert(replaced.ok());
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(replaced.value()).get() == fixed_metadata.get());

    const qmomkit::CqmomMomentLayout layout = qmomkit::create_cqmom_moment_layout(cqmom_replacement_hierarchy());
    const qmomkit::CqmomPreparedCase reassembled_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(
        qmomkit::CqmomCase{cqmom_case.moments, cqmom_case.conditional_options, cqmom_case.qmom_options, cqmom_case.diagnostic_level,
                           cqmom_case.vandermonde_solver, cqmom_case.abscissa_bounds});
    assert(qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(reassembled_cqmom_prepared_case) != nullptr);
    // The same case reached two ways: passed on directly, and reassembled field
    // by field. Both must prepare metadata and invert to the same quadrature.
    const qmomkit::CqmomResult direct_result = qmomkit::compute_cqmom(fixed_cqmom_prepared_case);
    const qmomkit::CqmomResult reassembled_result = qmomkit::compute_cqmom(reassembled_cqmom_prepared_case);
    assert(direct_result.ok());
    assert(reassembled_result.ok());
    assert_cqmom_quadratures_near(reassembled_result.quadrature, direct_result.quadrature);

    qmomkit::CqmomCase adaptive_cqmom_case = cqmom_case;
    adaptive_cqmom_case.qmom_options.adaptive = true;
    const qmomkit::CqmomPreparedCase adaptive_cqmom_prepared_case =
        qmomkit::internal::CqmomConstructionAccess::create_prepared_case(std::move(adaptive_cqmom_case));
    // An adaptive case prepares metadata too. Its branch tree carries a child
    // case for every parent node count Wheeler could realize, so it is a pure
    // function of the hierarchy and is built once rather than per reconstruction.
    const auto& adaptive_metadata = qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(adaptive_cqmom_prepared_case);
    assert(adaptive_metadata != nullptr);
    assert(adaptive_metadata->adaptive_branch_counts);

    const qmomkit::CqmomState initial_state = fixed_cqmom_prepared_case.initial_state();
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(initial_state).get() == fixed_metadata.get());
    const qmomkit::CqmomState copied_state = initial_state;
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(copied_state).get() == fixed_metadata.get());
    qmomkit::CqmomState movable_state = initial_state;
    qmomkit::CqmomState moved_state = std::move(movable_state);
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(moved_state).get() == fixed_metadata.get());

    std::optional<qmomkit::CqmomState> surviving_state;
    const qmomkit::internal::PreparedCqmomMetadata* surviving_metadata = nullptr;
    {
        const qmomkit::CqmomPreparedCase temporary_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
        surviving_metadata = qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(temporary_cqmom_prepared_case).get();
        surviving_state.emplace(temporary_cqmom_prepared_case.initial_state());
    }
    assert(surviving_state.has_value());
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(*surviving_state).get() == surviving_metadata);
    assert(surviving_state->hierarchy().node_counts() == cqmom_case.moments.layout.hierarchy.node_counts());
    assert(surviving_state->hierarchy().conditioning_order() == cqmom_case.moments.layout.hierarchy.conditioning_order());
}

void test_fixed_cqmom_prepared_metadata_is_concurrently_readable()
{
    qmomkit::CqmomCase cqmom_case = replacement_base_cqmom_case();
    cqmom_case.qmom_options.adaptive = false;
    const qmomkit::CqmomPreparedCase fixed_cqmom_prepared_case =
        qmomkit::internal::CqmomConstructionAccess::create_prepared_case(std::move(cqmom_case));
    const qmomkit::CqmomResult reference = qmomkit::compute_cqmom(fixed_cqmom_prepared_case);
    assert(reference.ok());

    std::vector<int> succeeded(4, 0);
    std::vector<std::thread> workers;
    workers.reserve(succeeded.size());
    for (std::size_t worker = 0; worker < succeeded.size(); ++worker)
    {
        workers.emplace_back(
            [&fixed_cqmom_prepared_case, &reference, &succeeded, worker]()
            {
                for (std::size_t iteration = 0; iteration < 16; ++iteration)
                {
                    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(fixed_cqmom_prepared_case);
                    assert(result.ok());
                    assert_cqmom_quadratures_near(result.quadrature, reference.quadrature);
                }
                succeeded[worker] = 1;
            });
    }
    for (std::thread& worker : workers)
    {
        worker.join();
    }
    assert(std::all_of(succeeded.begin(), succeeded.end(), [](const int value) { return value == 1; }));
}

void test_fixed_cqmom_state_prepared_metadata_invariant_and_compatibility()
{
    qmomkit::CqmomCase cqmom_case = replacement_base_cqmom_case();
    cqmom_case.qmom_options.adaptive = false;
    const qmomkit::CqmomPreparedCase fixed_cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(cqmom_case);
    const auto& prepared_metadata = qmomkit::internal::CqmomConstructionAccess::case_prepared_metadata(fixed_cqmom_prepared_case);
    assert(prepared_metadata != nullptr);

    const qmomkit::CqmomState new_lineage_state = cqmom_case.initial_state();
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(new_lineage_state) != nullptr);
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(new_lineage_state).get() != prepared_metadata.get());

    const qmomkit::CqmomState descendant_state = fixed_cqmom_prepared_case.initial_state();
    assert(qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(descendant_state).get() == prepared_metadata.get());

    const auto assert_rejected = [&prepared_metadata](const qmomkit::CqmomCase& incompatible_cqmom_case)
    {
        bool rejected = false;
        try
        {
            static_cast<void>(qmomkit::internal::CqmomConstructionAccess::create_prepared_case(incompatible_cqmom_case, prepared_metadata));
        }
        catch (const std::invalid_argument& error)
        {
            rejected = true;
            assert(std::string(error.what()) == "Prepared CQMOM metadata is incompatible with the target CQMOM case.");
        }
        assert(rejected);
    };

    assert_rejected(replacement_cqmom_case_with_hierarchy(qmomkit::PhaseSpaceHierarchy({1, 2})));
    assert_rejected(replacement_cqmom_case_with_hierarchy(qmomkit::PhaseSpaceHierarchy({2, 2}, {0, 1})));
    assert_rejected(replacement_cqmom_case_with_hierarchy(qmomkit::PhaseSpaceHierarchy({1, 1, 1})));

    const qmomkit::CqmomMomentLayout fixed_layout = qmomkit::create_cqmom_moment_layout(cqmom_replacement_hierarchy());
    std::vector<qmomkit::MultiIndex> reordered_indices = fixed_layout.required_indices.to_multi_indices();
    std::reverse(reordered_indices.begin(), reordered_indices.end());
    qmomkit::CqmomMomentLayout reordered_layout{fixed_layout.hierarchy, qmomkit::MultiIndexTable(reordered_indices)};
    const qmomkit::CqmomCase reordered_cqmom_case{
        qmomkit::CqmomMomentData{std::move(reordered_layout), std::vector<double>(fixed_layout.required_indices.size(), 1.0)}};
    bool reordered_rejected = false;
    try
    {
        static_cast<void>(qmomkit::internal::CqmomConstructionAccess::create_prepared_case(reordered_cqmom_case, prepared_metadata));
    }
    catch (const std::invalid_argument& error)
    {
        reordered_rejected = true;
        assert(std::string(error.what()) == "Prepared CQMOM metadata is incompatible with the target CQMOM case.");
    }
    assert(reordered_rejected);

    bool malformed_new_lineage_rejected = false;
    try
    {
        static_cast<void>(qmomkit::internal::CqmomConstructionAccess::create_prepared_case(reordered_cqmom_case));
    }
    catch (const std::invalid_argument& error)
    {
        malformed_new_lineage_rejected = true;
        assert(std::string(error.what()).find("canonical CQMOM moment layout") != std::string::npos);
    }
    assert(malformed_new_lineage_rejected);

    qmomkit::CqmomCase adaptive_cqmom_case = cqmom_case;
    adaptive_cqmom_case.qmom_options.adaptive = true;
    // Metadata built for a fixed case must not be reused by an adaptive one:
    // its branch tree carries only the single configured parent node count,
    // not a case for every count Wheeler could realize. The compatibility check
    // rejects the mismatch.
    bool adaptive_rejected = false;
    try
    {
        static_cast<void>(qmomkit::internal::CqmomConstructionAccess::create_prepared_case(adaptive_cqmom_case, prepared_metadata));
    }
    catch (const std::invalid_argument& error)
    {
        adaptive_rejected = true;
        assert(std::string(error.what()).find("incompatible with the target") != std::string::npos);
    }
    assert(adaptive_rejected);
    // An adaptive case prepares its own metadata instead of rebuilding the
    // branch tree at every reconstruction.
    const qmomkit::CqmomState adaptive_state = adaptive_cqmom_case.initial_state();
    const auto& adaptive_metadata = qmomkit::internal::CqmomConstructionAccess::state_prepared_metadata(adaptive_state);
    assert(adaptive_metadata != nullptr);
    assert(adaptive_metadata->adaptive_branch_counts);
}

void test_cqmom_prepared_case_replacement_rejects_structural_tensor_errors()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    const qmomkit::CqmomPreparedCase cqmom_prepared_case = qmomkit::internal::CqmomConstructionAccess::create_prepared_case(base_cqmom_case);
    const qmomkit::CqmomCase reassembled_base_cqmom_case{
        base_cqmom_case.moments,          base_cqmom_case.conditional_options, base_cqmom_case.qmom_options,
        base_cqmom_case.diagnostic_level, base_cqmom_case.vandermonde_solver,  base_cqmom_case.abscissa_bounds};
    const qmomkit::CqmomPreparedCase reassembled_cqmom_prepared_case =
        qmomkit::internal::CqmomConstructionAccess::create_prepared_case(reassembled_base_cqmom_case);
    const std::vector<double> base_values = cqmom_prepared_case.initial_state().moment_values();
    const std::vector<double> reassembled_base_values = reassembled_cqmom_prepared_case.initial_state().moment_values();

    const auto rank = qmomkit::config::with_initial_moments(cqmom_prepared_case, {{4}, std::vector<double>(4, 1.0)});
    assert(!rank.ok());
    assert(has_message_fragment(rank, "rank"));

    const auto invalid_extents = qmomkit::config::with_initial_moments(cqmom_prepared_case, {{4, 0}, {}});
    assert(!invalid_extents.ok());
    assert(has_message_fragment(invalid_extents, "extents"));

    const auto value_count = qmomkit::config::with_initial_moments(cqmom_prepared_case, {{4, 4}, std::vector<double>(15, 1.0)});
    assert(!value_count.ok());
    assert(has_message_fragment(value_count, "value count"));

    const auto overflow =
        qmomkit::config::with_initial_moments(cqmom_prepared_case, {{std::numeric_limits<std::size_t>::max(), 2}, std::vector<double>{}});
    assert(!overflow.ok());
    assert(has_message_fragment(overflow, "overflow"));

    qmomkit::RawMomentTensor nonfinite = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    nonfinite.values[0] = std::numeric_limits<double>::quiet_NaN();
    const auto finite = qmomkit::config::with_initial_moments(cqmom_prepared_case, nonfinite);
    assert(!finite.ok());
    assert(has_message_fragment(finite, "finite"));

    const auto missing_index = qmomkit::config::with_initial_moments(reassembled_cqmom_prepared_case, {{3, 4}, std::vector<double>(12, 1.0)});
    assert(!missing_index.ok());
    assert(has_message_fragment(missing_index, "required CQMOM moment index"));

    assert(cqmom_prepared_case.initial_state().moment_values() == base_values);
    assert(reassembled_cqmom_prepared_case.initial_state().moment_values() == reassembled_base_values);
}

void test_cqmom_prepared_case_replacement_defers_realizability()
{
    const qmomkit::CqmomPreparedCase base_cqmom_prepared_case =
        qmomkit::internal::CqmomConstructionAccess::create_prepared_case(replacement_base_cqmom_case());
    qmomkit::RawMomentTensor nonrealizable = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    nonrealizable.values[0] = -1.0;

    const auto transformed = qmomkit::config::with_initial_moments(base_cqmom_prepared_case, std::move(nonrealizable));
    assert(transformed.ok());
    const qmomkit::CqmomResult reconstruction = qmomkit::compute_cqmom(transformed.value());
    assert(!reconstruction.ok());
    assert(reconstruction.status == qmomkit::CqmomStatus::qmom_failed);

    bool initial_state_failed = false;
    try
    {
        static_cast<void>(transformed.value().initial_state());
    }
    catch (const std::runtime_error& error)
    {
        initial_state_failed = std::string(error.what()).find("CQMOM initial state quadrature reconstruction failed") != std::string::npos;
    }
    assert(initial_state_failed);
}

// Everything in a replaced case except its moments comes from the base case.
void assert_cqmom_case_settings_equal(const qmomkit::CqmomCase& actual_cqmom_case, const qmomkit::CqmomCase& expected_cqmom_case)
{
    assert(actual_cqmom_case.moments.layout.hierarchy.node_counts() == expected_cqmom_case.moments.layout.hierarchy.node_counts());
    assert(actual_cqmom_case.moments.layout.hierarchy.conditioning_order() == expected_cqmom_case.moments.layout.hierarchy.conditioning_order());
    assert(actual_cqmom_case.qmom_options.adaptive == expected_cqmom_case.qmom_options.adaptive);
    assert(actual_cqmom_case.qmom_options.rmin == expected_cqmom_case.qmom_options.rmin);
    assert(actual_cqmom_case.qmom_options.eabs == expected_cqmom_case.qmom_options.eabs);
    assert(actual_cqmom_case.qmom_options.cutoff == expected_cqmom_case.qmom_options.cutoff);
    assert(actual_cqmom_case.conditional_options.singular_tolerance == expected_cqmom_case.conditional_options.singular_tolerance);
    assert(actual_cqmom_case.conditional_options.conditioning_warning_threshold ==
           expected_cqmom_case.conditional_options.conditioning_warning_threshold);
    assert(actual_cqmom_case.conditional_options.moore_penrose_rcond == expected_cqmom_case.conditional_options.moore_penrose_rcond);
    assert(actual_cqmom_case.qmom_options.adaptive == expected_cqmom_case.qmom_options.adaptive);
    assert(actual_cqmom_case.diagnostic_level == expected_cqmom_case.diagnostic_level);
    assert(actual_cqmom_case.vandermonde_solver == expected_cqmom_case.vandermonde_solver);
    assert(actual_cqmom_case.abscissa_bounds.size() == expected_cqmom_case.abscissa_bounds.size());
    for (std::size_t dimension = 0; dimension < actual_cqmom_case.abscissa_bounds.size(); ++dimension)
    {
        assert(actual_cqmom_case.abscissa_bounds[dimension].has_value() == expected_cqmom_case.abscissa_bounds[dimension].has_value());
        if (actual_cqmom_case.abscissa_bounds[dimension].has_value())
        {
            assert(actual_cqmom_case.abscissa_bounds[dimension]->lower == expected_cqmom_case.abscissa_bounds[dimension]->lower);
            assert(actual_cqmom_case.abscissa_bounds[dimension]->upper == expected_cqmom_case.abscissa_bounds[dimension]->upper);
        }
    }
}

void assert_cqmom_moment_data_equal(const qmomkit::CqmomMomentData& actual, const qmomkit::CqmomMomentData& expected)
{
    assert(actual.layout.hierarchy.node_counts() == expected.layout.hierarchy.node_counts());
    assert(actual.layout.hierarchy.conditioning_order() == expected.layout.hierarchy.conditioning_order());
    assert(actual.layout.required_indices == expected.layout.required_indices);
    assert(actual.values == expected.values);
}

// A replacement through the open case must give exactly the case that the
// prepared overload holds, and therefore the same initial state.
template <class Moments>
void assert_cqmom_case_replacement_matches_prepared(const qmomkit::CqmomCase& replaced_cqmom_case, const qmomkit::CqmomCase& base_cqmom_case,
                                                    const Moments& moments)
{
    const auto replaced_cqmom_prepared_case_result = qmomkit::config::with_initial_moments(qmomkit::CqmomPreparedCase(base_cqmom_case), moments);
    assert(replaced_cqmom_prepared_case_result.ok());
    const qmomkit::CqmomCase& expected_cqmom_case =
        qmomkit::internal::CqmomConstructionAccess::case_definition(replaced_cqmom_prepared_case_result.value());
    assert_cqmom_case_settings_equal(replaced_cqmom_case, expected_cqmom_case);
    assert_cqmom_moment_data_equal(replaced_cqmom_case.moments, expected_cqmom_case.moments);
    assert(replaced_cqmom_case.initial_state().moment_values() == replaced_cqmom_prepared_case_result.value().initial_state().moment_values());
}

// Every setting is moved away from its default, so a replacement that dropped
// one would show.
qmomkit::CqmomCase fully_configured_replacement_base_cqmom_case()
{
    qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    base_cqmom_case.qmom_options.adaptive = false;
    base_cqmom_case.conditional_options.moore_penrose_rcond = 1.0e-13;
    return base_cqmom_case;
}

// An open case's moments can be changed after it is built. Replacement reads
// only the new moments, so it must not depend on the old ones being valid.
qmomkit::CqmomCase with_broken_moments(qmomkit::CqmomCase cqmom_case)
{
    cqmom_case.moments.values.assign(2, std::numeric_limits<double>::quiet_NaN());
    return cqmom_case;
}

// An open base case selects the overloads that return an open case.
static_assert(std::is_same_v<decltype(qmomkit::config::with_initial_moments(std::declval<const qmomkit::CqmomCase&>(),
                                                                            std::declval<qmomkit::RawMomentTensor>())),
                             qmomkit::config::ConfigurationResult<qmomkit::CqmomCase>>);
static_assert(std::is_same_v<decltype(qmomkit::config::with_initial_moments(std::declval<const qmomkit::CqmomCase&>(),
                                                                            std::declval<qmomkit::CqmomMomentData>())),
                             qmomkit::config::ConfigurationResult<qmomkit::CqmomCase>>);

void test_cqmom_case_replaces_initial_moments_from_tensor()
{
    const qmomkit::CqmomCase base_cqmom_case = fully_configured_replacement_base_cqmom_case();
    const qmomkit::RawMomentTensor replacement = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});

    const auto replaced_cqmom_case_result = qmomkit::config::with_initial_moments(base_cqmom_case, replacement);
    assert(replaced_cqmom_case_result.ok());
    const qmomkit::CqmomCase& replaced_cqmom_case = replaced_cqmom_case_result.value();
    assert_cqmom_case_settings_equal(replaced_cqmom_case, base_cqmom_case);
    assert_cqmom_moment_data_equal(replaced_cqmom_case.moments, qmomkit::extract_cqmom_moments(replacement, base_cqmom_case.moments.layout));
    assert(replaced_cqmom_case.moments.values != base_cqmom_case.moments.values);
    assert_cqmom_case_replacement_matches_prepared(replaced_cqmom_case, base_cqmom_case, replacement);

    // Entries beyond those the hierarchy reads are ignored.
    qmomkit::RawMomentTensor larger{{5, 6}, std::vector<double>(30, 7.0)};
    for (std::size_t first = 0; first < 4; ++first)
    {
        for (std::size_t second = 0; second < 4; ++second)
        {
            larger.values[first * 6 + second] = replacement.values[first * 4 + second];
        }
    }
    const auto larger_cqmom_case_result = qmomkit::config::with_initial_moments(base_cqmom_case, larger);
    assert(larger_cqmom_case_result.ok());
    assert_cqmom_moment_data_equal(larger_cqmom_case_result.value().moments, replaced_cqmom_case.moments);

    const auto from_broken_base_result = qmomkit::config::with_initial_moments(with_broken_moments(base_cqmom_case), replacement);
    assert(from_broken_base_result.ok());
    assert_cqmom_case_settings_equal(from_broken_base_result.value(), replaced_cqmom_case);
    assert_cqmom_moment_data_equal(from_broken_base_result.value().moments, replaced_cqmom_case.moments);
}

void test_cqmom_case_replaces_initial_moments_from_moment_data()
{
    const qmomkit::CqmomCase base_cqmom_case = fully_configured_replacement_base_cqmom_case();
    const qmomkit::CqmomMomentData replacement =
        qmomkit::extract_cqmom_moments(cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0}), base_cqmom_case.moments.layout);

    const auto replaced_cqmom_case_result = qmomkit::config::with_initial_moments(base_cqmom_case, replacement);
    assert(replaced_cqmom_case_result.ok());
    const qmomkit::CqmomCase& replaced_cqmom_case = replaced_cqmom_case_result.value();
    assert_cqmom_case_settings_equal(replaced_cqmom_case, base_cqmom_case);
    assert_cqmom_moment_data_equal(replaced_cqmom_case.moments, replacement);
    assert_cqmom_case_replacement_matches_prepared(replaced_cqmom_case, base_cqmom_case, replacement);

    const auto from_broken_base_result = qmomkit::config::with_initial_moments(with_broken_moments(base_cqmom_case), replacement);
    assert(from_broken_base_result.ok());
    assert_cqmom_case_settings_equal(from_broken_base_result.value(), replaced_cqmom_case);
    assert_cqmom_moment_data_equal(from_broken_base_result.value().moments, replaced_cqmom_case.moments);
}

// The prepared overloads validate through the open-case overloads, so both
// reject a malformed replacement with the same message.
template <class Moments> std::string cqmom_replacement_error(const qmomkit::CqmomCase& base_cqmom_case, const Moments& moments)
{
    const auto replaced_cqmom_case_result = qmomkit::config::with_initial_moments(base_cqmom_case, moments);
    const auto replaced_cqmom_prepared_case_result = qmomkit::config::with_initial_moments(qmomkit::CqmomPreparedCase(base_cqmom_case), moments);
    assert(!replaced_cqmom_case_result.ok());
    assert(!replaced_cqmom_prepared_case_result.ok());
    assert(replaced_cqmom_case_result.error() == replaced_cqmom_prepared_case_result.error());
    return replaced_cqmom_case_result.error();
}

bool contains(const std::string& text, const std::string& fragment)
{
    return text.find(fragment) != std::string::npos;
}

void test_cqmom_case_replacement_rejects_invalid_moments()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();

    const std::string extents_message = "The extents of the full tensor of raw moments must be positive and their product must not overflow.";
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{4}, std::vector<double>(4, 1.0)}) ==
           "The rank of the full tensor of raw moments must match the base CQMOM hierarchy.");
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{4, 0}, {}}) == extents_message);
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{4, 4}, std::vector<double>(15, 1.0)}) ==
           "The value count of the full tensor of raw moments does not match its extents.");
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{std::numeric_limits<std::size_t>::max(), 2}, std::vector<double>{}}) ==
           extents_message);
    qmomkit::RawMomentTensor nonfinite_tensor = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    nonfinite_tensor.values[5] = std::numeric_limits<double>::quiet_NaN();
    assert(cqmom_replacement_error(base_cqmom_case, nonfinite_tensor) == "The values of the full tensor of raw moments must be finite.");
    // The base hierarchy conditions on the second coordinate first, so each
    // coordinate needs four moments and a tensor short in either one lacks one.
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{3, 4}, std::vector<double>(12, 1.0)}) ==
           "The full tensor of raw moments does not contain required CQMOM moment index [3, 0].");
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::RawMomentTensor{{4, 3}, std::vector<double>(12, 1.0)}) ==
           "The full tensor of raw moments does not contain required CQMOM moment index [0, 3].");

    const std::string prefix = "Unable to replace CQMOM initial moments: ";
    const qmomkit::CqmomMomentLayout& layout = base_cqmom_case.moments.layout;
    const qmomkit::CqmomMomentLayout other_layout = qmomkit::create_cqmom_moment_layout(qmomkit::PhaseSpaceHierarchy({2, 2}));
    assert(cqmom_replacement_error(base_cqmom_case,
                                   qmomkit::CqmomMomentData{other_layout, std::vector<double>(other_layout.required_indices.size(), 1.0)}) ==
           prefix + "CQMOM moment data layout must match the required CQMOM moment layout of the base hierarchy.");
    assert(cqmom_replacement_error(base_cqmom_case, qmomkit::CqmomMomentData{layout, std::vector<double>(layout.required_indices.size() + 1, 1.0)}) ==
           prefix + "CQMOM moment data value count does not match its required CQMOM moment layout.");
    qmomkit::CqmomMomentData nonfinite_data = base_cqmom_case.moments;
    nonfinite_data.values[2] = std::numeric_limits<double>::infinity();
    assert(cqmom_replacement_error(base_cqmom_case, nonfinite_data) == prefix + "CQMOM moment data values must be finite.");
}

// Replacement checks structure only. Moments that are well formed but not
// realizable are accepted, and reconstructing them reports the failure.
void test_cqmom_case_replacement_defers_realizability()
{
    const qmomkit::CqmomCase base_cqmom_case = replacement_base_cqmom_case();
    qmomkit::RawMomentTensor nonrealizable_tensor = cqmom_replacement_tensor({1.0, 1.0, 2.0, 2.0});
    nonrealizable_tensor.values[0] = -1.0;
    qmomkit::CqmomMomentData nonrealizable_data = qmomkit::extract_cqmom_moments(nonrealizable_tensor, base_cqmom_case.moments.layout);

    const auto from_tensor = qmomkit::config::with_initial_moments(base_cqmom_case, nonrealizable_tensor);
    const auto from_moment_data = qmomkit::config::with_initial_moments(base_cqmom_case, nonrealizable_data);
    for (const qmomkit::config::ConfigurationResult<qmomkit::CqmomCase>* replaced_cqmom_case_result : {&from_tensor, &from_moment_data})
    {
        assert(replaced_cqmom_case_result->ok());
        const qmomkit::CqmomResult reconstruction = qmomkit::compute_cqmom(replaced_cqmom_case_result->value());
        assert(!reconstruction.ok());
        assert(reconstruction.status == qmomkit::CqmomStatus::qmom_failed);
        bool initial_state_failed = false;
        try
        {
            static_cast<void>(replaced_cqmom_case_result->value().initial_state());
        }
        catch (const std::runtime_error& error)
        {
            initial_state_failed = contains(error.what(), "CQMOM initial state quadrature reconstruction failed");
        }
        assert(initial_state_failed);
    }
}

void test_cqmom_prepared_case_file_loading()
{
    const std::filesystem::path filename = std::filesystem::temp_directory_path() / "qmomkit_cqmom_case_configuration_test.mk";
    {
        std::ofstream output(filename);
        output << cqmom_text;
    }
    const auto loaded = qmomkit::config::load_cqmom_prepared(filename);
    assert(loaded.ok());
    assert(loaded.value().qmom_options().adaptive);
    const qmomkit::CqmomResult result = qmomkit::compute_cqmom(loaded.value());
    assert(result.ok());
    std::filesystem::remove(filename);

    const auto missing = qmomkit::config::load_cqmom_prepared(filename);
    assert(!missing.ok());
    assert(has_failure(missing));
    assert(has_message_fragment(missing, filename.string()));

    {
        std::ofstream output(filename);
        output << R"(
[phase_space]
node_counts = 2, 2
conditioning_order = 0, 1

[initial]
type = independent_product
number_density = 2.5

[initial.dimension.0]
family = gamma
shape = 3.0
scale = 0.2

[initial.dimension.1]
family = normal
mean = -0.5
standard_deviation = 1.25
)";
    }
    const auto cqmom_prepared_case_result = qmomkit::config::load_cqmom_prepared(filename);
    assert(cqmom_prepared_case_result.ok());
    const qmomkit::CqmomResult independent_product_result = qmomkit::compute_cqmom(cqmom_prepared_case_result.value());
    assert(independent_product_result.ok());
    std::filesystem::remove(filename);
}

void test_cqmom_independent_product_zero_density_skips_marginal_validation()
{
    const auto configured = qmomkit::config::parse_cqmom(R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 0.0
maximum_orders = 1, 1

[initial.dimension.0]
family = normal
mean = 0.0
standard_deviation = 0.0

[initial.dimension.1]
family = gamma
shape = 0.0
scale = 1.0
)");
    assert(configured.ok());
    assert(configured.value().moments.layout.hierarchy.node_counts() == std::vector<std::size_t>({1, 1}));
    for (const double value : configured.value().moments.values)
    {
        assert_near(value, 0.0);
    }
}

std::string cqmom_option_text(const std::string& phase_space_extra, const std::string& qmom_section)
{
    return "[phase_space]\nnode_counts = 1, 1\nconditioning_order = 0, 1\n" + phase_space_extra + "\n" + qmom_section + R"(
[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 2.0
M[1,0] = 3.0
M[1,1] = 6.0
)";
}

void test_cqmom_adaptive_option_controls_the_reconstruction()
{
    // [qmom] adaptive alone decides whether CQMOM is adaptive, and it is
    // adaptive unless asked otherwise.
    const auto omitted = qmomkit::config::parse_cqmom(cqmom_option_text("", ""));
    assert(omitted.ok());
    assert(omitted.value().qmom_options.adaptive);

    const auto fixed = qmomkit::config::parse_cqmom(cqmom_option_text("", "[qmom]\nadaptive = false\n"));
    assert(fixed.ok());
    assert(!fixed.value().qmom_options.adaptive);
    const qmomkit::CqmomResult fixed_result = qmomkit::compute_cqmom(fixed.value());
    assert(fixed_result.ok());
    assert(fixed_result.quadrature.has_rectangular_storage());
}

void test_cqmom_prepared_case_parsing_validates_coordinate_realizability_rank()
{
    const auto valid = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(R"(

[time_integration.realizability.1]
check_mode = final_only
support = nonnegative
)"));
    assert(valid.ok());

    const auto invalid = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(R"(

[time_integration.realizability.2]
check_mode = final_only
support = nonnegative
)"));
    assert(!invalid.ok());
    assert(has_failure(invalid));
    assert(has_message_fragment(invalid, "coordinate index 2"));
    assert(has_message_fragment(invalid, "phase-space rank 2"));
}

void test_huge_declared_extents_are_reported_as_incomplete()
{
    // The declared extents fix the size of the tensor, but only the supplied
    // entries can fill it. Extents far beyond them are an incomplete tensor and
    // are reported as one, not allocated: a 1e8 x 1e8 tensor would need 80 PB.
    for (const auto& [extents, missing] : {std::pair{std::string("100000000, 100000000"), std::string("9999999999999999 of its 10000000000000000")},
                                           std::pair{std::string("2, 1000000000000000"), std::string("1999999999999999 of its 2000000000000000")}})
    {
        const std::string text = "[phase_space]\nnode_counts = 1, 1\n[moments]\nextents = " + extents + "\nM[0,0] = 1.0\n";
        const auto open_case = qmomkit::config::parse_cqmom(text);
        const auto prepared_case = qmomkit::config::parse_cqmom_prepared(text);
        assert(!open_case.ok());
        assert(!prepared_case.ok());
        const std::string message = "The full tensor of raw moments is incomplete; it is missing " + missing + " entries.";
        assert(has_message_fragment(open_case, message));
        assert(has_message_fragment(prepared_case, message));
    }
}

void test_declared_rank_bounds_coordinate_realizability_indices()
{
    // Options read from a file that declares its phase space reject a
    // coordinate index beyond the rank, as the case loaders do, without sizing
    // the policy vector by the index. An index of 1e11 would otherwise ask for
    // about 6 TB.
    const std::string policy = "]\ncheck_mode = final_only\nsupport = nonnegative\n";
    for (const std::string index : {"2", "100000000000"})
    {
        const std::string text = "[phase_space]\nnode_counts = 2, 2\n[time_integration.realizability." + index + policy;
        const auto evolution_options = qmomkit::config::parse_cqmom_phase_space_evolution_options(text);
        const auto policies = qmomkit::config::parse_coordinate_realizability_policies(text);
        assert(!evolution_options.ok());
        assert(!policies.ok());
        assert(has_message_fragment(evolution_options, "coordinate index " + index + " is outside the configured phase-space rank 2"));
        assert(has_message_fragment(policies, "coordinate index " + index + " is outside the configured phase-space rank 2"));
    }

    const std::string within_rank_text = "[phase_space]\nnode_counts = 2, 2\n[time_integration.realizability.1" + policy;
    const auto within_rank = qmomkit::config::parse_cqmom_phase_space_evolution_options(within_rank_text);
    const auto within_rank_policies = qmomkit::config::parse_coordinate_realizability_policies(within_rank_text);
    assert(within_rank.ok());
    assert(within_rank_policies.ok());
    assert(within_rank.value().source_options.coordinate_realizability_policies.size() == 2);
    assert(within_rank.value().source_options.coordinate_realizability_policies[1].has_value());
    assert(within_rank_policies.value().size() == 2);
    assert(within_rank_policies.value()[1].has_value());

    // Every section is checked before the indices, as the case loaders do, so
    // a section outside the rank with an invalid field is reported for that
    // field first by every parser.
    const std::string misspelled = "[phase_space]\nnode_counts = 2, 2\n[initial]\ntype = independent_product\nnumber_density = 1.0\n"
                                   "[initial.dimension.0]\nfamily = normal\nmean = 0.0\nstandard_deviation = 1.0\n"
                                   "[initial.dimension.1]\nfamily = gamma\nshape = 2.0\nscale = 1.0\n"
                                   "[time_integration.realizability.2]\ncheck_mode = final_only\nsupport = nonnegativ\n";
    const std::string support_message = "time_integration.realizability.2.support must be";
    assert(has_message_fragment(qmomkit::config::parse_cqmom(misspelled), support_message));
    assert(has_message_fragment(qmomkit::config::parse_cqmom_phase_space_evolution_options(misspelled), support_message));
    assert(has_message_fragment(qmomkit::config::parse_coordinate_realizability_policies(misspelled), support_message));
}

void test_adaptive_cqmom_reduces_conditional_and_marginal_branches()
{
    const std::vector<double> conditional_weights{0.2, 0.3, 0.5};
    const std::vector<std::vector<double>> conditional_abscissas{{-1.0, 1.0, 1.0}, {0.0, -0.5, 0.5}};
    const auto conditional_reduction = qmomkit::config::parse_cqmom(cqmom_adaptive_text(conditional_weights, conditional_abscissas, {0, 1}));
    assert(conditional_reduction.ok());
    assert(conditional_reduction.value().qmom_options.adaptive);

    const qmomkit::CqmomResult conditional = qmomkit::compute_cqmom(conditional_reduction.value());
    assert(conditional.ok());
    assert(conditional.quadrature.adaptive_branch_counts_enabled());
    assert(conditional.quadrature.total_nodes() == 3);
    assert(std::any_of(conditional.diagnostics.begin(), conditional.diagnostics.end(), [](const qmomkit::CqmomDiagnostics& item)
                       { return item.conditioning_level == 1 && item.actual_node_count < item.requested_node_count; }));

    const auto marginal_reduction = qmomkit::config::parse_cqmom(cqmom_adaptive_text({0.5, 0.5}, {{0.0, 0.0}, {-1.0, 1.0}}, {0, 1}));
    assert(marginal_reduction.ok());

    const qmomkit::CqmomResult marginal = qmomkit::compute_cqmom(marginal_reduction.value());
    assert(marginal.ok());
    assert(marginal.quadrature.total_nodes() == 2);
    assert(std::any_of(marginal.diagnostics.begin(), marginal.diagnostics.end(), [](const qmomkit::CqmomDiagnostics& item)
                       { return item.conditioning_level == 0 && item.actual_node_count < item.requested_node_count; }));
}

std::string cqmom_diagnostic_level_text(const std::string& diagnostic_level)
{
    std::string text = R"(
[phase_space]
node_counts = 1, 1

)";
    if (!diagnostic_level.empty())
    {
        text += "[cqmom]\ndiagnostic_level = " + diagnostic_level + "\n\n";
    }
    text += R"(
[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)";
    return text;
}

void test_cqmom_diagnostic_level_parses_values()
{
    const auto omitted = qmomkit::config::parse_cqmom(cqmom_diagnostic_level_text(""));
    assert(omitted.ok());
    assert(omitted.value().diagnostic_level == qmomkit::CqmomDiagnosticLevel::none);

    const auto detailed = qmomkit::config::parse_cqmom(cqmom_diagnostic_level_text("detailed"));
    assert(detailed.ok());
    assert(detailed.value().diagnostic_level == qmomkit::CqmomDiagnosticLevel::detailed);

    const auto basic = qmomkit::config::parse_cqmom(cqmom_diagnostic_level_text("basic"));
    assert(basic.ok());
    assert(basic.value().diagnostic_level == qmomkit::CqmomDiagnosticLevel::basic);

    const auto none = qmomkit::config::parse_cqmom(cqmom_diagnostic_level_text("none"));
    assert(none.ok());
    assert(none.value().diagnostic_level == qmomkit::CqmomDiagnosticLevel::none);

    const auto invalid = qmomkit::config::parse_cqmom(cqmom_diagnostic_level_text("verbose"));
    assert(!invalid.ok());
    assert(has_failure(invalid));
    assert(has_message_fragment(invalid, "diagnostic_level"));
    assert(has_message_fragment(invalid, "detailed, basic, or none"));
}

std::string cqmom_vandermonde_solver_text(const std::string& solver, const std::string& rcond = "")
{
    std::string text = R"(
[phase_space]
node_counts = 1, 1

)";
    if (!solver.empty() || !rcond.empty())
    {
        text += "[vandermonde]\n";
        if (!solver.empty())
        {
            text += "solver = " + solver + "\n";
        }
        if (!rcond.empty())
        {
            text += "rcond = " + rcond + "\n";
        }
        text += "\n";
    }
    text += R"(
[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)";
    return text;
}

void test_cqmom_vandermonde_solver_parses_values()
{
    const auto omitted = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text(""));
    assert(omitted.ok());
    assert(omitted.value().vandermonde_solver == qmomkit::VandermondeSolver::automatic);

    const auto dense = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("dense"));
    assert(dense.ok());
    assert(dense.value().vandermonde_solver == qmomkit::VandermondeSolver::dense);

    const auto pivoted_qr = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("pivoted_qr"));
    assert(pivoted_qr.ok());
    assert(pivoted_qr.value().vandermonde_solver == qmomkit::VandermondeSolver::pivoted_qr);

    const auto svd = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("svd"));
    assert(svd.ok());
    assert(svd.value().vandermonde_solver == qmomkit::VandermondeSolver::svd);

    const auto moore_penrose = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("moore_penrose", "0.25"));
    assert(moore_penrose.ok());
    assert(moore_penrose.value().vandermonde_solver == qmomkit::VandermondeSolver::moore_penrose);
    assert(std::abs(moore_penrose.value().conditional_options.moore_penrose_rcond - 0.25) <= 1.0e-15);

    const auto bp = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("bjorck_pereyra"));
    assert(bp.ok());
    assert(bp.value().vandermonde_solver == qmomkit::VandermondeSolver::bjorck_pereyra);

    const auto automatic = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("automatic"));
    assert(automatic.ok());
    assert(automatic.value().vandermonde_solver == qmomkit::VandermondeSolver::automatic);

    const auto invalid = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("structured"));
    assert(!invalid.ok());
    assert(has_failure(invalid));
    assert(has_message_fragment(invalid, "vandermonde.solver"));
    assert(has_message_fragment(invalid, "svd"));
    assert(has_message_fragment(invalid, "pivoted_qr"));
}

void test_cqmom_vandermonde_rcond_parses_and_validates_for_all_solvers()
{
    const auto omitted = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text(""));
    assert(omitted.ok());
    assert(std::abs(omitted.value().conditional_options.moore_penrose_rcond - 1.0e-14) <= 1.0e-28);

    const auto zero = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("moore_penrose", "0"));
    assert(zero.ok());
    assert(zero.value().conditional_options.moore_penrose_rcond == 0.0);

    const auto ignored_for_dense = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("dense", "0.25"));
    assert(ignored_for_dense.ok());
    assert(std::abs(ignored_for_dense.value().conditional_options.moore_penrose_rcond - 0.25) <= 1.0e-15);

    const auto representation_neutral = qmomkit::config::parse_cqmom_prepared(cqmom_vandermonde_solver_text("moore_penrose", "0.25"));
    assert(representation_neutral.ok());
    assert(std::abs(representation_neutral.value().conditional_options().moore_penrose_rcond - 0.25) <= 1.0e-15);
    assert(std::abs(representation_neutral.value().initial_state().conditional_options().moore_penrose_rcond - 0.25) <= 1.0e-15);

    for (const std::string invalid_rcond : {"-0.1", "1", "1.1", "nan", "inf"})
    {
        const auto invalid = qmomkit::config::parse_cqmom(cqmom_vandermonde_solver_text("dense", invalid_rcond));
        assert(!invalid.ok());
        assert(has_message_fragment(invalid, "vandermonde.rcond"));
    }
}

void assert_cqmom_case_reports_vandermonde_solver(const std::string& configured_solver, const qmomkit::VandermondeSolver expected_solver)
{
    const auto parsed = qmomkit::config::parse_cqmom_prepared(cqmom_vandermonde_solver_text(configured_solver));
    assert(parsed.ok());

    const qmomkit::CqmomPreparedCase cqmom_prepared_case = parsed.value();
    assert(cqmom_prepared_case.vandermonde_solver() == expected_solver);

    const qmomkit::CqmomState state = cqmom_prepared_case.initial_state();
    assert(state.vandermonde_solver() == expected_solver);
    assert(state.vandermonde_solver() == cqmom_prepared_case.vandermonde_solver());
}

void test_cqmom_prepared_case_and_state_report_vandermonde_solver()
{
    assert_cqmom_case_reports_vandermonde_solver("", qmomkit::VandermondeSolver::automatic);
    assert_cqmom_case_reports_vandermonde_solver("dense", qmomkit::VandermondeSolver::dense);
    assert_cqmom_case_reports_vandermonde_solver("pivoted_qr", qmomkit::VandermondeSolver::pivoted_qr);
    assert_cqmom_case_reports_vandermonde_solver("svd", qmomkit::VandermondeSolver::svd);
    assert_cqmom_case_reports_vandermonde_solver("moore_penrose", qmomkit::VandermondeSolver::moore_penrose);
    assert_cqmom_case_reports_vandermonde_solver("bjorck_pereyra", qmomkit::VandermondeSolver::bjorck_pereyra);
}

void test_realizability_policy_defaults_to_disabled()
{
    const auto policy = qmomkit::config::parse_realizability_policy(qmom_text);
    assert(policy.ok());
    assert(policy.value().check_mode == qmomkit::RealizabilityCheckMode::None);

    const auto empty_section = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
)");
    assert(empty_section.ok());
    assert(empty_section.value().check_mode == qmomkit::RealizabilityCheckMode::None);
}

void test_realizability_policy_parses_check_modes()
{
    const auto none = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = none
)");
    assert(none.ok());
    assert(none.value().check_mode == qmomkit::RealizabilityCheckMode::None);

    const auto every_stage = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = every_stage
support = nonnegative
)");
    assert(every_stage.ok());
    assert(every_stage.value().check_mode == qmomkit::RealizabilityCheckMode::EveryStage);
    assert(every_stage.value().support == qmomkit::MomentSupport::nonnegative);
    assert(!every_stage.value().accept_indeterminate);

    const auto final_only = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
accept_boundary = false
accept_indeterminate = true
tolerance = 1e-10
)");
    assert(final_only.ok());
    assert(final_only.value().check_mode == qmomkit::RealizabilityCheckMode::FinalOnly);
    assert(final_only.value().support == qmomkit::MomentSupport::nonnegative);
    assert(!final_only.value().accept_boundary);
    assert(final_only.value().accept_indeterminate);
    assert_near(final_only.value().options.tolerance, 1.0e-10);
}

void test_realizability_policy_parses_support_and_bounded_interval()
{
    const auto real_line = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = real_line
)");
    assert(real_line.ok());
    assert(real_line.value().support == qmomkit::MomentSupport::real_line);

    const auto bounded = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = bounded_interval
lower = -1.0
upper = 2.0
)");
    assert(bounded.ok());
    assert(bounded.value().support == qmomkit::MomentSupport::bounded_interval);
    assert(bounded.value().interval.has_value());
    assert_near(bounded.value().interval->lower, -1.0);
    assert_near(bounded.value().interval->upper, 2.0);
}

// Only a bounded interval reads lower and upper, so either bound under another
// support, including the default one, would have no effect.
void test_realizability_bounds_without_a_bounded_interval_are_reported()
{
    const std::string message = "has no effect unless 'support = bounded_interval'";
    assert(has_message_fragment(qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
lower = 5.0
)"),
                                "Key 'time_integration.realizability.lower' " + message));
    assert(has_message_fragment(qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = real_line
upper = 1.0
)"),
                                "Key 'time_integration.realizability.upper' " + message));
    assert(has_message_fragment(qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
lower = 0.0
)"),
                                "Key 'time_integration.realizability.lower' " + message));
    assert(has_message_fragment(qmomkit::config::parse_coordinate_realizability_policies(R"(
[time_integration.realizability.1]
check_mode = final_only
support = nonnegative
upper = 1.0
)"),
                                "Key 'time_integration.realizability.1.upper' " + message));
    assert(has_message_fragment(qmomkit::config::parse_qmom_phase_space_evolution_options(std::string(qmom_text) + R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
lower = 5.0
upper = 1.0
)"),
                                "Key 'time_integration.realizability.lower' " + message));
}

void test_coordinate_realizability_policies_parse_sparse_numbered_sections()
{
    const auto real_line = qmomkit::config::parse_coordinate_realizability_policies(R"(
[time_integration.realizability.0]
check_mode = final_only
support = real_line
)");
    assert(real_line.ok());
    assert(real_line.value().size() == 1);
    assert(real_line.value()[0].has_value());
    assert(real_line.value()[0]->support == qmomkit::MomentSupport::real_line);

    const auto nonnegative = qmomkit::config::parse_coordinate_realizability_policies(R"(
[time_integration.realizability.1]
check_mode = every_stage
support = nonnegative
)");
    assert(nonnegative.ok());
    assert(nonnegative.value().size() == 2);
    assert(!nonnegative.value()[0].has_value());
    assert(nonnegative.value()[1].has_value());
    assert(nonnegative.value()[1]->support == qmomkit::MomentSupport::nonnegative);

    const auto bounded_interval = qmomkit::config::parse_coordinate_realizability_policies(R"(
[time_integration.realizability.2]
check_mode = final_only
support = bounded_interval
lower = 0.0
upper = 1.0
)");
    assert(bounded_interval.ok());
    assert(bounded_interval.value().size() == 3);
    assert(bounded_interval.value()[2].has_value());
    assert(bounded_interval.value()[2]->support == qmomkit::MomentSupport::bounded_interval);
    assert(bounded_interval.value()[2]->interval.has_value());
    assert_near(bounded_interval.value()[2]->interval->lower, 0.0);
    assert_near(bounded_interval.value()[2]->interval->upper, 1.0);

    const std::string sparse_text = R"(
[time_integration.realizability.0]
check_mode = final_only
support = real_line

[time_integration.realizability.3]
check_mode = every_stage
support = nonnegative
)";
    const auto sparse = qmomkit::config::parse_coordinate_realizability_policies(sparse_text);
    assert(sparse.ok());
    assert(sparse.value().size() == 4);
    assert(sparse.value()[0].has_value());
    assert(!sparse.value()[1].has_value());
    assert(!sparse.value()[2].has_value());
    assert(sparse.value()[3].has_value());

    const auto malformed = qmomkit::config::parse_coordinate_realizability_policies(R"(
[time_integration.realizability.3]
check_mode = final_only
support = bounded_interval
lower = 0.0
)");
    assert(!malformed.ok());
    assert(has_failure(malformed));

    // Per-coordinate policies are the CQMOM setting; a QMOM case reads the
    // unnumbered policy instead and reports a numbered one.
    const auto qmom_case_result = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[moments]
values = 1.0, 0.0

[time_integration.realizability.0]
check_mode = final_only
support = real_line
)");
    assert(!qmom_case_result.ok());
    assert(has_message_fragment(qmom_case_result, "Unknown section 'time_integration.realizability.0'"));

    // Before the checked addition, SIZE_MAX + 1 wrapped to zero before an
    // unchecked policies[SIZE_MAX] access. The bounded regression verifies
    // the configuration error without attempting the unsafe old path.
    const auto impossible_index = qmomkit::config::parse_coordinate_realizability_policies("[time_integration.realizability." +
                                                                                           std::to_string(std::numeric_limits<std::size_t>::max()) +
                                                                                           "]\ncheck_mode = final_only\nsupport = real_line\n");
    assert(!impossible_index.ok());
    assert(has_message_fragment(impossible_index, "cannot be represented"));
}

void test_quadrature_bounds_do_not_alter_coordinate_realizability_policy()
{
    const std::string first = R"(
[phase_space]
node_counts = 1, 1
support_lower = -2.0, 10.0
support_upper = 2.0, 20.0

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0

[time_integration.realizability.1]
check_mode = final_only
support = bounded_interval
lower = 0.0
upper = 1.0
tolerance = 1e-10
accept_boundary = false
accept_indeterminate = true
)";
    const std::string second = R"(
[phase_space]
node_counts = 1, 1
support_lower = -7.0, -5.0
support_upper = 7.0, 5.0

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0

[time_integration.realizability.1]
check_mode = final_only
support = bounded_interval
lower = 0.0
upper = 1.0
tolerance = 1e-10
accept_boundary = false
accept_indeterminate = true
)";

    assert(qmomkit::config::parse_cqmom_prepared(first).ok());
    assert(qmomkit::config::parse_cqmom_prepared(second).ok());
    const auto first_policies = qmomkit::config::parse_coordinate_realizability_policies(first);
    const auto second_policies = qmomkit::config::parse_coordinate_realizability_policies(second);
    assert(first_policies.ok());
    assert(second_policies.ok());
    assert(first_policies.value().size() == 2);
    assert(second_policies.value().size() == 2);
    assert(first_policies.value()[1].has_value());
    assert(second_policies.value()[1].has_value());
    assert_realizability_policies_match(*first_policies.value()[1], *second_policies.value()[1]);
    assert(first_policies.value()[1]->accept_indeterminate);
}

void test_coordinate_realizability_policy_does_not_alter_quadrature_bounds()
{
    const std::string without_policy = R"(
[phase_space]
node_counts = 1, 1
support_lower = none, 2.0
support_upper = none, 5.0

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)";
    const std::string with_policy = without_policy + R"(

[time_integration.realizability.0]
check_mode = every_stage
support = bounded_interval
lower = -1.0
upper = 1.0
)";

    const auto without_policy_cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(without_policy);
    const auto with_policy_cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(with_policy);
    assert(without_policy_cqmom_prepared_case_result.ok());
    assert(with_policy_cqmom_prepared_case_result.ok());
    const qmomkit::CqmomAbscissaBounds& expected = without_policy_cqmom_prepared_case_result.value().abscissa_bounds();
    const qmomkit::CqmomAbscissaBounds& actual = with_policy_cqmom_prepared_case_result.value().abscissa_bounds();
    assert(actual.size() == expected.size());
    for (std::size_t dimension = 0; dimension < expected.size(); ++dimension)
    {
        assert(actual[dimension].has_value() == expected[dimension].has_value());
        if (expected[dimension].has_value())
        {
            assert_near(actual[dimension]->lower, expected[dimension]->lower);
            assert_near(actual[dimension]->upper, expected[dimension]->upper);
        }
    }
}

void test_realizability_policy_rejects_invalid_values()
{
    const auto unknown_check_mode = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = accepted_step
support = nonnegative
)");
    assert(!unknown_check_mode.ok());
    assert(has_failure(unknown_check_mode));
    assert(has_message_fragment(unknown_check_mode, "check_mode"));

    const auto missing_support = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
)");
    assert(!missing_support.ok());
    assert(has_failure(missing_support));

    const auto unknown_support = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = positive
)");
    assert(!unknown_support.ok());
    assert(has_failure(unknown_support));
    assert(has_message_fragment(unknown_support, "support"));

    const auto invalid_tolerance = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
tolerance = 0.0
)");
    assert(!invalid_tolerance.ok());
    assert(has_failure(invalid_tolerance));

    const auto nonfinite_tolerance = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
tolerance = nan
)");
    assert(!nonfinite_tolerance.ok());
    assert(has_failure(nonfinite_tolerance));

    const auto malformed_bool = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
accept_boundary = yes
)");
    assert(!malformed_bool.ok());
    assert(has_failure(malformed_bool));

    const auto malformed_indeterminate = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
accept_indeterminate = 1
)");
    assert(!malformed_indeterminate.ok());
    assert(has_failure(malformed_indeterminate));
}

void test_realizability_policy_rejects_invalid_bounded_interval()
{
    const auto missing_bound = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = bounded_interval
lower = 0.0
)");
    assert(!missing_bound.ok());
    assert(has_failure(missing_bound));

    const auto invalid_interval = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = bounded_interval
lower = 2.0
upper = 1.0
)");
    assert(!invalid_interval.ok());
    assert(has_failure(invalid_interval));

    const auto nonfinite_bound = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = bounded_interval
lower = -inf
upper = 1.0
)");
    assert(!nonfinite_bound.ok());
    assert(has_failure(nonfinite_bound));
}

void test_realizability_policy_rejects_unknown_entries()
{
    const auto unknown_key = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = nonnegative
enabled = true
)");
    assert(!unknown_key.ok());
    assert(has_failure(unknown_key));

    const auto unknown_section = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability.extra]
check_mode = final_only
)");
    assert(!unknown_section.ok());
    assert(has_failure(unknown_section));

    // The tolerance is always relative to the standardized matrices, so no key
    // selects how it applies.
    const auto mode_key = qmomkit::config::parse_realizability_policy(
        "[time_integration.realizability]\ncheck_mode = final_only\nsupport = nonnegative\nrelative_tolerance = false\n");
    assert(has_message_fragment(mode_key, "Unknown key 'time_integration.realizability.relative_tolerance'"));
    const auto coordinate_mode_key = qmomkit::config::parse_coordinate_realizability_policies(
        "[time_integration.realizability.0]\ncheck_mode = final_only\nsupport = nonnegative\nrelative_tolerance = false\n");
    assert(has_message_fragment(coordinate_mode_key, "Unknown key 'time_integration.realizability.0.relative_tolerance'"));
}

void test_qmom_case_parsing_tolerates_realizability_policy_without_installing_it()
{
    const auto qmom_case_result = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[moments]
values = 1.0, 0.0

[time_integration.realizability]
check_mode = final_only
support = real_line
accept_boundary = false
accept_indeterminate = true
)");
    assert(qmom_case_result.ok());
    assert(qmom_case_result.value().moments.values() == std::vector<double>({1.0, 0.0}));

    const auto policy = qmomkit::config::parse_realizability_policy(R"(
[time_integration.realizability]
check_mode = final_only
support = real_line
)");
    assert(policy.ok());
    qmomkit::SspRk3Options options;
    options.accept =
        qmomkit::make_realizability_acceptance_predicate(policy.value(), [](const std::vector<double>& state) { return qmomkit::MomentSet(state); });
    assert(options.accept);
    assert(options.accept({1.0, 0.0, 1.0}));
}

void test_case_parsing_validates_realizability_policy_without_owning_it()
{
    const std::string runtime = R"(

[time_integration]
scheme = srcadv

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
relative_tolerance = 1.0e-7
absolute_tolerance = 1.0e-10
initial_step = 1.0e-4
max_step = 1.0e-2
min_step = 1.0e-12
max_steps = 200000

[time_integration.realizability]
check_mode = final_only
support = bounded_interval
lower = -1.0
upper = 1.0
tolerance = 1.0e-12
accept_boundary = false
)";

    const auto qmom_case_result = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(runtime));
    assert(qmom_case_result.ok());
    assert(qmom_case_result.value().node_count == 1);
    assert(qmom_case_result.value().qmom_options.adaptive);

    // The unnumbered policy is the QMOM setting; a CQMOM case reads the
    // per-coordinate policies instead and reports the unnumbered one.
    const auto cqmom_with_qmom_policy = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(runtime));
    assert(!cqmom_with_qmom_policy.ok());
    assert(has_message_fragment(cqmom_with_qmom_policy, "Unknown section 'time_integration.realizability'"));

    std::string coordinate_runtime = runtime;
    const std::string unnumbered_header = "[time_integration.realizability]";
    coordinate_runtime.replace(coordinate_runtime.find(unnumbered_header), unnumbered_header.size(), "[time_integration.realizability.0]");
    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(coordinate_runtime));
    assert(cqmom_prepared_case_result.ok());
    assert(cqmom_prepared_case_result.value().diagnostic_level() == qmomkit::CqmomDiagnosticLevel::none);

    const auto policy = qmomkit::config::parse_realizability_policy(runtime);
    assert(policy.ok());
    assert(policy.value().check_mode == qmomkit::RealizabilityCheckMode::FinalOnly);
    assert(policy.value().support == qmomkit::MomentSupport::bounded_interval);

    const auto scheme = qmomkit::config::parse_phase_space_evolution_scheme(runtime);
    assert(scheme.ok());
    assert(scheme.value() == qmomkit::PhaseSpaceEvolutionScheme::srcadv);

    const auto node_options = qmomkit::config::parse_node_advection_options(runtime);
    assert(node_options.ok());
    assert(node_options.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(node_options.value().adaptive_options.relative_tolerance, 1.0e-7);
    assert_near(node_options.value().adaptive_options.max_step, 1.0e-2);
}

// Each block has one fault. The CQMOM case reads the policy of coordinate 0,
// so its message names that section.
void test_case_parsing_rejects_invalid_realizability_policy()
{
    struct InvalidBlock
    {
        std::string block;
        // The expected message is message_start, then the section key of the
        // policy and a period, then message_end.
        std::string message_start;
        std::string message_end;
    };
    const std::vector<InvalidBlock> invalid_blocks{
        {"\n\n[time_integration.realizability]\ncheck_mode = accepted_step\nsupport = nonnegative\n", "",
         "check_mode must be none, every_stage, or final_only."},
        {"\n\n[time_integration.realizability]\ncheck_mode = final_only\nsupport = nonnegative\ntolerance = 0.0\n", "",
         "tolerance must be positive."},
        {"\n\n[time_integration.realizability]\ncheck_mode = final_only\nsupport = bounded_interval\nlower = 2.0\nupper = 1.0\n", "",
         "lower must be less than upper."},
        {"\n\n[time_integration.realizability]\ncheck_mode = final_only\n", "Missing required key '", "support'."},
        {"\n\n[time_integration.realizability]\ncheck_mode = final_only\nsupport = nonnegative\nenabled = true\n", "Unknown key '", "enabled'."},
    };
    const std::string qmom_section = "time_integration.realizability";
    const std::string cqmom_section = "time_integration.realizability.0";

    for (const InvalidBlock& invalid : invalid_blocks)
    {
        const std::string qmom_message = invalid.message_start + qmom_section + "." + invalid.message_end;
        const std::string cqmom_message = invalid.message_start + cqmom_section + "." + invalid.message_end;
        std::string cqmom_block = invalid.block;
        cqmom_block.replace(cqmom_block.find("[" + qmom_section + "]"), qmom_section.size() + 2, "[" + cqmom_section + "]");

        const auto qmom_case_result = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(invalid.block));
        assert(!qmom_case_result.ok());
        assert(has_message_fragment(qmom_case_result, qmom_message));

        const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(cqmom_block));
        assert(!cqmom_prepared_case_result.ok());
        assert(has_message_fragment(cqmom_prepared_case_result, cqmom_message));

        const auto policy = qmomkit::config::parse_realizability_policy(invalid.block);
        assert(!policy.ok());
        assert(has_message_fragment(policy, qmom_message));
    }
}

void test_phase_space_evolution_scheme_defaults_and_parses_values()
{
    const auto omitted = qmomkit::config::parse_phase_space_evolution_scheme(qmom_text);
    assert(omitted.ok());
    assert(omitted.value() == qmomkit::PhaseSpaceEvolutionScheme::strang);

    const auto strang = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
scheme = strang
)");
    assert(strang.ok());
    assert(strang.value() == qmomkit::PhaseSpaceEvolutionScheme::strang);

    const auto advsrc = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
scheme = advsrc
)");
    assert(advsrc.ok());
    assert(advsrc.value() == qmomkit::PhaseSpaceEvolutionScheme::advsrc);

    const auto srcadv = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
scheme = srcadv
)");
    assert(srcadv.ok());
    assert(srcadv.value() == qmomkit::PhaseSpaceEvolutionScheme::srcadv);
}

void test_phase_space_evolution_scheme_rejects_invalid_values()
{
    const auto invalid = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
scheme = leapfrog
)");
    assert(!invalid.ok());
    assert(has_failure(invalid));
    assert(has_message_fragment(invalid, "strang, advsrc, or srcadv"));

    for (const char* obsolete_scheme : {"cd", "dc"})
    {
        const auto obsolete =
            qmomkit::config::parse_phase_space_evolution_scheme(std::string("[time_integration]\n") + "scheme = " + obsolete_scheme + "\n");
        assert(!obsolete.ok());
        assert(has_failure(obsolete));
        assert(has_message_fragment(obsolete, "strang, advsrc, or srcadv"));
    }

    const auto unknown_time_key = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
stage_count = 3
)");
    assert(!unknown_time_key.ok());
    assert(has_failure(unknown_time_key));
}

void test_node_advection_options_defaults_and_parses_schemes()
{
    qmomkit::NodeAdvectionOptions default_options;
    assert(default_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert(default_options.adaptive_options.initial_step == qmomkit::default_adaptive_initial_step);
    assert(default_options.adaptive_options.initial_step == 1.0e-6);

    const auto omitted_options = qmomkit::config::parse_node_advection_options(qmom_text);
    assert(omitted_options.ok());
    assert(omitted_options.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(omitted_options.value().adaptive_options.relative_tolerance, default_options.adaptive_options.relative_tolerance);
    assert_near(omitted_options.value().adaptive_options.absolute_tolerance, default_options.adaptive_options.absolute_tolerance);
    assert(omitted_options.value().adaptive_options.initial_step == qmomkit::default_adaptive_initial_step);
    assert_near(omitted_options.value().adaptive_options.max_step, default_options.adaptive_options.max_step);
    assert_near(omitted_options.value().adaptive_options.min_step, default_options.adaptive_options.min_step);
    assert(omitted_options.value().adaptive_options.max_steps == default_options.adaptive_options.max_steps);

    const auto omitted = qmomkit::config::parse_node_advection_options(qmom_text);
    assert(omitted.ok());
    assert(omitted.value().scheme == qmomkit::NodeAdvectionScheme::rk23);

    const auto ssp_rk3 = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = ssp_rk3
)");
    assert(ssp_rk3.ok());
    assert(ssp_rk3.value().scheme == qmomkit::NodeAdvectionScheme::ssp_rk3);

    const auto rk23 = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk23
)");
    assert(rk23.ok());
    assert(rk23.value().scheme == qmomkit::NodeAdvectionScheme::rk23);

    const auto rk45 = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk45
)");
    assert(rk45.ok());
    assert(rk45.value().scheme == qmomkit::NodeAdvectionScheme::rk45);

    const auto alongside_phase_space_evolution_scheme = qmomkit::config::parse_node_advection_options(R"(
[time_integration]
scheme = advsrc

[time_integration.node_advection]
scheme = rk23
)");
    assert(alongside_phase_space_evolution_scheme.ok());
    assert(alongside_phase_space_evolution_scheme.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
}

void test_node_advection_options_parse_rk23_controls()
{
    const auto parsed = qmomkit::config::parse_node_advection_options(R"(
[time_integration]
scheme = advsrc

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
relative_tolerance = 1.0e-8
absolute_tolerance = 1.0e-11
initial_step = 0.02
max_step = 0.04
min_step = 0.001
max_steps = 123
)");
    assert(parsed.ok());
    assert(parsed.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(parsed.value().adaptive_options.relative_tolerance, 1.0e-8);
    assert_near(parsed.value().adaptive_options.absolute_tolerance, 1.0e-11);
    assert_near(parsed.value().adaptive_options.initial_step, 0.02);
    assert_near(parsed.value().adaptive_options.max_step, 0.04);
    assert_near(parsed.value().adaptive_options.min_step, 0.001);
    assert(parsed.value().adaptive_options.max_steps == 123);

    const auto rk45 = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk45

[time_integration.node_advection.adaptive]
initial_step = 0.025
)");
    assert(rk45.ok());
    assert(rk45.value().scheme == qmomkit::NodeAdvectionScheme::rk45);
    assert_near(rk45.value().adaptive_options.initial_step, 0.025);

    const auto rk23_without_initial_step = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk23
)");
    assert(rk23_without_initial_step.ok());
    assert(rk23_without_initial_step.value().adaptive_options.initial_step == qmomkit::default_adaptive_initial_step);

    const auto rk45_without_initial_step = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk45
)");
    assert(rk45_without_initial_step.ok());
    assert(rk45_without_initial_step.value().adaptive_options.initial_step == qmomkit::default_adaptive_initial_step);

    const auto ssp_without_adaptive_step = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = ssp_rk3
)");
    assert(ssp_without_adaptive_step.ok());
    assert(ssp_without_adaptive_step.value().scheme == qmomkit::NodeAdvectionScheme::ssp_rk3);
    assert(ssp_without_adaptive_step.value().adaptive_options.initial_step == qmomkit::default_adaptive_initial_step);

    const auto scheme_only = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
max_step = 0.1
)");
    assert(scheme_only.ok());
    assert(scheme_only.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
}

void test_node_advection_options_reject_invalid_scheme_values()
{
    const auto invalid = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = rk4
)");
    assert(!invalid.ok());
    assert(has_failure(invalid));
    assert(has_message_fragment(invalid, "rk23, rk45, or ssp_rk3"));

    const auto unknown_time_key = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
stage_count = 3
)");
    assert(!unknown_time_key.ok());
    assert(has_failure(unknown_time_key));

    const auto obsolete_scheme = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection]
scheme = adaptive_rk23
)");
    assert(!obsolete_scheme.ok());
    assert(has_failure(obsolete_scheme));

    const auto obsolete_subsection = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.rk23]
initial_step = 0.01
)");
    assert(!obsolete_subsection.ok());
    assert(has_failure(obsolete_subsection));
}

void test_node_advection_options_reject_invalid_rk23_controls()
{
    const auto zero_relative = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
relative_tolerance = 0.0
)");
    assert(!zero_relative.ok());
    assert(has_failure(zero_relative));
    assert(has_message_fragment(zero_relative, "relative_tolerance"));
    assert(has_message_fragment(zero_relative, "positive finite"));

    const auto nonfinite_absolute = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
absolute_tolerance = nan
)");
    assert(!nonfinite_absolute.ok());
    assert(has_failure(nonfinite_absolute));
    assert(has_message_fragment(nonfinite_absolute, "absolute_tolerance"));

    const auto zero_initial_step = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
initial_step = 0.0
)");
    assert(!zero_initial_step.ok());
    assert(has_failure(zero_initial_step));
    assert(has_message_fragment(zero_initial_step, "initial_step"));

    for (const std::string invalid_value : {"-0.1", "nan", "inf", "-inf"})
    {
        const auto invalid_initial_step =
            qmomkit::config::parse_node_advection_options("[time_integration.node_advection.adaptive]\ninitial_step = " + invalid_value + "\n");
        assert(!invalid_initial_step.ok());
        assert(has_failure(invalid_initial_step));
        assert(has_message_fragment(invalid_initial_step, "initial_step"));
    }

    const auto zero_max_steps = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
max_steps = 0
)");
    assert(!zero_max_steps.ok());
    assert(has_failure(zero_max_steps));
    assert(has_message_fragment(zero_max_steps, "max_steps"));

    const auto min_exceeds_max = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
min_step = 0.2
max_step = 0.1
)");
    assert(!min_exceeds_max.ok());
    assert(has_failure(min_exceeds_max));
    assert(has_message_fragment(min_exceeds_max, "min_step must not exceed max_step"));

    const auto unknown_rk23_key = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
growth_limit = 2.0
)");
    assert(!unknown_rk23_key.ok());
    assert(has_failure(unknown_rk23_key));
}

void test_removed_cqmom_source_policy_section_is_unknown()
{
    const std::string removed_key = std::string("[time_integration.cqmom]\nsource_node_count_") + "evolution = preserve_active_" + "counts\n";
    const std::string message = "Unknown section 'time_integration.cqmom'.";
    const auto qmom = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(removed_key));
    assert(!qmom.ok());
    assert(has_message_fragment(qmom, message));

    const auto cqmom = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(removed_key));
    assert(!cqmom.ok());
    assert(has_message_fragment(cqmom, message));

    const auto phase_space_evolution_options = qmomkit::config::parse_cqmom_phase_space_evolution_options(removed_key);
    assert(!phase_space_evolution_options.ok());
    assert(has_message_fragment(phase_space_evolution_options, message));
}

void test_phase_space_evolution_options_loaders_parse_defaults_explicit_values_and_callbacks()
{
    const auto qmom_defaults = qmomkit::config::parse_qmom_phase_space_evolution_options("");
    assert(qmom_defaults.ok());
    assert(qmom_defaults.value().scheme == qmomkit::PhaseSpaceEvolutionScheme::strang);
    assert(qmom_defaults.value().node_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert(qmom_defaults.value().realizability_policy.check_mode == qmomkit::RealizabilityCheckMode::None);
    assert(!qmom_defaults.value().source_options.ssp_rk3_options.accept);
    assert(!qmom_defaults.value().source_options.ssp_rk3_options.stage_accept);

    const std::string qmom_runtime = R"(
[qmom]
adaptive = true

[time_integration]
scheme = srcadv

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
relative_tolerance = 1.0e-7
max_step = 0.05

[time_integration.realizability]
check_mode = final_only
support = nonnegative
)";
    const auto qmom_options = qmomkit::config::parse_qmom_phase_space_evolution_options(qmom_runtime);
    assert(qmom_options.ok());
    assert(qmom_options.value().scheme == qmomkit::PhaseSpaceEvolutionScheme::srcadv);
    assert(qmom_options.value().node_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(qmom_options.value().node_options.adaptive_options.relative_tolerance, 1.0e-7);
    assert_near(qmom_options.value().node_options.adaptive_options.max_step, 0.05);
    assert(qmom_options.value().realizability_policy.check_mode == qmomkit::RealizabilityCheckMode::FinalOnly);
    assert(qmom_options.value().realizability_policy.support == qmomkit::MomentSupport::nonnegative);
    assert(!qmom_options.value().source_options.ssp_rk3_options.accept);
    assert(!qmom_options.value().source_options.ssp_rk3_options.stage_accept);

    const auto cqmom_defaults = qmomkit::config::parse_cqmom_phase_space_evolution_options("");
    assert(cqmom_defaults.ok());
    assert(cqmom_defaults.value().scheme == qmomkit::PhaseSpaceEvolutionScheme::strang);
    assert(cqmom_defaults.value().node_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert(!cqmom_defaults.value().source_options.ssp_rk3_options.accept);
    assert(!cqmom_defaults.value().source_options.ssp_rk3_options.stage_accept);

    const std::string cqmom_runtime = R"(
[time_integration]
scheme = advsrc

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
absolute_tolerance = 1.0e-12
max_step = 0.025

[time_integration.realizability.1]
check_mode = every_stage
support = nonnegative
)";
    const auto cqmom_options = qmomkit::config::parse_cqmom_phase_space_evolution_options(cqmom_runtime);
    assert(cqmom_options.ok());
    assert(cqmom_options.value().scheme == qmomkit::PhaseSpaceEvolutionScheme::advsrc);
    assert(cqmom_options.value().node_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(cqmom_options.value().node_options.adaptive_options.absolute_tolerance, 1.0e-12);
    assert_near(cqmom_options.value().node_options.adaptive_options.max_step, 0.025);
    assert(!cqmom_options.value().source_options.ssp_rk3_options.accept);
    assert(!cqmom_options.value().source_options.ssp_rk3_options.stage_accept);
    assert(cqmom_options.value().source_options.coordinate_realizability_policies.size() == 2);
    assert(!cqmom_options.value().source_options.coordinate_realizability_policies[0].has_value());
    assert(cqmom_options.value().source_options.coordinate_realizability_policies[1].has_value());
    assert(cqmom_options.value().source_options.coordinate_realizability_policies[1]->check_mode == qmomkit::RealizabilityCheckMode::EveryStage);
    assert(cqmom_options.value().source_options.coordinate_realizability_policies[1]->support == qmomkit::MomentSupport::nonnegative);

    const std::filesystem::path filename = std::filesystem::temp_directory_path() / "qmomkit_phase_space_evolution_options_configuration_test.qmom";
    {
        std::ofstream output(filename);
        output << cqmom_runtime;
    }
    const auto loaded = qmomkit::config::load_cqmom_phase_space_evolution_options(filename);
    assert(loaded.ok());
    assert(loaded.value().scheme == cqmom_options.value().scheme);
    assert(loaded.value().node_options.scheme == cqmom_options.value().node_options.scheme);
    assert_near(loaded.value().node_options.adaptive_options.max_step, cqmom_options.value().node_options.adaptive_options.max_step);

    {
        std::ofstream output(filename);
        output << qmom_runtime;
    }
    const auto loaded_qmom = qmomkit::config::load_qmom_phase_space_evolution_options(filename);
    assert(loaded_qmom.ok());
    assert(loaded_qmom.value().scheme == qmom_options.value().scheme);
    assert(loaded_qmom.value().node_options.scheme == qmom_options.value().node_options.scheme);
    std::filesystem::remove(filename);
}

void test_phase_space_evolution_options_loaders_reject_invalid_values()
{
    const auto invalid_scheme = qmomkit::config::parse_qmom_phase_space_evolution_options(R"(
[time_integration]
scheme = leapfrog
)");
    assert(!invalid_scheme.ok());
    assert(has_failure(invalid_scheme));

    const auto invalid_qmom = qmomkit::config::parse_qmom_phase_space_evolution_options(R"(
[qmom]
adaptive = sometimes
)");
    assert(!invalid_qmom.ok());
    assert(has_failure(invalid_qmom));
    assert(has_message_fragment(invalid_qmom, "qmom.adaptive"));

    const auto unknown_qmom = qmomkit::config::parse_qmom_phase_space_evolution_options(R"(
[qmom]
diagnostics = true
)");
    assert(!unknown_qmom.ok());
    assert(has_failure(unknown_qmom));

    const auto invalid_node = qmomkit::config::parse_cqmom_phase_space_evolution_options(R"(
[time_integration.node_advection.adaptive]
relative_tolerance = 0.0
)");
    assert(!invalid_node.ok());
    assert(has_failure(invalid_node));

    const auto removed_source_count = qmomkit::config::parse_cqmom_phase_space_evolution_options(
        std::string("[time_integration.cqmom]\nsource_node_count_") + "evolution = freeze\n");
    assert(!removed_source_count.ok());
    assert(has_failure(removed_source_count));
}

void test_cqmom_phase_space_evolution_options_loader_result_drives_phase_space_evolution_path()
{
    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(""));
    assert(cqmom_prepared_case_result.ok());

    const auto configured_options = qmomkit::config::parse_cqmom_phase_space_evolution_options(R"(
[time_integration]
scheme = advsrc

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
relative_tolerance = 1.0e-10
absolute_tolerance = 1.0e-12
initial_step = 0.02
max_step = 0.02

)");
    assert(configured_options.ok());

    const qmomkit::PhaseSpaceVelocity velocity =
        qmomkit::make_phase_space_velocity([](double, const std::vector<double>& xi) { return std::vector<double>(xi.size(), 0.25); });
    const auto source = [](double, const qmomkit::CqmomSourceContext& context)
    { return qmomkit::CqmomMomentRate{std::vector<double>(context.size(), 0.0)}; };

    const qmomkit::CqmomPhaseSpaceEvolutionResult phase_space_evolved = qmomkit::advance_cqmom_phase_space(
        cqmom_prepared_case_result.value().initial_state(), 0.0, 0.1, velocity, source, configured_options.value());
    assert(phase_space_evolved.ok());
    assert(phase_space_evolved.diagnostics.scheme == qmomkit::PhaseSpaceEvolutionScheme::advsrc);
    assert(phase_space_evolved.diagnostics.first_advection_diagnostics.scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert(phase_space_evolved.diagnostics.first_advection_diagnostics.adaptive_status == qmomkit::AdaptiveRkStatus::success);
}

void test_output_options_default_to_disabled()
{
    const auto options = qmomkit::config::parse_output_options(qmom_text);
    assert(options.ok());
    assert(options.value().directory == std::filesystem::path("."));
    assert(!options.value().write_moments);
    assert(!options.value().write_quadrature);
    assert(!options.value().interval.has_value());
    assert(options.value().generalized_moment_orders.empty());

    const auto empty_section = qmomkit::config::parse_output_options(R"(
[output]
)");
    assert(empty_section.ok());
    assert(empty_section.value().directory == std::filesystem::path("."));
    assert(!empty_section.value().write_moments);
    assert(!empty_section.value().write_quadrature);
    assert(!empty_section.value().interval.has_value());
    assert(empty_section.value().generalized_moment_orders.empty());
}

void test_output_options_parse_enabled_fields()
{
    const auto moments = qmomkit::config::parse_output_options(R"(
[output]
write_moments = true
)");
    assert(moments.ok());
    assert(moments.value().write_moments);
    assert(!moments.value().write_quadrature);

    const auto quadrature = qmomkit::config::parse_output_options(R"(
[output]
write_quadrature = true
)");
    assert(quadrature.ok());
    assert(!quadrature.value().write_moments);
    assert(quadrature.value().write_quadrature);

    const auto all_fields = qmomkit::config::parse_output_options(R"(
[output]
directory = output
write_moments = true
write_quadrature = false
interval = 0.1
generalized_moments = 0.5, 0 | 1, 1.5 | 2, 0
)");
    assert(all_fields.ok());
    assert(all_fields.value().directory == std::filesystem::path("output"));
    assert(all_fields.value().write_moments);
    assert(!all_fields.value().write_quadrature);
    assert(all_fields.value().interval.has_value());
    assert_near(*all_fields.value().interval, 0.1);
    assert((all_fields.value().generalized_moment_orders == std::vector<std::vector<double>>{{0.5, 0.0}, {1.0, 1.5}, {2.0, 0.0}}));

    const auto one_dimensional = qmomkit::config::parse_output_options(R"(
[output]
generalized_moments = 0.5 | 2 | 1.5
)");
    assert(one_dimensional.ok());
    assert((one_dimensional.value().generalized_moment_orders == std::vector<std::vector<double>>{{0.5}, {2.0}, {1.5}}));
}

void test_output_options_reject_invalid_values()
{
    const auto zero_interval = qmomkit::config::parse_output_options(R"(
[output]
interval = 0.0
)");
    assert(!zero_interval.ok());
    assert(has_failure(zero_interval));
    assert(has_message_fragment(zero_interval, "interval"));

    const auto nonfinite_interval = qmomkit::config::parse_output_options(R"(
[output]
interval = nan
)");
    assert(!nonfinite_interval.ok());
    assert(has_failure(nonfinite_interval));

    const auto malformed_bool = qmomkit::config::parse_output_options(R"(
[output]
write_moments = yes
)");
    assert(!malformed_bool.ok());
    assert(has_failure(malformed_bool));
    assert(has_message_fragment(malformed_bool, "write_moments"));

    const auto unknown_key = qmomkit::config::parse_output_options(R"(
[output]
write_nodes = true
)");
    assert(!unknown_key.ok());
    assert(has_failure(unknown_key));

    const auto unknown_section = qmomkit::config::parse_output_options(R"(
[output.moments]
M[0] = true
)");
    assert(!unknown_section.ok());
    assert(has_failure(unknown_section));

    const auto empty_directory = qmomkit::config::parse_output_options(R"(
[output]
directory =
)");
    assert(!empty_directory.ok());
    assert(has_failure(empty_directory));
    assert(has_message_fragment(empty_directory, "must not be empty"));

    const auto invalid_syntax = qmomkit::config::parse_output_options(R"(
[output]
directory
)");
    assert(!invalid_syntax.ok());
    assert(has_failure(invalid_syntax));

    const auto negative_order = qmomkit::config::parse_output_options(R"(
[output]
generalized_moments = 1, -0.5
)");
    assert(!negative_order.ok());
    assert(has_message_fragment(negative_order, "generalized_moments"));

    const auto nonfinite_order = qmomkit::config::parse_output_options(R"(
[output]
generalized_moments = 1, nan
)");
    assert(!nonfinite_order.ok());
    assert(has_message_fragment(nonfinite_order, "generalized_moments"));

    const auto empty_order = qmomkit::config::parse_output_options(R"(
[output]
    generalized_moments =
)");
    assert(!empty_order.ok());
    assert(has_failure(empty_order));
}

void test_qmom_case_parsing_tolerates_scheme()
{
    const auto qmom = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[time_integration]
scheme = srcadv

[time_integration.node_advection]
scheme = ssp_rk3

[time_integration.node_advection.adaptive]
max_step = 0.1

[moments]
values = 1.0, 0.0
)");
    assert(qmom.ok());

    const auto cqmom = qmomkit::config::parse_cqmom(R"(
[phase_space]
node_counts = 1, 1

[time_integration]
scheme = advsrc

[time_integration.node_advection]
scheme = rk23

[time_integration.node_advection.adaptive]
relative_tolerance = 1.0e-8
absolute_tolerance = 1.0e-10

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)");
    assert(cqmom.ok());

    const auto invalid = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[time_integration]
scheme = invalid

[moments]
values = 1.0, 0.0
)");
    assert(!invalid.ok());
    assert(has_failure(invalid));

    const auto invalid_node_advection = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[time_integration.node_advection]
scheme = rk4

[moments]
values = 1.0, 0.0
)");
    assert(!invalid_node_advection.ok());
    assert(has_failure(invalid_node_advection));
}

void test_case_parsing_rejects_invalid_runtime_phase_space_evolution_settings()
{
    const std::vector<std::string> invalid_shared_blocks = {{
        R"(

[time_integration]
scheme = invalid
)",
        R"(

[time_integration.node_advection]
scheme = rk4
)",
        R"(

[time_integration.node_advection.adaptive]
relative_tolerance = 0.0
)",
        R"(

[time_integration.node_advection.adaptive]
min_step = 2.0
max_step = 1.0
)",
        R"(

[time_integration.node_advection.adaptive]
relative_tolerence = 1.0e-7
)",
    }};

    for (const auto& block : invalid_shared_blocks)
    {
        const auto qmom_case_result = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(block));
        assert(!qmom_case_result.ok());
        assert(has_failure(qmom_case_result));

        const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(block));
        assert(!cqmom_prepared_case_result.ok());
        assert(has_failure(cqmom_prepared_case_result));
    }

    const auto invalid_scheme = qmomkit::config::parse_phase_space_evolution_scheme(R"(
[time_integration]
scheme = invalid
)");
    assert(!invalid_scheme.ok());
    assert(has_failure(invalid_scheme));

    const auto invalid_node_options = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
min_step = 2.0
max_step = 1.0
)");
    assert(!invalid_node_options.ok());
    assert(has_failure(invalid_node_options));

    const auto unknown_node_key = qmomkit::config::parse_node_advection_options(R"(
[time_integration.node_advection.adaptive]
relative_tolerence = 1.0e-7
)");
    assert(!unknown_node_key.ok());
    assert(has_failure(unknown_node_key));

    const std::string source_policy = std::string("\n[time_integration.cqmom]\nsource_node_count_") + "evolution = freeze\n";
    const auto qmom_case_result = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(source_policy));
    assert(!qmom_case_result.ok());
    assert(has_failure(qmom_case_result));

    const auto cqmom_prepared_case_result = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(source_policy));
    assert(!cqmom_prepared_case_result.ok());
    assert(has_failure(cqmom_prepared_case_result));
}

void test_qmom_case_parsing_tolerates_output_options_without_installing_them()
{
    const auto qmom = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[output]
directory = output
write_moments = true
write_quadrature = true
interval = 0.1

[moments]
values = 1.0, 0.0
)");
    assert(qmom.ok());
    assert(qmom.value().moments.values() == std::vector<double>({1.0, 0.0}));

    const auto cqmom = qmomkit::config::parse_cqmom(R"(
[phase_space]
node_counts = 1, 1

[output]
directory = output
write_moments = true

[moments]
extents = 2, 2
M[0,0] = 1.0
M[0,1] = 0.0
M[1,0] = 0.0
M[1,1] = 0.0
)");
    assert(cqmom.ok());

    const auto options = qmomkit::config::parse_output_options(R"(
[output]
directory = output
write_moments = true
write_quadrature = true
interval = 0.1
)");
    assert(options.ok());
    assert(options.value().write_moments);
    assert(options.value().write_quadrature);
}

void test_duplicate_and_missing_entries()
{
    const auto duplicate_key =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[qmom]\nadaptive=false\nadaptive=false\n[moments]\nvalues=1,0\n");
    assert(!duplicate_key.ok());
    assert(has_failure(duplicate_key));

    const auto duplicate_moment =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[moments]\nextents=2,2\nM[0,0]=1\nM[0,0]=1\nM[0,1]=0\nM[1,0]=0\nM[1,1]=0\n");
    assert(!duplicate_moment.ok());
    assert(has_failure(duplicate_moment));

    const auto missing_moment = qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[moments]\nextents=2,2\nM[0,0]=1\n");
    assert(!missing_moment.ok());
    assert(has_failure(missing_moment));

    // A complete normal distribution without its type: defaulting the type
    // to distribution would load it.
    const auto missing_initial_type =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\nfamily=normal\nmaximum_order=1\nmean=0\nstandard_deviation=1\n");
    assert(!missing_initial_type.ok());
    assert(has_message_fragment(
        missing_initial_type,
        "QMOM configuration requires either '[moments] values', '[initial] type = distribution', or '[initial] type = mixture'."));

    // The node_counts entry (settings-phase validation) is well-formed here, so
    // only the initial-condition phase detects this error. Pinning the exact
    // source line guards against a future change accidentally handing that
    // phase a stale or unrelated ParsedFile instead of the one derived from
    // this text: a wrong-object substitution could keep the message text but
    // would very likely corrupt or zero out the reported line number.
    const auto invalid_initial_type = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=bogus\n");
    assert(!invalid_initial_type.ok());
    assert(has_message_fragment(invalid_initial_type, "<string>:4: Only '[initial] type = distribution' and '[initial] type = mixture'"));

    const auto missing_family = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nmaximum_order=1\n");
    assert(!missing_family.ok());
    assert(has_failure(missing_family));

    const auto missing_parameter =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily=normal\nmaximum_order=1\nmean=0\n");
    assert(!missing_parameter.ok());
    assert(has_failure(missing_parameter));

    const auto omitted_maximum_order =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily=gamma\nshape=1\nscale=2\n");
    assert(omitted_maximum_order.ok());
    assert(omitted_maximum_order.value().moments.size() == 2);

    const auto missing_mixture_components = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n");
    assert(!missing_mixture_components.ok());
    assert(has_failure(missing_mixture_components));

    const auto missing_component_family = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                                                      "[initial.mixture.component.0]\nnumber_density=1\n");
    assert(!missing_component_family.ok());
    assert(has_failure(missing_component_family));

    const auto missing_component_density = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                                                       "[initial.mixture.component.0]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!missing_component_density.ok());
    assert(has_failure(missing_component_density));

    // A complete independent product without its type.
    const auto missing_cqmom_initial_type =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=normal\nmean=0\nstandard_deviation=1\n");
    assert(!missing_cqmom_initial_type.ok());
    assert(
        has_message_fragment(missing_cqmom_initial_type,
                             "CQMOM configuration requires either explicit '[moments]' tensor entries or '[initial] type = independent_product'."));

    // Same rationale as invalid_initial_type above, exercised through the
    // shared ParsedFile path used by parse_cqmom/parse_cqmom/parse_cqmom_prepared.
    const auto invalid_cqmom_initial_type = qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=bogus\n");
    assert(!invalid_cqmom_initial_type.ok());
    assert(has_message_fragment(invalid_cqmom_initial_type, "<string>:4: Only '[initial] type = independent_product' is supported"));

    const auto missing_product_dimensions =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n");
    assert(!missing_product_dimensions.ok());
    assert(has_failure(missing_product_dimensions));

    const auto missing_product_family =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nmean=0\nstandard_deviation=1\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!missing_product_family.ok());
    assert(has_failure(missing_product_family));
}

void test_malformed_nonfinite_invalid_order_and_unknown_key()
{
    const auto malformed = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=two\n[moments]\nvalues=1,0\n", "malformed");
    assert(!malformed.ok());
    assert(has_failure(malformed));
    assert(has_message_fragment(malformed, "malformed:2"));

    const auto empty_section_name = qmomkit::config::parse_qmom("[]\nnode_counts=1\n[moments]\nvalues=1,0\n", "empty-section-name");
    assert(!empty_section_name.ok());
    assert(has_failure(empty_section_name));
    assert(has_message_fragment(empty_section_name, "Malformed section header."));
    assert(has_message_fragment(empty_section_name, "empty-section-name:1"));

    const auto nonfinite = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[moments]\nvalues=1,nan\n");
    assert(!nonfinite.ok());
    assert(has_failure(nonfinite));

    const auto malformed_adaptive = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[qmom]\nadaptive=yes\n[moments]\nvalues=1,0\n");
    assert(!malformed_adaptive.ok());
    assert(has_failure(malformed_adaptive));

    const auto invalid_order = qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\nconditioning_order=0,0\n[moments]\nextents=2,2\n"
                                                            "M[0,0]=1\nM[0,1]=1\nM[1,0]=1\nM[1,1]=1\n");
    assert(!invalid_order.ok());
    assert(has_failure(invalid_order));

    const auto cqmom_initial_section =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[moments]\nextents=2,2\nM[0,0]=1\nM[0,1]=0\nM[1,0]=0\nM[1,1]=0\n[initial]\n");
    assert(cqmom_initial_section.ok());

    const auto unknown = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\nmystery=4\n[moments]\nvalues=1,0\n");
    assert(!unknown.ok());
    assert(has_failure(unknown));

    const auto unsupported_initial_type = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=independent_product\n");
    assert(!unsupported_initial_type.ok());
    assert(has_message_fragment(
        unsupported_initial_type,
        "<string>:4: Only '[initial] type = distribution' and '[initial] type = mixture' are supported for QMOM initialization."));

    const auto unsupported_family =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily=poisson\nmaximum_order=1\n");
    assert(!unsupported_family.ok());
    assert(has_failure(unsupported_family));

    const auto invalid_density = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily="
                                                             "normal\nnumber_density=-1\nmaximum_order=1\nmean=0\nstandard_deviation=1\n");
    assert(!invalid_density.ok());
    assert(has_failure(invalid_density));

    const auto nonfinite_density = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily="
                                                               "normal\nnumber_density=nan\nmaximum_order=1\nmean=0\nstandard_deviation=1\n");
    assert(!nonfinite_density.ok());
    assert(has_failure(nonfinite_density));

    const auto invalid_maximum_order = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily="
                                                                   "normal\nmaximum_order=one\nmean=0\nstandard_deviation=1\n");
    assert(!invalid_maximum_order.ok());
    assert(has_failure(invalid_maximum_order));

    const auto invalid_mixture_maximum_order =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=one\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=1\nshape=1\nscale=2\n");
    assert(!invalid_mixture_maximum_order.ok());
    assert(has_failure(invalid_mixture_maximum_order));

    const auto invalid_distribution_parameter = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily="
                                                                            "normal\nmaximum_order=1\nmean=0\nstandard_deviation=0\n");
    assert(!invalid_distribution_parameter.ok());
    assert(has_failure(invalid_distribution_parameter));

    const auto invalid_component_density =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=-1\nshape=1\nscale=2\n");
    assert(!invalid_component_density.ok());
    assert(has_failure(invalid_component_density));

    const auto nonfinite_component_density =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=nan\nshape=1\nscale=2\n");
    assert(!nonfinite_component_density.ok());
    assert(has_failure(nonfinite_component_density));

    const auto invalid_component_parameter =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=1\nshape=0\nscale=2\n");
    assert(!invalid_component_parameter.ok());
    assert(has_failure(invalid_component_parameter));
    assert(has_message_fragment(invalid_component_parameter, "Component index: 0"));

    const auto invalid_second_component_parameter =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=1\nshape=1\nscale=2\n"
                                    "[initial.mixture.component.1]\nfamily=normal\nnumber_density=1\nmean=0\nstandard_deviation=0\n");
    assert(!invalid_second_component_parameter.ok());
    assert(has_failure(invalid_second_component_parameter));
    assert(has_message_fragment(invalid_second_component_parameter, "Component index: 1"));

    const auto all_zero_mixture = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                                              "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=0\nshape=1\nscale=2\n");
    assert(!all_zero_mixture.ok());
    assert(has_failure(all_zero_mixture));

    const auto noncontiguous_mixture =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.1]\nfamily=gamma\nnumber_density=1\nshape=1\nscale=2\n");
    assert(!noncontiguous_mixture.ok());
    assert(has_failure(noncontiguous_mixture));

    const auto unknown_component_key =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                    "[initial.mixture.component.0]\nfamily=gamma\nnumber_density=1\nshape=1\nscale=2\nweight_fraction=0.5\n");
    assert(!unknown_component_key.ok());
    assert(has_failure(unknown_component_key));

    const auto component_with_distribution_type =
        qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=distribution\nfamily=normal\nmaximum_order=1\nmean=0\n"
                                    "standard_deviation=1\n[initial.mixture.component.0]\nfamily=gamma\nnumber_density=1\nshape=1\nscale=2\n");
    assert(!component_with_distribution_type.ok());
    assert(has_failure(component_with_distribution_type));

    const auto unsupported_cqmom_initial_type =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=distribution\nmaximum_order=1\nfamily=normal\nmean=0\n"
                                     "standard_deviation=1\n");
    assert(!unsupported_cqmom_initial_type.ok());
    assert(has_failure(unsupported_cqmom_initial_type));

    const auto invalid_product_order =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=one\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!invalid_product_order.ok());
    assert(has_failure(invalid_product_order));

    const auto product_tensor_size_overflow =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\n"
                                     "maximum_orders=4294967295,4294967295\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!product_tensor_size_overflow.ok());
    assert(has_failure(product_tensor_size_overflow));
    assert(
        has_message_fragment(product_tensor_size_overflow,
                             "The full tensor of raw moments given by initial.maximum_orders is too large: the product of its extents overflows."));

    const auto invalid_product_density =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=-1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!invalid_product_density.ok());
    assert(has_failure(invalid_product_density));

    const auto noncontiguous_product_dimensions =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!noncontiguous_product_dimensions.ok());
    assert(has_failure(noncontiguous_product_dimensions));

    const auto extra_product_dimension =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=normal\nmean=0\nstandard_deviation=1\n"
                                     "[initial.dimension.2]\nfamily=beta\nalpha=1\nbeta=2\n");
    assert(!extra_product_dimension.ok());
    assert(has_failure(extra_product_dimension));

    // Non-overlapping keys and a complete second dimension leave the repeated
    // section as the only fault, as for the mixture component below.
    const auto duplicate_product_dimension =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\n"
                                     "[initial.dimension.0]\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=normal\nmean=0\nstandard_deviation=1\n");
    assert(!duplicate_product_dimension.ok());
    assert(has_message_fragment(duplicate_product_dimension, "Duplicate section 'initial.dimension.0'."));

    // Non-overlapping keys across the two blocks isolate the duplicate-section check
    // itself; identical keys would instead (also correctly) fail via the separate
    // duplicate-key check, without exercising the section-level detection.
    const auto duplicate_mixture_component = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1\n[initial]\ntype=mixture\nmaximum_order=1\n"
                                                                         "[initial.mixture.component.0]\nfamily=gamma\n"
                                                                         "[initial.mixture.component.0]\nnumber_density=1\nshape=1\nscale=2\n");
    assert(!duplicate_mixture_component.ok());
    assert(has_failure(duplicate_mixture_component));
    assert(has_message_fragment(duplicate_mixture_component, "Duplicate section 'initial.mixture.component.0'."));

    const auto invalid_marginal_parameter =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=0\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!invalid_marginal_parameter.ok());
    assert(has_failure(invalid_marginal_parameter));

    const auto product_dimension_mismatch =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=normal\nmean=0\nstandard_deviation=1\n");
    assert(!product_dimension_mismatch.ok());
    assert(has_message_fragment(product_dimension_mismatch, "initial.maximum_orders must contain one entry per phase-space dimension."));

    const auto product_rejects_marginal_density =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1,1\n[initial]\ntype=independent_product\nnumber_density=1\nmaximum_orders=1,1\n"
                                     "[initial.dimension.0]\nfamily=gamma\nnumber_density=2\nshape=1\nscale=2\n"
                                     "[initial.dimension.1]\nfamily=gamma\nshape=1\nscale=2\n");
    assert(!product_rejects_marginal_density.ok());
    assert(has_failure(product_rejects_marginal_density));
}

void test_explicit_moments_take_precedence_over_initial_distribution()
{
    const auto configured = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[initial]
type = distribution
family = normal
number_density = -1.0
maximum_order = 3
mean = 0.0
standard_deviation = 0.0
)");
    assert(configured.ok());
    assert(configured.value().moments.values() == std::vector<double>({3.0, 1.0, 2.0, 4.0}));

    const auto initial = qmomkit::config::parse_qmom_initial_condition(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[initial]
type = mixture
)");
    assert(initial.ok());
    const auto moments = qmomkit::config::initialize_qmom_moments(initial.value());
    assert(moments.ok());
    assert(moments.value().values() == std::vector<double>({3.0, 1.0, 2.0, 4.0}));

    const auto mixture = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[initial]
type = mixture
maximum_order = 3

[initial.mixture.component.0]
family = gamma
number_density = -1.0
shape = 0.0
scale = 0.0
)");
    assert(mixture.ok());
    assert(mixture.value().moments.values() == std::vector<double>({3.0, 1.0, 2.0, 4.0}));

    const auto unknown_initial_key = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[initial]
type = mixture
maximum_order = 3
weight_fraction = 0.5
)");
    assert(unknown_initial_key.ok());
    assert(unknown_initial_key.value().moments.values() == std::vector<double>({3.0, 1.0, 2.0, 4.0}));

    const auto malformed_ignored_component_section = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[initial.mixture.component.alpha]
family = gamma
number_density = -1.0
weight_fraction = 0.5
)");
    assert(malformed_ignored_component_section.ok());
    assert(malformed_ignored_component_section.value().moments.values() == std::vector<double>({3.0, 1.0, 2.0, 4.0}));

    const auto unrelated_unknown_section = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 2

[moments]
values = 3.0, 1.0, 2.0, 4.0

[unrelated]
value = 1
)");
    assert(!unrelated_unknown_section.ok());
    assert(has_failure(unrelated_unknown_section));

    const auto cqmom = qmomkit::config::parse_cqmom(R"(
[phase_space]
node_counts = 1, 1

[moments]
extents = 2, 2
M[0,0] = 3.0
M[0,1] = 1.0
M[1,0] = 2.0
M[1,1] = 4.0

[initial]
type = independent_product
number_density = -1.0
maximum_orders = 1, 1

[initial.dimension.0]
family = gamma
shape = 0.0
scale = 0.0
)");
    assert(cqmom.ok());
    assert_cqmom_moments_near_tensor(cqmom.value().moments, qmomkit::RawMomentTensor{{2, 2}, {3.0, 1.0, 2.0, 4.0}});
}

void test_configuration_format_infers_formulation_from_phase_space()
{
    const auto qmom = qmomkit::config::parse_qmom(R"(
[phase_space]
names = d
node_counts = 3

[moments]
values = 1.0, 0.5, 0.4, 0.35, 0.32, 0.3
)");
    assert(qmom.ok());
    assert(qmom.value().node_count == 3);

    const auto cqmom = qmomkit::config::parse_cqmom(R"(
[phase_space]
names = d, u, T
node_counts = 1, 1, 1

[initial]
type = independent_product
number_density = 2.0

[initial.dimension.0]
family = gamma
shape = 2.0
scale = 0.5

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.dimension.2]
family = beta
alpha = 2.0
beta = 3.0
)");
    assert(cqmom.ok());
    assert(cqmom.value().moments.layout.hierarchy.node_counts() == std::vector<std::size_t>({1, 1, 1}));
    assert(cqmom.value().moments.layout.hierarchy.conditioning_order() == std::vector<std::size_t>({0, 1, 2}));

    const auto explicit_order = qmomkit::config::parse_cqmom(R"(
[phase_space]
names = d, u, T
node_counts = 1, 1, 1
conditioning_order = 2, 0, 1

[initial]
type = independent_product
number_density = 2.0

[initial.dimension.0]
family = gamma
shape = 2.0
scale = 0.5

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.dimension.2]
family = beta
alpha = 2.0
beta = 3.0
)");
    assert(explicit_order.ok());
    assert(explicit_order.value().moments.layout.hierarchy.conditioning_order() == std::vector<std::size_t>({2, 0, 1}));
}

void test_configuration_rejects_unsupported_or_ambiguous_format_fields()
{
    const auto unsupported_version = qmomkit::config::parse_qmom("format_version=2\n[phase_space]\nnode_counts=1\n[moments]\nvalues=1,0\n");
    assert(!unsupported_version.ok());
    assert(has_failure(unsupported_version));
    assert(has_message_fragment(unsupported_version, "format_version must be 1"));

    const auto qmom_with_multivariate_phase_space = qmomkit::config::parse_qmom("[phase_space]\nnode_counts=1,1\n[moments]\nvalues=1,0\n");
    assert(!qmom_with_multivariate_phase_space.ok());
    assert(has_failure(qmom_with_multivariate_phase_space));
    assert(has_message_fragment(qmom_with_multivariate_phase_space, "exactly one positive integer"));

    const auto cqmom_with_univariate_phase_space =
        qmomkit::config::parse_cqmom("[phase_space]\nnode_counts=1\n[moments]\nextents=2\nM[0]=1\nM[1]=0\n");
    assert(!cqmom_with_univariate_phase_space.ok());
    assert(has_failure(cqmom_with_univariate_phase_space));
    assert(has_message_fragment(cqmom_with_univariate_phase_space, "one-dimensional phase space is interpreted as QMOM"));
}

void test_file_loading_and_file_failure()
{
    const std::filesystem::path filename = std::filesystem::temp_directory_path() / "qmomkit_configuration_test.mk";
    {
        std::ofstream output(filename);
        output << qmom_text;
    }
    const auto loaded = qmomkit::config::load_qmom(filename);
    assert(loaded.ok());
    std::filesystem::remove(filename);

    const auto missing = qmomkit::config::load_qmom(filename);
    assert(!missing.ok());
    assert(has_failure(missing));
    assert(has_message_fragment(missing, filename.string()));

    {
        std::ofstream output(filename);
        output << cqmom_text;
    }
    const auto loaded_cqmom = qmomkit::config::load_cqmom(filename);
    assert(loaded_cqmom.ok());
    assert(loaded_cqmom.value().moments.layout.hierarchy.conditioning_order() == std::vector<std::size_t>({1, 0}));
    assert_near(loaded_cqmom.value().moments.moment({0, 0}), 1.0);
    std::filesystem::remove(filename);

    const auto missing_cqmom = qmomkit::config::load_cqmom(filename);
    assert(!missing_cqmom.ok());
    assert(has_failure(missing_cqmom));
    assert(has_message_fragment(missing_cqmom, filename.string()));

    {
        std::ofstream output(filename);
        output << "[output]\ndirectory = output\nwrite_moments = true\ninterval = 0.25\n";
    }
    const auto output_options = qmomkit::config::load_output_options(filename);
    assert(output_options.ok());
    assert(output_options.value().directory == std::filesystem::path("output"));
    assert(output_options.value().write_moments);
    assert(output_options.value().interval.has_value());
    assert_near(*output_options.value().interval, 0.25);
    std::filesystem::remove(filename);

    const auto missing_output = qmomkit::config::load_output_options(filename);
    assert(!missing_output.ok());
    assert(has_failure(missing_output));

    {
        std::ofstream output(filename);
        output << "[time_integration.node_advection]\nscheme = rk23\n"
                  "[time_integration.node_advection.adaptive]\nmax_step = 0.05\n";
    }
    const auto node_advection_options = qmomkit::config::load_node_advection_options(filename);
    assert(node_advection_options.ok());
    assert(node_advection_options.value().scheme == qmomkit::NodeAdvectionScheme::rk23);
    assert_near(node_advection_options.value().adaptive_options.max_step, 0.05);

    const auto node_advection_scheme = qmomkit::config::load_node_advection_options(filename);
    assert(node_advection_scheme.ok());
    assert(node_advection_scheme.value().scheme == qmomkit::NodeAdvectionScheme::rk23);

    const auto phase_space_evolution_options = qmomkit::config::load_cqmom_phase_space_evolution_options(filename);
    assert(phase_space_evolution_options.ok());
    assert(phase_space_evolution_options.value().node_options.scheme == qmomkit::NodeAdvectionScheme::rk23);
    std::filesystem::remove(filename);

    const auto missing_node_advection = qmomkit::config::load_node_advection_options(filename);
    assert(!missing_node_advection.ok());
    assert(has_failure(missing_node_advection));

    const auto missing_phase_space_evolution_options = qmomkit::config::load_cqmom_phase_space_evolution_options(filename);
    assert(!missing_phase_space_evolution_options.ok());
    assert(has_failure(missing_phase_space_evolution_options));

    {
        std::ofstream output(filename);
        output << "[time_integration.realizability]\ncheck_mode = final_only\nsupport = nonnegative\n";
    }
    const auto loaded_policy = qmomkit::config::load_realizability_policy(filename);
    assert(loaded_policy.ok());
    assert(loaded_policy.value().check_mode == qmomkit::RealizabilityCheckMode::FinalOnly);
    assert(loaded_policy.value().support == qmomkit::MomentSupport::nonnegative);
    std::filesystem::remove(filename);

    const auto missing_policy = qmomkit::config::load_realizability_policy(filename);
    assert(!missing_policy.ok());
    assert(has_failure(missing_policy));

    {
        std::ofstream output(filename);
        output << qmom_case_text_with_runtime(R"(

[time_integration.realizability]
check_mode = final_only
)");
    }
    const auto invalid_qmom_runtime = qmomkit::config::load_qmom(filename);
    assert(!invalid_qmom_runtime.ok());
    assert(has_failure(invalid_qmom_runtime));
    std::filesystem::remove(filename);

    {
        std::ofstream output(filename);
        output << cqmom_case_text_with_runtime(std::string("\n[time_integration.cqmom]\nsource_node_count_") + "evolution = freeze\n");
    }
    const auto invalid_cqmom_runtime = qmomkit::config::load_cqmom_prepared(filename);
    assert(!invalid_cqmom_runtime.ok());
    assert(has_failure(invalid_cqmom_runtime));
    std::filesystem::remove(filename);
}

const char* const qmom_mixture_head = R"(
[phase_space]
node_counts = 1

[initial]
type = mixture

[initial.mixture.component.0]
family = normal
mean = 0.0
standard_deviation = 1.0
number_density = 1.0
)";

const char* const cqmom_product_head = R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 1.0

[initial.dimension.0]
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0
)";

// Indexed sections are looked up by their canonical index, so "00" names a
// section that nothing reads. It is reported instead of silently ignored.
void test_indexed_sections_require_canonical_indices()
{
    const auto mixture = qmomkit::config::parse_qmom(std::string(qmom_mixture_head) +
                                                     "\n[initial.mixture.component.00]\nfamily = normal\nmean = 5.0\nstandard_deviation = 1.0\n"
                                                     "number_density = 100.0\n");
    assert(!mixture.ok());
    assert(has_message_fragment(mixture, "Unknown section 'initial.mixture.component.00'"));

    const auto product = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_product_head) +
                                                               "\n[initial.dimension.00]\nfamily = normal\nmean = 0.0\nstandard_deviation = 1.0\n");
    assert(!product.ok());
    assert(has_message_fragment(product, "Unknown section 'initial.dimension.00'"));

    const auto realizability = qmomkit::config::parse_coordinate_realizability_policies(
        "[time_integration.realizability.0]\ncheck_mode = final_only\nsupport = real_line\n"
        "[time_integration.realizability.00]\ncheck_mode = every_stage\nsupport = real_line\n");
    assert(!realizability.ok());
    assert(has_message_fragment(realizability, "Unknown section 'time_integration.realizability.00'"));
}

// Every section and key under an indexed prefix must belong to an indexed
// section the initialization reads; anything else is reported.
void test_indexed_entries_that_nothing_reads_are_reported()
{
    const auto garbage_component = qmomkit::config::parse_qmom(std::string(qmom_mixture_head) + "\n[initial.mixture.component.x]\nbogus = 3\n");
    assert(has_message_fragment(garbage_component, "Unknown section 'initial.mixture.component.x'"));

    const auto component_without_section =
        qmomkit::config::parse_qmom(std::string(qmom_mixture_head) + "\n[initial]\nmixture.component.1.bogus = 1\n");
    assert(has_message_fragment(component_without_section, "Unknown key 'initial.mixture.component.1.bogus'"));

    const auto component_for_distribution = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[initial]
type = distribution
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.mixture.component.x]
family = normal
)");
    assert(has_message_fragment(component_for_distribution, "Unknown section 'initial.mixture.component.x'"));

    const auto garbage_dimension = qmomkit::config::parse_cqmom_prepared(std::string(cqmom_product_head) + "\n[initial.dimension.x]\nmean = 1.0\n");
    assert(has_message_fragment(garbage_dimension, "Unknown section 'initial.dimension.x'"));

    const auto garbage_marginal_component = qmomkit::config::parse_cqmom_prepared(R"(
[phase_space]
node_counts = 1, 1

[initial]
type = independent_product
number_density = 1.0

[initial.dimension.0]
type = mixture

[initial.dimension.0.mixture.component.0]
family = normal
mean = 0.0
standard_deviation = 1.0
number_density = 1.0

[initial.dimension.0.mixture.component.x]
whatever = 1

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0
)");
    assert(has_message_fragment(garbage_marginal_component, "Unknown section 'initial.dimension.0.mixture.component.x'"));

    // The well-formed files above still load without the extra entries.
    assert(qmomkit::config::parse_qmom(qmom_mixture_head).ok());
    assert(qmomkit::config::parse_cqmom_prepared(cqmom_product_head).ok());
}

// A case loader validates the output settings of the file it reads, as the
// standalone output parser does.
void test_case_loaders_validate_output_settings()
{
    const std::string invalid_interval = "\n[output]\ninterval = -1\n";
    const auto qmom_case = qmomkit::config::parse_qmom(qmom_case_text_with_runtime(invalid_interval));
    assert(has_message_fragment(qmom_case, "output.interval must be positive."));
    const auto cqmom_case = qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(invalid_interval));
    assert(has_message_fragment(cqmom_case, "output.interval must be positive."));
    const auto output = qmomkit::config::parse_output_options(invalid_interval);
    assert(has_message_fragment(output, "output.interval must be positive."));

    // A trailing '|' is an empty exponent vector, as a trailing ',' is an empty list entry.
    const std::string trailing_separator = "\n[output]\ngeneralized_moments = 0.5 |\n";
    assert(has_message_fragment(qmomkit::config::parse_output_options(trailing_separator), "output.generalized_moments"));
    assert(has_message_fragment(qmomkit::config::parse_qmom(qmom_case_text_with_runtime(trailing_separator)), "output.generalized_moments"));

    assert(qmomkit::config::parse_qmom(qmom_case_text_with_runtime("\n[output]\ninterval = 0.5\ngeneralized_moments = 0.5 | 1.5\n")).ok());
}

// A file with node_counts must give every exponent vector of
// generalized_moments one exponent per coordinate, as the moment writer
// requires. Every loader that reads [output] reports it at the line of the key.
// Without node_counts, only the writer checks the vectors.
void test_generalized_output_moments_need_one_exponent_per_coordinate()
{
    const std::string message = "output.generalized_moments must give one exponent per phase-space coordinate.";
    const std::string qmom_orders = "\n[output]\ngeneralized_moments = 0.5 | 0.5, 1\n";
    assert(qmomkit::config::parse_qmom(qmom_case_text_with_runtime(qmom_orders), "f.qmom").error() == "f.qmom:9: " + message);
    assert(qmomkit::config::parse_qmom_initial_condition(qmom_case_text_with_runtime(qmom_orders), "f.qmom").error() == "f.qmom:9: " + message);
    assert(qmomkit::config::parse_output_options(qmom_case_text_with_runtime(qmom_orders), "f.qmom").error() == "f.qmom:9: " + message);
    const std::string cqmom_orders = "\n[output]\ngeneralized_moments = 0.5, 0 | 1\n";
    assert(qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime(cqmom_orders), "f.qmom").error() == "f.qmom:13: " + message);

    assert(qmomkit::config::parse_qmom(qmom_case_text_with_runtime("\n[output]\ngeneralized_moments = 0.5 | 1.5\n")).ok());
    assert(qmomkit::config::parse_cqmom_prepared(cqmom_case_text_with_runtime("\n[output]\ngeneralized_moments = 0.5, 0 | 1, 1.5\n")).ok());
    assert(qmomkit::config::parse_output_options(qmom_orders).ok());
}

// QMOM reads the unnumbered realizability policy and CQMOM the per-coordinate
// policies. Each parser reports the other formulation's settings, which would
// otherwise be accepted and have no effect.
void test_realizability_settings_match_the_formulation()
{
    const std::string unnumbered = "[time_integration.realizability]\ncheck_mode = final_only\nsupport = real_line\n";
    const std::string numbered = "[time_integration.realizability.0]\ncheck_mode = final_only\nsupport = real_line\n";

    assert(qmomkit::config::parse_qmom_phase_space_evolution_options(unnumbered).ok());
    assert(has_message_fragment(qmomkit::config::parse_qmom_phase_space_evolution_options(numbered),
                                "Unknown section 'time_integration.realizability.0'"));
    assert(qmomkit::config::parse_cqmom_phase_space_evolution_options(numbered).ok());
    assert(has_message_fragment(qmomkit::config::parse_cqmom_phase_space_evolution_options(unnumbered),
                                "Unknown section 'time_integration.realizability'"));
    assert(has_message_fragment(qmomkit::config::parse_coordinate_realizability_policies(unnumbered),
                                "Unknown section 'time_integration.realizability'"));

    // A per-coordinate key written inside the unnumbered QMOM section.
    const auto policy = qmomkit::config::parse_realizability_policy("[time_integration.realizability]\ncheck_mode = final_only\nsupport = real_line\n"
                                                                    "0.check_mode = every_stage\n");
    assert(has_message_fragment(policy, "Unknown key 'time_integration.realizability.0.check_mode'"));

    // Parsers that read neither setting accept both.
    assert(qmomkit::config::parse_phase_space_evolution_scheme(unnumbered + numbered).ok());
    assert(qmomkit::config::parse_node_advection_options(unnumbered + numbered).ok());
}

// Requests far beyond any node count cannot be allocated. They are reported
// as configuration errors instead of escaping as exceptions.
void test_oversized_requests_are_reported_not_thrown()
{
    const auto maximum_order = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1

[initial]
type = distribution
family = normal
mean = 0.0
standard_deviation = 1.0
maximum_order = 1000000000000000
)");
    assert(has_message_fragment(maximum_order, "moment generation failed"));

    const auto node_count = qmomkit::config::parse_qmom(R"(
[phase_space]
node_counts = 1000000000000000

[initial]
type = distribution
family = normal
mean = 0.0
standard_deviation = 1.0
)");
    assert(has_message_fragment(node_count, "moment generation failed"));

    const auto coordinate_index = qmomkit::config::parse_coordinate_realizability_policies(
        "[time_integration.realizability.100000000000000000]\ncheck_mode = final_only\nsupport = real_line\n");
    assert(has_message_fragment(coordinate_index, "Coordinate realizability policy index is too large."));
}

// Numeric punctuation with a decimal comma, built on the classic locale so
// that no installed locale is needed.
struct DecimalCommaPunctuation : std::numpunct<char>
{
    [[nodiscard]] char do_decimal_point() const override
    {
        return ',';
    }
    [[nodiscard]] char do_thousands_sep() const override
    {
        return '.';
    }
    [[nodiscard]] std::string do_grouping() const override
    {
        return "\3";
    }
};

// Numbers are plain decimal and are read in the classic "C" locale, so a host
// application's locale cannot change how a configuration file is read. The
// check with the C library's locale runs where a decimal-comma locale is
// installed, and the check with a global C++ locale runs everywhere.
void test_numbers_are_read_independently_of_the_locale()
{
    const std::string text = "[phase_space]\nnode_counts = 1\n[moments]\nvalues = 1.5, 0.25\n";

    const std::string previous_locale = std::setlocale(LC_NUMERIC, nullptr);
    for (const char* const name : {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8"})
    {
        if (std::setlocale(LC_NUMERIC, name) != nullptr && std::string(std::localeconv()->decimal_point) == ",")
        {
            const auto qmom_case = qmomkit::config::parse_qmom(text);
            assert(qmom_case.ok());
            assert(qmom_case.value().moments[0] == 1.5);
            assert(qmom_case.value().moments[1] == 0.25);
            break;
        }
    }
    std::setlocale(LC_NUMERIC, previous_locale.c_str());

    // A host may instead set a global C++ locale with a decimal comma, which
    // every stream takes unless it is given another.
    const std::locale previous_global = std::locale::global(std::locale(std::locale::classic(), new DecimalCommaPunctuation));
    const auto decimal_comma = qmomkit::config::parse_qmom(text);
    std::locale::global(previous_global);
    assert(decimal_comma.ok());
    assert(decimal_comma.value().moments[0] == 1.5);
    assert(decimal_comma.value().moments[1] == 0.25);

    const auto qmom_case = qmomkit::config::parse_qmom(text);
    assert(qmom_case.ok());
    assert(qmom_case.value().moments[0] == 1.5);
    assert(qmomkit::config::parse_qmom("[phase_space]\nnode_counts = 1\n[moments]\nvalues = +1.0, -2.5e-1\n").ok());
    for (const char* const value : {"0x1p0", "1.5.0", "1.5e", "inf", "1e400"})
    {
        const auto rejected = qmomkit::config::parse_qmom("[phase_space]\nnode_counts = 1\n[moments]\nvalues = 1.0, " + std::string(value) + "\n");
        assert(has_message_fragment(rejected, "QMOM moments must be a comma-separated list of finite numbers."));
    }
}

// Each error names the entry that is actually wrong, on its own line.
void test_errors_name_the_offending_entry()
{
    const auto missing_initialization = qmomkit::config::parse_qmom("[phase_space]\nnode_counts = 1\n");
    assert(has_message_fragment(missing_initialization, "QMOM configuration requires either '[moments] values'"));

    const std::string upper_count_text = cqmom_case_text_with_runtime("") + "[phase_space]\nsupport_lower = 0.0, 0.0\nsupport_upper = 1.0\n";
    const std::size_t upper_line =
        static_cast<std::size_t>(std::count(upper_count_text.begin(), upper_count_text.begin() + upper_count_text.find("support_upper"), '\n')) + 1;
    const auto upper_count = qmomkit::config::parse_cqmom_prepared(upper_count_text);
    assert(has_message_fragment(upper_count, ":" + std::to_string(upper_line) +
                                                 ": phase_space.support_lower and phase_space.support_upper must contain one entry"));

    const auto huge_moment_index = qmomkit::config::parse_cqmom_prepared(R"(
[phase_space]
node_counts = 1, 1

[moments]
extents = 2, 2
M[99999999999999999999,0] = 1.0
)");
    assert(has_message_fragment(huge_moment_index, "Invalid moment index 'M[99999999999999999999,0]'"));

    const auto tensor_rank = qmomkit::config::parse_cqmom_prepared(R"(
[phase_space]
node_counts = 1, 1

[moments]
extents = 2, 2, 2
M[0,0] = 1.0
)");
    assert(has_message_fragment(tensor_rank, "does not match the number of entries in moments.extents."));

    const auto marginal_count = qmomkit::config::parse_cqmom_prepared(R"(
[phase_space]
node_counts = 1, 1, 1

[initial]
type = independent_product
number_density = 1.0

[initial.dimension.0]
family = normal
mean = 0.0
standard_deviation = 1.0

[initial.dimension.1]
family = normal
mean = 0.0
standard_deviation = 1.0
)");
    assert(has_message_fragment(marginal_count, ":3: Independent product initialization must define one '[initial.dimension.N]' section"));
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"configuration_result_api", test_configuration_result_api},
            {"valid_qmom_matches_programmatic_case", test_valid_qmom_matches_programmatic_case},
            {"qmom_case_parses_abscissa_bounds", test_qmom_case_parses_abscissa_bounds},
            {"qmom_family_key_selects_the_quadrature_family", test_qmom_family_key_selects_the_quadrature_family},
            {"qmom_family_rejects_other_values", test_qmom_family_rejects_other_values},
            {"qmom_file_refuses_the_chyqmom_family", test_qmom_file_refuses_the_chyqmom_family},
            {"qmom_family_sets_the_inferred_maximum_order", test_qmom_family_sets_the_inferred_maximum_order},
            {"qmom_family_needs_two_n_plus_one_moments", test_qmom_family_needs_two_n_plus_one_moments},
            {"qmom_generalized_keys_set_the_generalized_options", test_qmom_generalized_keys_set_the_generalized_options},
            {"qmom_generalized_node_counts_is_required_and_exceeds_node_counts",
             test_qmom_generalized_node_counts_is_required_and_exceeds_node_counts},
            {"qmom_generalized_continuation_and_nu_take_valid_values", test_qmom_generalized_continuation_and_nu_take_valid_values},
            {"qmom_generalized_keys_need_the_generalized_family", test_qmom_generalized_keys_need_the_generalized_family},
            {"qmom_generalized_nu_has_no_effect_without_the_normal_continuation",
             test_qmom_generalized_nu_has_no_effect_without_the_normal_continuation},
            {"qmom_generalized_abscissa_bounds_are_refused_only_with_the_normal_continuation",
             test_qmom_generalized_abscissa_bounds_are_refused_only_with_the_normal_continuation},
            {"qmom_family_takes_no_abscissa_bounds", test_qmom_family_takes_no_abscissa_bounds},
            {"qmom_absorbing_lower_key_sets_the_case", test_qmom_absorbing_lower_key_sets_the_case},
            {"qmom_absorbing_lower_key_must_be_true_or_false", test_qmom_absorbing_lower_key_must_be_true_or_false},
            {"qmom_absorbing_lower_key_reports_its_refusals_at_its_line", test_qmom_absorbing_lower_key_reports_its_refusals_at_its_line},
            {"cqmom_files_reject_the_absorbing_lower_key", test_cqmom_files_reject_the_absorbing_lower_key},
            {"cqmom_qmom_family_key_sets_the_coordinate_families", test_cqmom_qmom_family_key_sets_the_coordinate_families},
            {"cqmom_file_with_hyperbolic_coordinates_matches_the_case_built_in_code",
             test_cqmom_file_with_hyperbolic_coordinates_matches_the_case_built_in_code},
            {"cqmom_initial_condition_reads_the_moments_of_a_hyperbolic_coordinate",
             test_cqmom_initial_condition_reads_the_moments_of_a_hyperbolic_coordinate},
            {"cqmom_qmom_family_needs_one_entry_per_dimension", test_cqmom_qmom_family_needs_one_entry_per_dimension},
            {"cqmom_qmom_family_refuses_unknown_entries", test_cqmom_qmom_family_refuses_unknown_entries},
            {"cqmom_generalized_keys_set_the_generalized_options", test_cqmom_generalized_keys_set_the_generalized_options},
            {"cqmom_file_with_a_generalized_coordinate_matches_the_case_built_in_code",
             test_cqmom_file_with_a_generalized_coordinate_matches_the_case_built_in_code},
            {"cqmom_generalized_keys_take_none_exactly_where_a_coordinate_does_not_read_them",
             test_cqmom_generalized_keys_take_none_exactly_where_a_coordinate_does_not_read_them},
            {"cqmom_generalized_node_counts_are_required", test_cqmom_generalized_node_counts_are_required},
            {"cqmom_normal_generalized_coordinate_takes_no_abscissa_bounds_from_a_file",
             test_cqmom_normal_generalized_coordinate_takes_no_abscissa_bounds_from_a_file},
            {"cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds_from_a_file",
             test_cqmom_hyperbolic_coordinate_takes_no_abscissa_bounds_from_a_file},
            {"cqmom_file_declares_chyqmom_coordinates", test_cqmom_file_declares_chyqmom_coordinates},
            {"cqmom_file_declares_three_chyqmom_coordinates", test_cqmom_file_declares_three_chyqmom_coordinates},
            {"cqmom_file_declares_chyqmom_coordinates_under_a_classical_coordinate",
             test_cqmom_file_declares_chyqmom_coordinates_under_a_classical_coordinate},
            {"cqmom_initial_condition_reads_the_moments_of_chyqmom_coordinates",
             test_cqmom_initial_condition_reads_the_moments_of_chyqmom_coordinates},
            {"cqmom_file_reports_the_rules_of_chyqmom_coordinates", test_cqmom_file_reports_the_rules_of_chyqmom_coordinates},
            {"cqmom_file_checks_the_chyqmom_rules_only_for_a_valid_conditioning_order",
             test_cqmom_file_checks_the_chyqmom_rules_only_for_a_valid_conditioning_order},
            {"cqmom_initial_condition_parser_accepts_the_qmom_family_key", test_cqmom_initial_condition_parser_accepts_the_qmom_family_key},
            {"qmom_distribution_initialization_matches_direct_api", test_qmom_distribution_initialization_matches_direct_api},
            {"all_supported_distribution_families_parse", test_all_supported_distribution_families_parse},
            {"qmom_mixture_initialization_matches_direct_api", test_qmom_mixture_initialization_matches_direct_api},
            {"mixture_zero_density_component_is_skipped", test_mixture_zero_density_component_is_skipped},
            {"mixture_level_distribution_keys_are_reported", test_mixture_level_distribution_keys_are_reported},
            {"distribution_parameters_of_another_family_are_reported", test_distribution_parameters_of_another_family_are_reported},
            {"cqmom_rejects_the_removed_moment_storage_key", test_cqmom_rejects_the_removed_moment_storage_key},
            {"valid_cqmom_matches_programmatic_case", test_valid_cqmom_matches_programmatic_case},
            {"cqmom_independent_product_initialization_matches_direct_api", test_cqmom_independent_product_initialization_matches_direct_api},
            {"cqmom_independent_product_mixture_marginal_initialization", test_cqmom_independent_product_mixture_marginal_initialization},
            {"cqmom_initialization_matches_example_flow", test_cqmom_initialization_matches_example_flow},
            {"cqmom_initialization_omits_maximum_orders", test_cqmom_initialization_omits_maximum_orders},
            {"cqmom_initialization_ignores_maximum_orders", test_cqmom_initialization_ignores_maximum_orders},
            {"cqmom_moment_tensor_initialization_requires_maximum_orders", test_cqmom_moment_tensor_initialization_requires_maximum_orders},
            {"cqmom_moment_initialization_rejects_one_dimensional_moments", test_cqmom_moment_initialization_rejects_one_dimensional_moments},
            {"cqmom_initialization_selects_explicit_moment_tensor", test_cqmom_initialization_selects_explicit_moment_tensor},
            {"cqmom_case_selects_explicit_moment_tensor", test_cqmom_case_selects_explicit_moment_tensor},
            {"cqmom_prepared_case_uses_selected_analytical_moments", test_cqmom_prepared_case_uses_selected_analytical_moments},
            {"cqmom_prepared_case_accepts_explicit_moment_tensor", test_cqmom_prepared_case_accepts_explicit_moment_tensor},
            {"cqmom_prepared_case_parses_coordinate_support", test_cqmom_prepared_case_parses_coordinate_support},
            {"cqmom_factories_preserve_coordinate_support", test_cqmom_factories_preserve_coordinate_support},
            {"cqmom_prepared_case_rejects_invalid_coordinate_support", test_cqmom_prepared_case_rejects_invalid_coordinate_support},
            {"cqmom_prepared_case_replaces_initial_moments_immutably", test_cqmom_prepared_case_replaces_initial_moments_immutably},
            {"cqmom_prepared_case_replaces_initial_moments_from_moment_data", test_cqmom_prepared_case_replaces_initial_moments_from_moment_data},
            {"cqmom_prepared_case_moment_data_replacement_rejects_invalid_input",
             test_cqmom_prepared_case_moment_data_replacement_rejects_invalid_input},
            {"cqmom_prepared_case_moment_data_replacement_defers_realizability",
             test_cqmom_prepared_case_moment_data_replacement_defers_realizability},
            {"fixed_cqmom_prepared_metadata_ownership", test_fixed_cqmom_prepared_metadata_ownership},
            {"fixed_cqmom_prepared_metadata_is_concurrently_readable", test_fixed_cqmom_prepared_metadata_is_concurrently_readable},
            {"fixed_cqmom_state_prepared_metadata_invariant_and_compatibility", test_fixed_cqmom_state_prepared_metadata_invariant_and_compatibility},
            {"cqmom_prepared_case_replacement_rejects_structural_tensor_errors",
             test_cqmom_prepared_case_replacement_rejects_structural_tensor_errors},
            {"cqmom_prepared_case_replacement_defers_realizability", test_cqmom_prepared_case_replacement_defers_realizability},
            {"cqmom_case_replaces_initial_moments_from_tensor", test_cqmom_case_replaces_initial_moments_from_tensor},
            {"cqmom_case_replaces_initial_moments_from_moment_data", test_cqmom_case_replaces_initial_moments_from_moment_data},
            {"cqmom_case_replacement_rejects_invalid_moments", test_cqmom_case_replacement_rejects_invalid_moments},
            {"cqmom_case_replacement_defers_realizability", test_cqmom_case_replacement_defers_realizability},
            {"cqmom_prepared_case_file_loading", test_cqmom_prepared_case_file_loading},
            {"cqmom_independent_product_zero_density_skips_marginal_validation",
             test_cqmom_independent_product_zero_density_skips_marginal_validation},
            {"cqmom_adaptive_option_controls_the_reconstruction", test_cqmom_adaptive_option_controls_the_reconstruction},
            {"huge_declared_extents_are_reported_as_incomplete", test_huge_declared_extents_are_reported_as_incomplete},
            {"declared_rank_bounds_coordinate_realizability_indices", test_declared_rank_bounds_coordinate_realizability_indices},
            {"cqmom_prepared_case_parsing_validates_coordinate_realizability_rank",
             test_cqmom_prepared_case_parsing_validates_coordinate_realizability_rank},
            {"adaptive_cqmom_reduces_conditional_and_marginal_branches", test_adaptive_cqmom_reduces_conditional_and_marginal_branches},
            {"cqmom_diagnostic_level_parses_values", test_cqmom_diagnostic_level_parses_values},
            {"cqmom_vandermonde_solver_parses_values", test_cqmom_vandermonde_solver_parses_values},
            {"cqmom_vandermonde_rcond_parses_and_validates_for_all_solvers", test_cqmom_vandermonde_rcond_parses_and_validates_for_all_solvers},
            {"cqmom_prepared_case_and_state_report_vandermonde_solver", test_cqmom_prepared_case_and_state_report_vandermonde_solver},
            {"realizability_policy_defaults_to_disabled", test_realizability_policy_defaults_to_disabled},
            {"realizability_policy_parses_check_modes", test_realizability_policy_parses_check_modes},
            {"realizability_policy_parses_support_and_bounded_interval", test_realizability_policy_parses_support_and_bounded_interval},
            {"realizability_bounds_without_a_bounded_interval_are_reported", test_realizability_bounds_without_a_bounded_interval_are_reported},
            {"coordinate_realizability_policies_parse_sparse_numbered_sections",
             test_coordinate_realizability_policies_parse_sparse_numbered_sections},
            {"quadrature_bounds_do_not_alter_coordinate_realizability_policy", test_quadrature_bounds_do_not_alter_coordinate_realizability_policy},
            {"coordinate_realizability_policy_does_not_alter_quadrature_bounds",
             test_coordinate_realizability_policy_does_not_alter_quadrature_bounds},
            {"realizability_policy_rejects_invalid_values", test_realizability_policy_rejects_invalid_values},
            {"realizability_policy_rejects_invalid_bounded_interval", test_realizability_policy_rejects_invalid_bounded_interval},
            {"realizability_policy_rejects_unknown_entries", test_realizability_policy_rejects_unknown_entries},
            {"qmom_case_parsing_tolerates_realizability_policy_without_installing_it",
             test_qmom_case_parsing_tolerates_realizability_policy_without_installing_it},
            {"case_parsing_validates_realizability_policy_without_owning_it", test_case_parsing_validates_realizability_policy_without_owning_it},
            {"case_parsing_rejects_invalid_realizability_policy", test_case_parsing_rejects_invalid_realizability_policy},
            {"phase_space_evolution_scheme_defaults_and_parses_values", test_phase_space_evolution_scheme_defaults_and_parses_values},
            {"phase_space_evolution_scheme_rejects_invalid_values", test_phase_space_evolution_scheme_rejects_invalid_values},
            {"node_advection_options_defaults_and_parses_schemes", test_node_advection_options_defaults_and_parses_schemes},
            {"node_advection_options_parse_rk23_controls", test_node_advection_options_parse_rk23_controls},
            {"node_advection_options_reject_invalid_scheme_values", test_node_advection_options_reject_invalid_scheme_values},
            {"node_advection_options_reject_invalid_rk23_controls", test_node_advection_options_reject_invalid_rk23_controls},
            {"removed_cqmom_source_policy_section_is_unknown", test_removed_cqmom_source_policy_section_is_unknown},
            {"phase_space_evolution_options_loaders_parse_defaults_explicit_values_and_callbacks",
             test_phase_space_evolution_options_loaders_parse_defaults_explicit_values_and_callbacks},
            {"phase_space_evolution_options_loaders_reject_invalid_values", test_phase_space_evolution_options_loaders_reject_invalid_values},
            {"cqmom_phase_space_evolution_options_loader_result_drives_phase_space_evolution_path",
             test_cqmom_phase_space_evolution_options_loader_result_drives_phase_space_evolution_path},
            {"output_options_default_to_disabled", test_output_options_default_to_disabled},
            {"output_options_parse_enabled_fields", test_output_options_parse_enabled_fields},
            {"output_options_reject_invalid_values", test_output_options_reject_invalid_values},
            {"qmom_case_parsing_tolerates_scheme", test_qmom_case_parsing_tolerates_scheme},
            {"case_parsing_rejects_invalid_runtime_phase_space_evolution_settings",
             test_case_parsing_rejects_invalid_runtime_phase_space_evolution_settings},
            {"qmom_case_parsing_tolerates_output_options_without_installing_them",
             test_qmom_case_parsing_tolerates_output_options_without_installing_them},
            {"duplicate_and_missing_entries", test_duplicate_and_missing_entries},
            {"malformed_nonfinite_invalid_order_and_unknown_key", test_malformed_nonfinite_invalid_order_and_unknown_key},
            {"explicit_moments_take_precedence_over_initial_distribution", test_explicit_moments_take_precedence_over_initial_distribution},
            {"configuration_format_infers_formulation_from_phase_space", test_configuration_format_infers_formulation_from_phase_space},
            {"configuration_rejects_unsupported_or_ambiguous_format_fields", test_configuration_rejects_unsupported_or_ambiguous_format_fields},
            {"file_loading_and_file_failure", test_file_loading_and_file_failure},
            {"indexed_sections_require_canonical_indices", test_indexed_sections_require_canonical_indices},
            {"indexed_entries_that_nothing_reads_are_reported", test_indexed_entries_that_nothing_reads_are_reported},
            {"case_loaders_validate_output_settings", test_case_loaders_validate_output_settings},
            {"generalized_output_moments_need_one_exponent_per_coordinate", test_generalized_output_moments_need_one_exponent_per_coordinate},
            {"realizability_settings_match_the_formulation", test_realizability_settings_match_the_formulation},
            {"oversized_requests_are_reported_not_thrown", test_oversized_requests_are_reported_not_thrown},
            {"numbers_are_read_independently_of_the_locale", test_numbers_are_read_independently_of_the_locale},
            {"errors_name_the_offending_entry", test_errors_name_the_offending_entry},
        });
}
