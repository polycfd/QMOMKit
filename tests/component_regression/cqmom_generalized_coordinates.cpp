#include "../verification/verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

namespace
{

// x classical with node count 1, and y generalized with the given node count,
// N_G and the normal continuation, conditioned on x.
qmomkit::PhaseSpaceHierarchy hierarchy_of(const std::size_t node_count, const std::size_t generalized_node_count)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[1].family = qmomkit::QmomFamily::generalized;
    families.coordinates[1].generalized_options = {generalized_node_count, qmomkit::GeneralizedContinuation::normal, 1.0};
    return {{1, node_count}, {0, 1}, families};
}

// The raw moments of weighted points at x = 0.5 over the moment extents of the
// hierarchy, for the given values of y.
qmomkit::RawMomentTensor moments_of(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<double>& weights, const std::vector<double>& ys)
{
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (std::size_t point = 0; point < weights.size(); ++point)
        {
            values[flat] += weights[point] * std::pow(0.5, static_cast<int>(index[0])) * std::pow(ys[point], static_cast<int>(index[1]));
        }
    }
    return {extents, values};
}

qmomkit::CqmomPreparedCase case_of(const qmomkit::PhaseSpaceHierarchy& hierarchy, const qmomkit::RawMomentTensor& moments)
{
    return qmomkit::CqmomPreparedCase{qmomkit::CqmomCase{qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hierarchy))}};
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

// The record of the branch of y under the one node of x.
const qmomkit::CqmomActiveBranchCount& branch_record(const qmomkit::CqmomState& state)
{
    const auto found = std::find_if(state.active_branch_counts().begin(), state.active_branch_counts().end(),
                                    [](const qmomkit::CqmomActiveBranchCount& count) { return count.conditioning_level == 1; });
    QMOMKIT_VERIFY_CHECK(found != state.active_branch_counts().end());
    return *found;
}

void test_branch_grows_one_base_node_per_source_step_to_the_generalized_rule()
{
    // y is generalized with node count 3 and N_G = 7. The state starts from one
    // point, so the branch of y holds one node with base node count 1. Each
    // source step carries the moments onto those of four points with the same
    // x, which are interior for node count 3. The base node count grows by one
    // per step, from 1 to 2 and then to 3, while the branch holds the N_G
    // nodes of the continued rule as soon as it is continued.
    const qmomkit::PhaseSpaceHierarchy hierarchy = hierarchy_of(3, 7);
    const qmomkit::RawMomentTensor four_points = moments_of(hierarchy, {0.25, 0.25, 0.25, 0.25}, {-1.0, 0.0, 0.5, 2.0});
    qmomkit::CqmomState state = case_of(hierarchy, moments_of(hierarchy, {1.0}, {0.25})).initial_state();
    QMOMKIT_VERIFY_CHECK(branch_record(state).active_node_count == 1 && branch_record(state).base_node_count == 1);

    for (std::size_t step = 1; step <= 3; ++step)
    {
        const qmomkit::CqmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_cqmom_moment_source(state, static_cast<double>(step - 1), 1.0, source_from_to(state, four_points));
        QMOMKIT_VERIFY_CHECK(result.ok());
        QMOMKIT_VERIFY_CHECK(branch_record(result.state).base_node_count == std::min<std::size_t>(1 + step, 3));
        QMOMKIT_VERIFY_CHECK(branch_record(result.state).active_node_count == 7);
        QMOMKIT_VERIFY_CHECK(result.state.quadrature().total_nodes() == 7);
        state = result.state;
    }
    const qmomkit::CqmomResult generalized = qmomkit::compute_cqmom(case_of(hierarchy, four_points));
    QMOMKIT_VERIFY_CHECK(generalized.ok() && generalized.quadrature.total_nodes() == 7);
    for (std::size_t node = 0; node < 7; ++node)
    {
        QMOMKIT_VERIFY_NEAR(state.quadrature().weights()[node], generalized.quadrature.weights()[node], 1.0e-12);
        QMOMKIT_VERIFY_NEAR(state.quadrature().abscissas()[1][node], generalized.quadrature.abscissas()[1][node], 1.0e-12);
    }
}

void test_branch_gains_nodes_within_the_stages_of_a_source_step()
{
    // y is generalized with node count 2 and N_G = 5. The state starts from two
    // points of y, so the branch of y holds its classical rule of two nodes.
    // The source carries the moments onto those of four interior points and
    // counts the terminal nodes of each stage. The first stage, at the moments
    // of the state, has two nodes. A later stage, whose moments are interior,
    // has N_G = 5, since the record limits the base node count of a
    // generalized branch, not its number of nodes.
    const qmomkit::PhaseSpaceHierarchy hierarchy = hierarchy_of(2, 5);
    const qmomkit::RawMomentTensor four_points = moments_of(hierarchy, {0.25, 0.25, 0.25, 0.25}, {-1.0, 0.0, 0.5, 2.0});
    const qmomkit::CqmomState state = case_of(hierarchy, moments_of(hierarchy, {0.5, 0.5}, {-1.0, 2.0})).initial_state();
    QMOMKIT_VERIFY_CHECK(branch_record(state).active_node_count == 2 && branch_record(state).base_node_count == 2);

    const auto stage_node_counts = std::make_shared<std::vector<std::size_t>>();
    const qmomkit::CqmomMomentSource rate = source_from_to(state, four_points);
    const qmomkit::CqmomMomentSource counting_rate = [rate, stage_node_counts](const double t, const qmomkit::CqmomSourceContext& context)
    {
        std::size_t nodes = 0;
        context.for_each_terminal_node([&nodes](double, const std::vector<double>&) { ++nodes; });
        stage_node_counts->push_back(nodes);
        return rate(t, context);
    };
    const qmomkit::CqmomPhaseSpaceEvolutionResult result = qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, counting_rate);
    QMOMKIT_VERIFY_CHECK(result.ok());
    QMOMKIT_VERIFY_CHECK(stage_node_counts->size() > 1);
    QMOMKIT_VERIFY_CHECK(stage_node_counts->front() == 2);
    QMOMKIT_VERIFY_CHECK(*std::max_element(stage_node_counts->begin(), stage_node_counts->end()) == 5);
}

// A weighted point (w, x, y).
struct Point
{
    double weight;
    double x;
    double y;
};

// x generalized with the given node count, N_G and continuation, and y
// classical with the given node count, conditioned on x.
qmomkit::PhaseSpaceHierarchy generalized_parent_hierarchy(const std::size_t node_count, const std::size_t generalized_node_count,
                                                          const qmomkit::GeneralizedContinuation continuation, const std::size_t child_node_count)
{
    qmomkit::HierarchyFamilies families{std::vector<qmomkit::CoordinateFamily>(2)};
    families.coordinates[0].family = qmomkit::QmomFamily::generalized;
    families.coordinates[0].generalized_options = {generalized_node_count, continuation, 1.0};
    return {{node_count, child_node_count}, {0, 1}, families};
}

// The raw moments of the points over the moment extents of the hierarchy.
qmomkit::RawMomentTensor moments_of_points(const qmomkit::PhaseSpaceHierarchy& hierarchy, const std::vector<Point>& points)
{
    const std::vector<std::size_t> extents = hierarchy.moment_extents();
    std::vector<double> values(qmomkit::product_extents(extents), 0.0);
    for (std::size_t flat = 0; flat < values.size(); ++flat)
    {
        const qmomkit::MultiIndex index = qmomkit::unflatten_multi_index(flat, extents);
        for (const Point& point : points)
        {
            values[flat] += point.weight * std::pow(point.x, static_cast<int>(index[0])) * std::pow(point.y, static_cast<int>(index[1]));
        }
    }
    return {extents, values};
}

void test_generalized_parent_grows_one_base_node_per_source_step()
{
    // x is generalized with node count 3, N_G = 7 and the normal continuation,
    // and y classical with node count 1. The state starts from one point, so
    // x holds one node with base node count 1. Each source step carries the
    // moments onto those of four points, which are interior for node count 3.
    // The base node count of x grows by one per step, from 1 to 2 and then to
    // 3, while x holds the N_G nodes of the continued rule from the first step
    // on. The first step changes the number of nodes of x, so it records
    // transitions. The later steps change only the base node count, which the
    // transitions do not describe, so they record none. The state ends at the
    // quadrature reconstructed directly from the target moments.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy(3, 7, qmomkit::GeneralizedContinuation::normal, 1);
    const qmomkit::RawMomentTensor four_points =
        moments_of_points(hierarchy, {{0.25, -1.0, 0.5}, {0.25, 0.0, 0.75}, {0.25, 0.5, 1.25}, {0.25, 2.0, 1.5}});
    qmomkit::CqmomState state = case_of(hierarchy, moments_of_points(hierarchy, {{1.0, 0.5, 0.25}})).initial_state();
    const auto parent_record = [](const qmomkit::CqmomState& evolved) -> const qmomkit::CqmomActiveBranchCount&
    {
        const auto found = std::find_if(evolved.active_branch_counts().begin(), evolved.active_branch_counts().end(),
                                        [](const qmomkit::CqmomActiveBranchCount& count) { return count.conditioning_level == 0; });
        QMOMKIT_VERIFY_CHECK(found != evolved.active_branch_counts().end());
        return *found;
    };
    QMOMKIT_VERIFY_CHECK(parent_record(state).active_node_count == 1 && parent_record(state).base_node_count == 1);

    for (std::size_t step = 1; step <= 3; ++step)
    {
        const qmomkit::CqmomPhaseSpaceEvolutionResult result =
            qmomkit::advance_cqmom_moment_source(state, static_cast<double>(step - 1), 1.0, source_from_to(state, four_points));
        QMOMKIT_VERIFY_CHECK(result.ok());
        QMOMKIT_VERIFY_CHECK(parent_record(result.state).base_node_count == std::min<std::size_t>(1 + step, 3));
        QMOMKIT_VERIFY_CHECK(parent_record(result.state).active_node_count == 7);
        QMOMKIT_VERIFY_CHECK(result.state.quadrature().total_nodes() == 7);
        const std::vector<qmomkit::CqmomNodeCountTransition>& transitions = result.diagnostics.cqmom_node_count_transitions;
        if (step == 1)
        {
            QMOMKIT_VERIFY_CHECK(
                std::any_of(transitions.begin(), transitions.end(), [](const qmomkit::CqmomNodeCountTransition& transition)
                            { return transition.conditioning_level == 0 && transition.kind == qmomkit::CqmomNodeCountTransitionKind::grew; }));
        }
        else
        {
            QMOMKIT_VERIFY_CHECK(transitions.empty());
        }
        state = result.state;
    }
    const qmomkit::CqmomResult direct = qmomkit::compute_cqmom(case_of(hierarchy, four_points));
    QMOMKIT_VERIFY_CHECK(direct.ok() && direct.quadrature.total_nodes() == 7);
    for (std::size_t node = 0; node < 7; ++node)
    {
        QMOMKIT_VERIFY_NEAR(state.quadrature().weights()[node], direct.quadrature.weights()[node], 1.0e-12);
        QMOMKIT_VERIFY_NEAR(state.quadrature().abscissas()[0][node], direct.quadrature.abscissas()[0][node], 1.0e-12);
        QMOMKIT_VERIFY_NEAR(state.quadrature().abscissas()[1][node], direct.quadrature.abscissas()[1][node], 1.0e-12);
    }
}

void test_children_keep_their_records_when_only_the_base_node_count_of_their_generalized_parent_grows()
{
    // x is generalized with node count 3, N_G = 7 and the normal continuation,
    // and y classical with node count 3. The state starts from x at -1 and 2
    // with weight 0.5 and at 0 and 0.5 with weight 1e-12, a hundred times below
    // the rmin test of the classical rule, and y at 0.5. So x holds the N_G
    // nodes continued from base node count 2, and each child holds one node.
    // One source step carries the moments onto those of three points of y at
    // each x, which are interior. x keeps its N_G nodes and grows to base node
    // count 3, so the records of its children are kept, and each child grows by
    // one node to 2. With its records dropped, each child would start from its
    // node count 3 instead.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy(3, 7, qmomkit::GeneralizedContinuation::normal, 3);
    std::vector<Point> start;
    std::vector<Point> target;
    for (const auto& [x, weight] : {std::pair{-1.0, 0.5}, std::pair{0.0, 1.0e-12}, std::pair{0.5, 1.0e-12}, std::pair{2.0, 0.5}})
    {
        start.push_back({weight, x, 0.5});
        for (const double offset : {-0.5, 0.0, 0.5})
        {
            target.push_back({0.25 / 3.0, x, (0.25 * x) + offset});
        }
    }
    const qmomkit::CqmomState state = case_of(hierarchy, moments_of_points(hierarchy, start)).initial_state();
    const qmomkit::CqmomPhaseSpaceEvolutionResult result =
        qmomkit::advance_cqmom_moment_source(state, 0.0, 1.0, source_from_to(state, moments_of_points(hierarchy, target)));
    QMOMKIT_VERIFY_CHECK(result.ok());
    for (const auto& [evolved, parent_base_node_count, child_node_count] :
         {std::tuple<const qmomkit::CqmomState&, std::size_t, std::size_t>{state, 2, 1}, {result.state, 3, 2}})
    {
        QMOMKIT_VERIFY_CHECK(evolved.active_branch_counts().size() == 8);
        for (const qmomkit::CqmomActiveBranchCount& count : evolved.active_branch_counts())
        {
            if (count.conditioning_level == 0)
            {
                QMOMKIT_VERIFY_CHECK(count.active_node_count == 7 && count.base_node_count == parent_base_node_count);
            }
            else
            {
                QMOMKIT_VERIFY_CHECK(count.active_node_count == child_node_count);
            }
        }
    }
}

void test_cases_and_moment_replacement_agree_with_a_generalized_parent()
{
    // x is generalized with node count 2, N_G = 6 and the gamma continuation,
    // and y classical with node count 2, at six positive points of x with two
    // points of y each. A CqmomCase and the CqmomPreparedCase built from it
    // give the same quadrature and initial state, bit for bit. Replacing the
    // moments of either with those of other points through
    // config::with_initial_moments gives the quadrature of a case built
    // directly from those moments, bit for bit.
    const qmomkit::PhaseSpaceHierarchy hierarchy = generalized_parent_hierarchy(2, 6, qmomkit::GeneralizedContinuation::gamma, 2);
    const auto points_of = [](const double spread)
    {
        std::vector<Point> points;
        for (const double x : {0.25, 0.5, 1.0, 1.5, 2.0, 3.0})
        {
            points.push_back({1.0 / 12.0, x, (x / 2.0) - spread});
            points.push_back({1.0 / 12.0, x, (x / 2.0) + spread});
        }
        return points;
    };
    const qmomkit::RawMomentTensor moments = moments_of_points(hierarchy, points_of(1.0));
    const qmomkit::RawMomentTensor replacement = moments_of_points(hierarchy, points_of(0.5));
    const auto same_quadrature = [](const qmomkit::CqmomResult& lhs, const qmomkit::CqmomResult& rhs)
    {
        QMOMKIT_VERIFY_CHECK(lhs.ok() && rhs.ok());
        QMOMKIT_VERIFY_CHECK(lhs.quadrature.weights() == rhs.quadrature.weights());
        QMOMKIT_VERIFY_CHECK(lhs.quadrature.abscissas() == rhs.quadrature.abscissas());
        QMOMKIT_VERIFY_CHECK(lhs.quadrature.terminal_paths() == rhs.quadrature.terminal_paths());
    };

    const qmomkit::CqmomCase plain{qmomkit::extract_cqmom_moments(moments, qmomkit::create_cqmom_moment_layout(hierarchy))};
    const qmomkit::CqmomPreparedCase prepared{plain};
    same_quadrature(qmomkit::compute_cqmom(plain), qmomkit::compute_cqmom(prepared));
    QMOMKIT_VERIFY_CHECK(plain.initial_state().moment_values() == prepared.initial_state().moment_values());

    const qmomkit::CqmomResult direct = qmomkit::compute_cqmom(case_of(hierarchy, replacement));
    const auto replaced_prepared = qmomkit::config::with_initial_moments(prepared, replacement);
    const auto replaced_plain = qmomkit::config::with_initial_moments(plain, replacement);
    QMOMKIT_VERIFY_CHECK(replaced_prepared.ok() && replaced_plain.ok());
    same_quadrature(qmomkit::compute_cqmom(replaced_prepared.value()), direct);
    same_quadrature(qmomkit::compute_cqmom(replaced_plain.value()), direct);
}

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"branch_grows_one_base_node_per_source_step_to_the_generalized_rule",
             test_branch_grows_one_base_node_per_source_step_to_the_generalized_rule},
            {"branch_gains_nodes_within_the_stages_of_a_source_step", test_branch_gains_nodes_within_the_stages_of_a_source_step},
            {"generalized_parent_grows_one_base_node_per_source_step", test_generalized_parent_grows_one_base_node_per_source_step},
            {"children_keep_their_records_when_only_the_base_node_count_of_their_generalized_parent_grows",
             test_children_keep_their_records_when_only_the_base_node_count_of_their_generalized_parent_grows},
            {"cases_and_moment_replacement_agree_with_a_generalized_parent", test_cases_and_moment_replacement_agree_with_a_generalized_parent},
        });
}
