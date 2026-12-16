#include "../verification/verification_helpers.hpp"
#include "qmomkit/qmomkit.hpp"
#include "test_case_dispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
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

} // namespace

int main(const int argc, char** argv)
{
    return qmomkit::test::dispatch_test_case(
        argc, argv,
        {
            {"branch_grows_one_base_node_per_source_step_to_the_generalized_rule",
             test_branch_grows_one_base_node_per_source_step_to_the_generalized_rule},
            {"branch_gains_nodes_within_the_stages_of_a_source_step", test_branch_gains_nodes_within_the_stages_of_a_source_step},
        });
}
