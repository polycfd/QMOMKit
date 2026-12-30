#pragma once

#include "hyperbolic_quadrature.hpp"
#include "qmomkit/conditioning_path.hpp"
#include "qmomkit/cqmom.hpp"
#include "qmomkit/phase_space_hierarchy.hpp"
#include "qmomkit/quadrature.hpp"
#include "qmomkit/wheeler.hpp"
#include "vandermonde.hpp"

#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace qmomkit::internal
{

struct BranchMomentRhsColumn
{
    // Child moment multi-index in branch-local conditioning order.
    MultiIndex child_index;
    // Parent-slice offsets for each parent moment order; these form one RHS
    // column of the conditional Vandermonde solve.
    std::vector<std::size_t> parent_offsets_by_order;
};

struct BranchMomentLayout;

struct BranchMomentChildLayout
{
    // Layout case used when the current branch solves for its children with
    // this many parent orders. That is its number of nodes, except for a branch
    // of a generalized coordinate that holds a continued GQMOM quadrature,
    // whose GCQMOM solve uses its base node count.
    std::size_t parent_node_count = 0;
    // RHS columns assembled from the parent slice to recover child moments.
    std::vector<BranchMomentRhsColumn> rhs_columns;
    // Branch-local layout of the remaining conditioning axes after the solve.
    std::shared_ptr<const BranchMomentLayout> child_layout;
};

struct BranchMomentLayout
{
    // Branch-local moment extents and indices are ordered by conditioning level,
    // not by phase-space dimension.
    std::vector<std::size_t> extents;
    std::vector<MultiIndex> indices;
    // Offsets of the leading-axis moment sequence consumed by Wheeler.
    std::vector<std::size_t> wheeler_offsets;
    // Position of each entry of `indices`, keyed by its mixed-radix code over
    // `extents` and sorted by that code. Looking an index up by scanning
    // `indices` compares whole vectors, which is why this is materialized once
    // per layout instead: the child-case builder performs one lookup per RHS
    // column per parent node count, and an adaptive layout builds a case for
    // every node count a branch can return.
    std::vector<std::pair<std::size_t, std::size_t>> offsets_by_code;
    // Child solve layouts keyed by the parent node count a branch returned.
    std::vector<BranchMomentChildLayout> child_layouts_by_parent_node_count;
};

/**
 * Immutable reconstruction metadata, prepared once for a CQMOM case: the
 * required moment layout and the branch-layout tree, fixed or adaptive. It owns
 * no numerical values or solver workspaces.
 */
struct PreparedCqmomMetadata
{
    const CqmomMomentLayout moment_layout;
    const std::shared_ptr<const BranchMomentLayout> root_branch_layout;
    // The branch-layout tree differs between fixed and adaptive reconstruction:
    // an adaptive tree carries a child case for every parent node count a
    // branch can return, a fixed one only the maximum node count. Metadata is
    // therefore usable only by a request whose flag matches the one it was
    // built with.
    const bool adaptive_branch_counts = false;

private:
    PreparedCqmomMetadata(CqmomMomentLayout moment_layout, std::shared_ptr<const BranchMomentLayout> root_branch_layout, bool adaptive_branch_counts);

    friend std::shared_ptr<const PreparedCqmomMetadata> create_prepared_cqmom_metadata(CqmomMomentLayout moment_layout, bool adaptive_branch_counts);
};

struct BranchMomentSlice
{
    // The reconstruction entry point retains the root layout owner for the
    // full traversal. Child layouts are reachable from that root, so slices
    // only need a borrowed layout pointer and never alter reference counts.
    const BranchMomentLayout* layout = nullptr;
    std::vector<double> values;
};

// `parent_order_counts` holds one count per extent, in conditioning order. The
// count of a level is the number of parent orders in the mixed moments of the
// children of its coordinate, and it bounds the number of parent orders of the
// level's child cases. For a classical or hyperbolic coordinate, it is the
// maximum node count, and for a generalized coordinate its node count n. The
// extents do not determine it, since a hyperbolic and a generalized coordinate
// with node count n both have the extent 2n + 1.
[[nodiscard]] std::shared_ptr<const BranchMomentLayout> create_branch_moment_layout(std::vector<std::size_t> extents, std::vector<MultiIndex> indices,
                                                                                    bool adaptive_parent_node_counts,
                                                                                    const std::vector<std::size_t>& parent_order_counts);
[[nodiscard]] std::shared_ptr<const PreparedCqmomMetadata> create_prepared_cqmom_metadata(CqmomMomentLayout moment_layout,
                                                                                          bool adaptive_branch_counts);
[[nodiscard]] bool prepared_cqmom_metadata_is_compatible(const PreparedCqmomMetadata& metadata, const PhaseSpaceHierarchy& hierarchy,
                                                         bool adaptive_branch_counts, const CqmomMomentLayout* expected_layout = nullptr);
[[nodiscard]] std::vector<double> extract_wheeler_moments(const BranchMomentSlice& slice);
[[nodiscard]] DenseMatrix make_branch_rhs_matrix(const BranchMomentSlice& slice, std::size_t parent_node_count);
[[nodiscard]] const BranchMomentChildLayout& child_layout_for_parent_node_count(const BranchMomentLayout& layout, std::size_t parent_node_count);

/**
 * The result of solve_gcqmom_system(...). On success, child_moments holds one
 * row per node of the GQMOM quadrature, with the columns of the right-hand
 * side. On failure, child_moments is empty and message says why.
 */
struct GcqmomSolveResult
{
    DenseMatrix child_moments{0, 0};
    bool success = false;
    std::string message;
    ConditionalMomentDiagnostics diagnostics;
};

/**
 * The child moments at the nodes of a continued GQMOM quadrature, solved from
 * the joint moments of the branch by GCQMOM (Fox, Posey, Houim & Laurent 2024,
 * App. F). The continued quadrature has the abscissas xi_a and the weights w_a,
 * and rests on the classical quadrature of k nodes with the abscissas c_b. Each
 * classical node carries a hat function f_b, which is one at that node, zero
 * at the other classical nodes, linear in between and constant beyond the
 * outer classical nodes (eq. F.8). The rows Phi_b solve A Phi = rhs (eq. F.6),
 * with A(p, b) = sum_a w_a xi_a^p f_b(xi_a) for p = 0, ..., k - 1 (eq. F.5),
 * and the child of GQMOM node a receives sum_b f_b(xi_a) Phi_b, a combination
 * of at most two rows.
 *
 * The pivoted QR with its default rank tolerance solves A after each column is
 * divided by its first entry and each row p by 2^(e p), where 2^e is the power
 * of two above the largest |c_b|. The first row of the scaled matrix is then
 * all ones, and the columns of the inner hat functions have entries in
 * [-1, 1]. Only the two outer columns, which also take the GQMOM nodes beyond
 * the classical abscissas, can exceed one in magnitude. The rank decision
 * depends on neither m_0 nor a change of the unit of the coordinate by a power
 * of two.
 * The system is singular when a hat function reaches no GQMOM node, which
 * leaves a zero column, or when the QR finds the scaled matrix rank-deficient.
 * With detailed_diagnostics, diagnostics holds the relative residual and the
 * condition estimate of the scaled system, and the conditioning warning, as
 * for a conditional Vandermonde system. Each call counts as one pivoted QR
 * conditional solve in the performance counters.
 *
 * The caller guarantees at least one classical abscissa, classical abscissas
 * in ascending order, one positive weight per abscissa, finite values and a
 * right-hand side of k rows. The rows Phi_b are not checked for overflow,
 * which only subnormal weights could cause.
 */
[[nodiscard]] GcqmomSolveResult solve_gcqmom_system(const std::vector<double>& classical_abscissas, const std::vector<double>& abscissas,
                                                    const std::vector<double>& weights, DenseMatrix rhs, const ConditionalMomentOptions& options,
                                                    bool detailed_diagnostics);

/**
 * The child statistics of 2D CHyQMOM hold, for each node of the first
 * coordinate, the conditional mean, variance, skewness and flatness of the
 * second coordinate, and marginal holds the statistics of the second
 * coordinate from which they were computed. A 2D CHyQMOM block has one such
 * result, and the first level of a 3D block has one for each of its pairs of
 * coordinates (u, v) and (u, w). on_boundary is the argument that
 * three_node_hyqmom_from_statistics takes for every child, and it is set when
 * the children lie on eta = 1 + q^2. limited is set when the limiter of the
 * conditional variances acts, which changes none of the block's moments, and
 * projected when the projection of the shared skewness and flatness acts,
 * which changes the third and fourth moments of the second coordinate. The
 * children, marginal and flags carry information only when the status is
 * success.
 */
struct ChyqmomChildStatistics
{
    QuadratureStatus status = QuadratureStatus::success;
    std::string message;
    std::vector<ThreeNodeStatistics> children;
    ThreeNodeStatistics marginal;
    bool on_boundary = false;
    bool limited = false;
    bool projected = false;
};

/**
 * The child statistics of 2D CHyQMOM (Fox, Laurent & Vie 2018, section 4.3;
 * Patel, Desjardins & Fox 2019, section 3.1) from statistics: the three-node
 * HyQMOM rule of the first coordinate with its statistics, first_level, the
 * sum of the rule's weights, zeroth, the statistics of the second coordinate,
 * second, the covariance C_{1,1} of the two coordinates, covariance, and the
 * determinant C_{2,0} C_{0,2} - C_{1,1}^2 of their covariance matrix,
 * determinant. second_on_boundary states whether second lies on
 * eta = 1 + q^2, and perfectly_correlated whether the caller treats the two
 * coordinates as perfectly correlated. The children follow the order of the
 * first level's abscissas, and the cases are tested in the following order. A
 * variance of exactly zero in second gives every node of the first level a
 * child at the mean of second, with zero variance. A first level of one node
 * gives one child, second, with on_boundary set to second_on_boundary. A
 * perfectly correlated pair gives children of zero variance on the line of
 * the conditional mean. Otherwise the children have the linear conditional
 * mean, the conditional variance with the limiter, and the shared skewness
 * and flatness, projected onto eta = 1 + q^2 where they lie below it, and the
 * projection sets on_boundary. The function records no wheeler_calls.
 *
 * The caller guarantees a successful first_level, a zeroth equal to the sum
 * of its weights up to rounding, finite statistics, and a covariance and a
 * determinant computed from the same statistics as first_level and second.
 * When both variances are positive, the caller sets perfectly_correlated
 * whenever the determinant is not positive.
 */
[[nodiscard]] ChyqmomChildStatistics compute_chyqmom_child_statistics(const ThreeNodeHyqmom& first_level, double zeroth,
                                                                      const ThreeNodeStatistics& second, bool second_on_boundary, double covariance,
                                                                      double determinant, bool perfectly_correlated);

/**
 * The child statistics of 2D CHyQMOM from the three-node HyQMOM rule of the
 * first coordinate, first_level, the moments M_{0,0}, ..., M_{0,4} of the
 * second coordinate, second_moments, and the cross moment M_{1,1},
 * cross_moment. The second coordinate goes through compute_three_node_hyqmom
 * with options, which records one wheeler_calls, and the statistics of its
 * rule enter the child statistics, so that its moments on or below the
 * boundary take the classical selection. When that rule fails, the result
 * carries its status and message and no children. Otherwise the function
 * computes the covariance and the determinant from the moments and the
 * statistics of the two rules, treats the pair as perfectly correlated when
 * the determinant lies within the rounding bound of its evaluation, and
 * returns the child statistics that the overload for statistics computes from
 * these, with M_{0,0} as the sum of the first level's weights, and with
 * second_on_boundary set when the rule of the second coordinate has two
 * nodes, whose statistics lie on eta = 1 + q^2.
 *
 * The rule of the second coordinate takes second_scale, the coordinate scale
 * of the second coordinate for conditional moments, which a solve produced.
 * The default 0 is for moments that are data.
 *
 * The caller guarantees a successful first_level, computed from moments with
 * the same M_{0,0} as second_moments, and finite moments.
 */
[[nodiscard]] ChyqmomChildStatistics compute_chyqmom_child_statistics(const ThreeNodeHyqmom& first_level, const MomentSet& second_moments,
                                                                      double cross_moment, const WheelerOptions& options, double second_scale = 0.0);

/**
 * The child statistics of the first level of 3D CHyQMOM hold, for each node of
 * the first coordinate u, the conditional statistics of the second coordinate
 * v, second, and of the third coordinate w, third, and the conditional
 * correlation of v and w, correlation, which is the same at every node (Patel,
 * Desjardins & Fox 2019, eq. 30). correlation_limited is set when the quotient
 * of eq. 30 exceeds one in magnitude by more than its rounding bound and the
 * correlation is set to +1 or -1, the case kappa_vw < 1 of that equation,
 * which changes M_{0,1,1}. A quotient within the rounding bound of +1 or -1
 * also gives +1 or -1, but leaves correlation_limited false. A caller reads
 * second.status first and third.status second, since third is not computed
 * when second fails. correlation and correlation_limited carry information
 * only when both are success.
 */
struct ChyqmomPairStatistics
{
    ChyqmomChildStatistics second;
    ChyqmomChildStatistics third;
    double correlation = 0.0;
    bool correlation_limited = false;
};

/**
 * The child statistics of the first level of 3D CHyQMOM (Patel, Desjardins &
 * Fox 2019, section 4.1, eqs. 28 to 32) from the three-node HyQMOM rule of
 * the first coordinate u, first_level, the moments
 * M_{0,0,0}, ..., M_{0,4,0} of the second coordinate v, second_moments, the
 * moments M_{0,0,0}, ..., M_{0,0,4} of the third coordinate w, third_moments,
 * and the cross moments M_{1,1,0}, second_cross_moment, M_{1,0,1},
 * third_cross_moment, and M_{0,1,1}, pair_cross_moment. Eqs. 29, 31 and 32 are
 * the 2D child statistics of each of the pairs (u, v) and (u, w), so second
 * and third come from compute_chyqmom_child_statistics with options, which
 * records one wheeler_calls for each pair, and their children follow the order
 * of the first level's abscissas. When the rule of v fails, w is not
 * computed. The conditional correlation of eq. 30 is the partial covariance
 * C_{0,1,1} - C_{1,1,0} C_{1,0,1} / C_{2,0,0}, or C_{0,1,1} for a first level
 * of one node, divided by the sum over the nodes of u of the weight times the
 * square root of the product of the two conditional variances. A sum of
 * exactly zero gives the correlation 0. A quotient that lies within its
 * rounding bound of +1 or -1, or exceeds one in magnitude by more than the
 * bound, gives +1 or -1, and correlation_limited is set only in the second
 * case. The bound adds the rounding of the numerator and that of the sum
 * through the variances of v and w, each over-estimated from absolute values
 * with the multiplier 100, as the 2D child statistics bound the rounding of
 * their determinant.
 *
 * The pair (u, v) takes second_scale and the pair (u, w) third_scale, the
 * coordinate scales of v and of w for conditional moments, which a solve
 * produced. The default 0 is for moments that are data.
 *
 * The caller guarantees a successful first_level, computed from moments with
 * the same M_{0,0,0} as second_moments and third_moments, and finite moments.
 */
[[nodiscard]] ChyqmomPairStatistics compute_chyqmom_pair_statistics(const ThreeNodeHyqmom& first_level, const MomentSet& second_moments,
                                                                    const MomentSet& third_moments, double second_cross_moment,
                                                                    double third_cross_moment, double pair_cross_moment,
                                                                    const WheelerOptions& options, double second_scale = 0.0,
                                                                    double third_scale = 0.0);

/**
 * Stores multidimensional quadrature data for recursive CQMOM.
 *
 * Fixed results keep rectangular phase-space-order storage. Adaptive
 * branch-specific results keep ragged terminal quadrature arrays and the
 * conditioning path of every terminal node, in deterministic traversal order.
 * This container performs no Wheeler inversion, conditional-moment
 * reconstruction, or phase-space evolution update.
 */
class RecursiveQuadrature
{
public:
    // Fixed storage holds every node of the hierarchy, zero until set. Adaptive
    // storage is empty until the traversal sets the terminal quadrature.
    explicit RecursiveQuadrature(PhaseSpaceHierarchy hierarchy, bool adaptive_branch_counts_enabled = false);
    RecursiveQuadrature(PhaseSpaceHierarchy hierarchy, std::vector<double> weights, std::vector<std::vector<double>> abscissas);

    [[nodiscard]] const PhaseSpaceHierarchy& hierarchy() const noexcept;
    [[nodiscard]] std::size_t number_of_dimensions() const noexcept;
    [[nodiscard]] std::size_t total_nodes() const noexcept;

    [[nodiscard]] const std::vector<double>& weights() const noexcept;
    [[nodiscard]] const std::vector<std::vector<double>>& abscissas() const noexcept;
    [[nodiscard]] bool adaptive_branch_counts_enabled() const noexcept;
    [[nodiscard]] bool has_rectangular_storage() const noexcept;

    [[nodiscard]] const ConditioningPathTable& terminal_paths() const noexcept;

    [[nodiscard]] double weight(const MultiIndex& node_index) const;
    [[nodiscard]] double abscissa(std::size_t dimension, const MultiIndex& node_index) const;
    [[nodiscard]] std::vector<double> node(const MultiIndex& node_index) const;

    void set_weight(const MultiIndex& node_index, double weight);
    void set_abscissa(std::size_t dimension, const MultiIndex& node_index, double value);
    void set_terminal_quadrature(std::vector<double> weights, std::vector<std::vector<double>> abscissas, ConditioningPathTable paths);

    struct Storage
    {
        PhaseSpaceHierarchy hierarchy;
        std::vector<double> weights;
        std::vector<std::vector<double>> abscissas;
        ConditioningPathTable terminal_paths;
    };
    // Moves the hierarchy and the quadrature out, so that the conversion of a
    // reconstruction result into a CqmomResult passes them to its quadrature
    // without copying them. Afterwards only adaptive_branch_counts_enabled()
    // and has_rectangular_storage() remain usable.
    [[nodiscard]] Storage release_storage();

private:
    PhaseSpaceHierarchy hierarchy_;
    std::vector<double> weights_;
    std::vector<std::vector<double>> abscissas_;
    ConditioningPathTable terminal_paths_;
    bool adaptive_branch_counts_enabled_ = false;
    bool rectangular_storage_ = true;
};

enum class RecursiveQuadratureStatus
{
    success,
    invalid_input,
    wheeler_failed,
    conditional_moment_failed
};

struct RecursiveQuadratureMomentDataRequest
{
    PhaseSpaceHierarchy hierarchy;
    CqmomMomentData moments;
    ConditionalMomentOptions conditional_options;
    // `wheeler_options.adaptive` also decides whether branch node counts may
    // adapt: adaptive CQMOM is adaptive throughout.
    WheelerOptions wheeler_options;
    CqmomDiagnosticLevel diagnostic_level = CqmomDiagnosticLevel::none;
    VandermondeSolver conditional_vandermonde_solver = VandermondeSolver::automatic;
    std::vector<CqmomActiveBranchCount> active_branch_counts;
    bool allow_active_branch_count_growth = false;
    CqmomAbscissaBounds coordinate_support;
    // Metadata prepared for the hierarchy and adaptivity of the request, or
    // null to build the branch layouts for this reconstruction.
    const PreparedCqmomMetadata* prepared_metadata = nullptr;
    // A reconstruction that feeds a `CqmomState` asks for the active branch
    // counts it accepts; other callers leave them unrecorded. Only an adaptive
    // reconstruction has counts to record.
    bool record_active_branch_counts = false;
};

struct RecursiveQuadratureBranchDiagnostics
{
    std::size_t conditioning_level = 0;
    ConditioningPath path;
    std::size_t phase_space_dimension = 0;
    std::size_t requested_node_count = 0;
    std::size_t actual_node_count = 0;
    bool adaptive_branch_counts_enabled = false;
    bool adaptive_node_count_reduced = false;
    QuadratureStatus wheeler_status = QuadratureStatus::success;
    ConditionalMomentStatus conditional_moment_status = ConditionalMomentStatus::success;
    ConditionalMomentDiagnostics conditional_moment_diagnostics;
    VandermondeSolver conditional_vandermonde_requested_solver = VandermondeSolver::automatic;
    VandermondeSolver conditional_vandermonde_selected_solver = VandermondeSolver::dense;
    std::string message;
    bool bounded_support_checked = false;
    bool bounded_support_interval_present = false;
    AbscissaBounds bounded_support_interval{0.0, 0.0};
    std::optional<std::size_t> bounded_previous_active_node_count;
    std::size_t bounded_candidate_node_count = 0;
    std::string bounded_candidate_attempt_type;
    std::size_t bounded_accepted_fallback_node_count = 0;
    std::vector<double> bounded_returned_nodes;
    std::vector<double> bounded_returned_weights;
    // The flags of CHyQMOM are set on the record of the chyqmom level that
    // computed the statistics they describe, as CqmomDiagnostics documents
    // them.
    bool chyqmom_limited = false;
    bool chyqmom_projected = false;
    bool chyqmom_third_limited = false;
    bool chyqmom_third_projected = false;
    bool chyqmom_correlation_limited = false;
};

struct RecursiveQuadratureResult
{
    RecursiveQuadrature quadrature;
    RecursiveQuadratureStatus status = RecursiveQuadratureStatus::success;
    std::string message;
    std::vector<RecursiveQuadratureBranchDiagnostics> diagnostics;
    ConditioningPath failed_path;
    std::size_t failed_conditioning_level = 0;
    // One entry per accepted branch when an adaptive request records active
    // branch counts, ordered by parent path: the order in which the terminal
    // paths visit the branches. Only a successful result has the complete list;
    // after a failure it holds the branches accepted before it.
    std::vector<CqmomActiveBranchCount> active_branch_counts;

    [[nodiscard]] bool ok() const noexcept
    {
        return status == RecursiveQuadratureStatus::success;
    }
};

/**
 * Construct recursive CQMOM quadrature from CQMOM moment data.
 *
 * The moment data must carry the canonical CQMOM moment layout of `hierarchy`,
 * whose indices are in phase-space dimension order; this entry point checks
 * that. Traversal follows `hierarchy.conditioning_order()`. Internally,
 * branch-local moment slices are ordered by conditioning level, so Wheeler
 * consumes the leading axis of that conditioning-order slice, not necessarily
 * phase-space dimension 0. Fixed-mode output uses rectangular
 * phase-space-order storage. Adaptive branch-count output uses ragged terminal
 * quadrature arrays with the conditioning path of every terminal node.
 */
[[nodiscard]] RecursiveQuadratureResult compute_recursive_quadrature_from_moment_data(const RecursiveQuadratureMomentDataRequest& request);

/**
 * Construct recursive CQMOM quadrature from QMOMKit-owned CQMOM moment data.
 *
 * The caller guarantees that immutable layout metadata has already been
 * validated through a QMOMKit-owned case/state construction path. This skips
 * repeated layout/hierarchy validation, but still validates changing moment
 * values and numerical options before the recursion.
 */
[[nodiscard]] RecursiveQuadratureResult compute_recursive_quadrature_from_trusted_moment_data(const RecursiveQuadratureMomentDataRequest& request);

} // namespace qmomkit::internal
