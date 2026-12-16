#pragma once

#include "qmomkit/abscissa_bounds.hpp"
#include "qmomkit/moment_set.hpp"
#include "qmomkit/qmom.hpp"
#include "qmomkit/quadrature.hpp"
#include "qmomkit/wheeler.hpp"

#include <cstddef>

namespace qmomkit::internal
{

struct GeneralizedQuadrature
{
    Quadrature1D quadrature;
    // The number k of nodes of the classical quadrature on which the result
    // rests, 0 on failure.
    std::size_t base_node_count = 0;
    // The classical quadrature of k nodes on which a continued result rests.
    // Empty when the result is itself that classical quadrature, and on
    // failure.
    Quadrature1D classical;
};

/**
 * GQMOM reconstruction (Fox, Laurent & Passalacqua 2023) from m_0, ..., m_{2N},
 * N = node_count, with the N_G = generalized.node_count nodes of the continued
 * recurrence. Only the normal continuation reads nu. The gamma, lognormal and
 * beta continuations, which need their bounds, go through
 * compute_bounded_generalized_quadrature(...) instead. Adaptive mode takes the
 * classical selection of compute_quadrature(...) for N nodes, with rmin and
 * eabs, and fixed mode the classical N-node checks. The k-node quadrature found
 * is continued to N_G nodes when sigma(k, k) exceeds its rounding bound tau_k,
 * and returned as it is when sigma(k, k) is zero within tau_k. Below -tau_k,
 * fixed mode is not_realizable and adaptive mode returns the classical
 * quadrature. A non-finite sigma(k, k) or tau_k is not_realizable in fixed
 * mode. In adaptive mode, an overflowed +-inf returns the classical quadrature
 * and a NaN is not_realizable. For conditional moments, which a solve produced
 * from other moments, coordinate_scale is the scale of their coordinate. The
 * rounding bounds tau_k allow for it as compute_conditional_quadrature(...)
 * does, both in the classical selection and in the decision to continue. A
 * zero scale treats the moments as data, as QMOM does. With
 * exact_base_node_count, a reconstruction whose classical selection finds
 * 1 <= k < N base nodes is not_realizable, without a continuation.
 */
[[nodiscard]] GeneralizedQuadrature compute_generalized_quadrature(const MomentSet& moments, std::size_t node_count, const WheelerOptions& options,
                                                                   const GeneralizedOptions& generalized, bool exact_base_node_count,
                                                                   double coordinate_scale = 0.0);

/**
 * compute_generalized_quadrature(...) within abscissa bounds, which give the
 * gamma and lognormal continuations their lower bound and the beta continuation
 * its interval. As for bounded classical QMOM, a reconstruction is accepted
 * when it succeeds with every node inside the bounds. Fixed mode is
 * not_realizable otherwise. When a reconstruction is rejected, adaptive mode
 * tries again with one node fewer than the base node count of the rejected
 * reconstruction, down to one node, and returns the first reconstruction
 * accepted or the last failure. With exact_base_node_count, the base node count
 * must be N: a smaller one is not continued, a rejected reconstruction is not
 * retried, and the result is not_realizable instead. Every reconstruction
 * tried uses coordinate_scale.
 */
[[nodiscard]] GeneralizedQuadrature compute_bounded_generalized_quadrature(const MomentSet& moments, std::size_t node_count,
                                                                           const WheelerOptions& options, const GeneralizedOptions& generalized,
                                                                           AbscissaBounds bounds, bool exact_base_node_count,
                                                                           double coordinate_scale = 0.0);

} // namespace qmomkit::internal
