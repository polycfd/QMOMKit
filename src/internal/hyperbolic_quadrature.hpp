#pragma once

#include "qmomkit/moment_set.hpp"
#include "qmomkit/quadrature.hpp"
#include "qmomkit/wheeler.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace qmomkit::internal
{

/**
 * HyQMOM reconstruction (Fox & Laurent 2022) from m_0, ..., m_{2n}, n =
 * node_count, on the real line: the n + 1 nodes of J_{n+1} when the rounding
 * test finds the moments inside the realizable set. Otherwise adaptive mode
 * returns the classical quadrature that compute_quadrature(...) returns for n
 * nodes, and fixed mode is not_realizable. rmin and eabs apply only to that
 * classical quadrature. The coordinate scale is zero, as in compute_quadrature(...).
 */
[[nodiscard]] Quadrature1D compute_hyperbolic_quadrature(const MomentSet& moments, std::size_t node_count, const WheelerOptions& options);

/**
 * HyQMOM reconstruction of conditional moments, which a solve produced from
 * other moments, as `compute_hyperbolic_quadrature(...)` does for moments
 * that are data. The rounding test of the recurrence allows for
 * `coordinate_scale`, the scale of their coordinate, as
 * `compute_conditional_quadrature(...)` does. A zero scale gives
 * `compute_hyperbolic_quadrature(...)`.
 */
[[nodiscard]] Quadrature1D compute_hyperbolic_conditional_quadrature(const MomentSet& moments, std::size_t node_count, const WheelerOptions& options,
                                                                     double coordinate_scale);

/**
 * The mean, the variance C_2, the skewness q = C_3 / C_2^(3/2) and the flatness
 * eta = C_4 / C_2^2 of a distribution. compute_three_node_hyqmom returns the
 * statistics of its quadrature, and three_node_hyqmom_from_statistics builds
 * the three-node rule from given statistics. With a zero variance, the
 * skewness and flatness carry no information.
 */
struct ThreeNodeStatistics
{
    double mean = 0.0;
    double variance = 0.0;
    double skewness = 0.0;
    double flatness = 1.0;
};

/**
 * A three-node HyQMOM reconstruction and the statistics of its quadrature,
 * which carry information only when the quadrature succeeded.
 */
struct ThreeNodeHyqmom
{
    Quadrature1D quadrature;
    ThreeNodeStatistics statistics;
};

/**
 * Three-node HyQMOM of Fox, Laurent & Vie (2018, section 2.4, eqs. 16-19) from
 * m_0, ..., m_4, the rule that CHyQMOM (2018, section 4) applies to each
 * coordinate. It is not the hyperbolic family, the HyQMOM of Fox & Laurent
 * (2022). Its closure C_5 = (C_3 / C_2^2) (2 C_2 C_4 - C_3^2) (2018, eq. 17)
 * puts the middle node at the mean, and the two closures agree only for
 * symmetric moments. The rule is the Gauss rule of J_3 with a_2 = a_0, and
 * moments beyond m_4 are not read. Adaptive mode returns the classical
 * quadrature for moments on or below the boundary, with rmin and eabs applied
 * to that quadrature only, and fixed mode requires three nodes, as in
 * compute_hyperbolic_conditional_quadrature(moments, 2, options,
 * coordinate_scale). coordinate_scale is the scale of the coordinate of
 * conditional moments, which a solve produced, and enters the rounding test
 * of the recurrence. The default 0 is for moments that are data. The
 * statistics are those of the returned quadrature. For three nodes they come
 * from the recurrence: the mean a_0, the variance b_1,
 * q = (a_1 - a_0) / sqrt(b_1) and eta = 1 + q^2 + b_2 / b_1.
 */
[[nodiscard]] ThreeNodeHyqmom compute_three_node_hyqmom(const MomentSet& moments, const WheelerOptions& options, double coordinate_scale = 0.0);

/**
 * The three-node HyQMOM rule of compute_three_node_hyqmom, built from the mean,
 * variance, skewness q and flatness eta of a distribution instead of its
 * moments, with weights that sum to one. A zero variance gives one node at the
 * mean, and the skewness and flatness are not read. With on_boundary, the
 * statistics lie on eta = 1 + q^2, and the result is the two-node rule of the
 * mean, variance and skewness, with the flatness not read. Otherwise the
 * result is the three nodes of the 2018 closure. The function makes no
 * rounding test and checks no input. The values read must be finite, the
 * variance non-negative, and eta greater than 1 + q^2 unless on_boundary is
 * set.
 */
[[nodiscard]] Quadrature1D three_node_hyqmom_from_statistics(const ThreeNodeStatistics& statistics, bool on_boundary);

struct HyperbolicCharacteristicSpeeds
{
    std::vector<double> speeds;
    std::vector<double> weights;
    double closure_moment = 0.0;
    QuadratureStatus status = QuadratureStatus::success;
    std::string message;
};

/**
 * The characteristic speeds, in ascending order, of the moment system of free
 * transport closed by HyQMOM with node count n = node_count at the moments
 * m_0, ..., m_{2n}: those of the quadrature that compute_hyperbolic_quadrature
 * reconstructs from the same moments and options.
 * - n + 1 nodes: the 2n + 1 eigenvalues of J_n and K_{n+1}. K_{n+1} adds to
 *   J_n the closure a_n of compute_hyperbolic_quadrature on the diagonal and
 *   the square root of beta_n = (2n + 1) b_n / n beside it (Fox & Laurent
 *   2022, eqs. 4.17 and 4.18).
 * - the classical quadrature of k <= n nodes of adaptive mode: the 2k + 1
 *   speeds of the k-point system on its boundary, beta_k = 0, its k
 *   abscissas, each twice, and their arithmetic mean. For k = n, these are the
 *   boundary speeds of Fox & Laurent 2022, Remark 4.9. For k = 1, all three
 *   speeds are the abscissa.
 *
 * weights[i] is the weight of speeds[i], and closure_moment is m_{2n+1} of the
 * quadrature. The speeds with their weights have the moments m_0, ...,
 * m_{2n+1} of the quadrature. For n + 1 nodes, the weights are (n + 1) /
 * (2n + 1) times the Gauss weights of J_n and n / (2n + 1) times those of
 * K_{n+1}. For a classical quadrature of k nodes, the copy of each abscissa
 * from J_k has (k + 1) / (2k + 1) of its weight, the copy from K_{k+1} has
 * k / (2k + 1), and the mean has weight zero. The copy from K_{k+1} comes
 * first for an abscissa below the mean and second otherwise, as the weights
 * of k + 1 nodes do near the boundary for an abscissa that differs from the
 * mean. At an abscissa equal to the mean, as for one node, the weights of
 * k + 1 nodes share the three equal speeds differently, with the same sum.
 *
 * Where the reconstruction fails, its status and message are returned with no
 * speeds and weights and a zero closure moment. The status is also
 * not_realizable, with the same empty result, when an eigenvalue computation
 * does not converge or a speed or the closure moment is too large for a
 * double.
 */
[[nodiscard]] HyperbolicCharacteristicSpeeds compute_hyperbolic_characteristic_speeds(const MomentSet& moments, std::size_t node_count,
                                                                                      const WheelerOptions& options);

} // namespace qmomkit::internal
