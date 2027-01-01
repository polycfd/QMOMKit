"""Generate the references of chyqmom_coordinates.cpp.

The inputs and the child statistics of the papers' form come from
chyqmom_child_statistics.py beside this script, which computes every input
moment in exact rational arithmetic and rounds it to double once:
- the correlated Gaussians, with their central moments of degree at most 5
  from Isserlis' theorem;
- the four sets of weighted points, with the terminal nodes of the papers'
  form at 50 digits: the three-node rule of Fox, Laurent & Vie (2018, eqs. 16
  and 19) for the first coordinate, the child statistics of
  chyqmom_child_statistics.py, and the same rule for each child, with one node
  for a child of zero variance and two nodes for children whose statistics
  the projection put on eta = 1 + q^2;
- the seeded mixtures of two Gaussians, with whether the papers' form limits
  and whether it projects the child statistics, with u first and with v
  first.
The inputs of three chyqmom coordinates and the paper's form come from
chyqmom_pair_statistics.py, which computes them likewise:
- the trivariate Gaussians, with their central moments of total degree at
  most 5 from Isserlis' theorem;
- the seven sets of weighted points, with the terminal nodes and the flags of
  the paper's form at 50 digits (Patel, Desjardins & Fox 2019, section 4.1
  and Appendix A);
- the seeded mixtures of two trivariate Gaussians, with the flags of the
  paper's form in each of the six conditioning orders.
Under classical coordinates before the chyqmom coordinates:
- joint Gaussians of a classical coordinate and two or three chyqmom
  coordinates, with their raw moments from Stein's lemma in exact rational
  arithmetic: the moments that a layout under a classical coordinate of node
  count 4 reads, and the joint moments of order at most 5 in the chyqmom
  coordinates and at most 7 in all;
- clusters of the point sets above at values of one or two classical
  coordinates near zero, with the terminal points and the flags of the papers'
  form of each cluster at 50 digits.
Writes chyqmom_coordinates.inc. Requires mpmath. Run it with -B, so that
importing chyqmom_child_statistics.py and chyqmom_pair_statistics.py leaves no
__pycache__ beside them.

    python3 -B chyqmom_coordinates.py
"""

from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path

import mpmath as mp

import chyqmom_pair_statistics as pair
from chyqmom_child_statistics import (POINT_SETS, block_moments, central_moments, fmt, gaussian_lines, moment_initializer, papers_form,
                                      points_raw, seeded_mixtures, to_mp)


def three_node_rule(mean, variance, skewness, flatness, on_boundary=False):
    """The three-node rule of Fox, Laurent & Vie (2018, eqs. 16 and 19) of the
    given statistics, as (abscissas, weights) with weights that sum to one. A
    zero variance gives one node at the mean. With on_boundary, the statistics
    lie on eta = 1 + q^2, where the middle weight 1 - 1 / (eta - q^2) is zero,
    so the rule keeps the two outer nodes with eta - q^2 = 1, rather than
    relying on the rounding of eta - q^2 at 50 digits."""
    if variance == 0:
        return [mean], [mp.mpf(1)]
    sigma = mp.sqrt(variance)
    spread = mp.mpf(1) if on_boundary else flatness - skewness**2
    root = mp.sqrt(4 * spread + skewness**2)
    abscissas = [mean + sigma * (skewness - root) / 2, mean, mean + sigma * (skewness + root) / 2]
    weights = [(1 + skewness / root) / (2 * spread), 1 - 1 / spread, (1 - skewness / root) / (2 * spread)]
    kept = [0, 2] if on_boundary else [0, 1, 2]
    return [abscissas[k] for k in kept], [weights[k] for k in kept]


def papers_terminal_nodes(raw):
    """The terminal weights and abscissas of the papers' form, the first level
    in increasing order of u and the nodes of each child in increasing order
    of v, with the flags of the child statistics."""
    m00 = raw(0, 0)
    c = central_moments(raw)
    c20 = to_mp(c(2, 0))
    first_u, first_w = three_node_rule(to_mp(raw(1, 0) / m00), c20, to_mp(c(3, 0)) / c20**1.5, to_mp(c(4, 0)) / c20**2)
    children, limited, projected = papers_form(raw)
    weights, u, v = [], [], []
    # The children of the point sets lie on eta = 1 + q^2 exactly when the
    # projection acts.
    for node_u, node_w, child in zip(first_u, first_w, children):
        child_v, child_w = three_node_rule(*child, on_boundary=projected)
        for abscissa, weight in zip(child_v, child_w):
            weights.append(to_mp(m00) * node_w * weight)
            u.append(node_u)
            v.append(abscissa)
    return weights, u, v, limited, projected


def point_set_lines():
    lines = ["const std::vector<PointSetCase> point_set_cases{"]
    for name, w, u, v in POINT_SETS:
        raw = points_raw(w, u, v)
        weights, nodes_u, nodes_v, limited, projected = papers_terminal_nodes(raw)
        lines.append(f"    {{\"{name}\", {moment_initializer(block_moments(raw))}, {str(limited).lower()}, {str(projected).lower()},")
        lines.append(f"     {{{fmt(weights)}}},")
        lines.append(f"     {{{fmt(nodes_u)}}},")
        lines.append(f"     {{{fmt(nodes_v)}}}}},")
    lines.append("};")
    return lines


def seeded_lines():
    lines = ["const std::vector<SeededCase> seeded_cases{"]
    for raw in seeded_mixtures(200):
        flags = []
        for moments in (raw, lambda i, j, raw=raw: raw(j, i)):
            _, limited, projected = papers_form(moments)
            flags += [str(limited).lower(), str(projected).lower()]
        lines.append(f"    {{{moment_initializer(block_moments(raw))}, {', '.join(flags)}}},")
    lines.append("};")
    return lines


def trivariate_gaussian_lines():
    lines = ["const std::vector<TrivariateGaussianCase> trivariate_gaussian_cases{"]
    for sigma, (r_uv, r_uw, r_vw), mean, m000 in pair.GAUSSIANS:
        r = [[F(1), r_uv, r_uw], [r_uv, F(1), r_vw], [r_uw, r_vw, F(1)]]
        cov = [[r[a][b] * sigma[a] * sigma[b] for b in range(3)] for a in range(3)]
        central = pair.isserlis(cov)
        raw = pair.raw_from_central(m000, mean, central)
        table = ", ".join(f"{{{i}, {j}, {k}, {float(central(i, j, k))!r}}}" for i in range(6) for j in range(6 - i) for k in range(6 - i - j))
        lines.append(f"    {{{{{fmt(sigma)}}}, {pair.moments_initializer(raw)},")
        lines.append(f"     {{{table}}}}},")
    lines.append("};")
    return lines


def three_coordinate_point_set_lines():
    # The terminal points of the paper's form as u, v, w and the weight, the
    # first level in increasing order of u, the nodes of v at each node of u
    # in increasing order of v, and the nodes of w likewise.
    lines = ["const std::vector<ThreeCoordinatePointSetCase> three_coordinate_point_set_cases{"]
    for name, w, u, v, x in pair.POINT_SETS:
        raw = pair.points_raw(w, u, v, x)
        points, flags, _, _ = pair.papers_form(raw, [])
        assert flags == pair.EXPECTED_FLAGS[name], (name, flags)
        table = ", ".join(f"{{{fmt(point)}}}" for point in points)
        lines.append(f"    {{\"{name}\", {pair.moments_initializer(raw)}, {{{pair.flags_initializer(flags)}}},")
        lines.append(f"     {{{table}}}}},")
    lines.append("};")
    return lines


def reordered(raw, order):
    # The moments of the coordinates in the conditioning order: coordinate d
    # of the result is coordinate order[d] of raw.
    def moment(*exponents):
        index = [0, 0, 0]
        for d, exponent in enumerate(exponents):
            index[order[d]] = exponent
        return raw(*index)

    return moment


def three_coordinate_seeded_lines():
    # The flags of the paper's form in each conditioning order, the orders in
    # lexicographic order from 0, 1, 2, as std::next_permutation visits them.
    lines = ["const std::vector<ThreeCoordinateSeededCase> three_coordinate_seeded_cases{"]
    changing = 0
    for raw in pair.seeded_mixtures(200):
        flags_by_order = []
        for order in permutations((0, 1, 2)):
            _, flags, _, _ = pair.papers_form(reordered(raw, order), [])
            flags_by_order.append(flags)
        # second projected, third projected, correlation limited, middle projected
        changing += any(flags_by_order[0][k] for k in (1, 3, 4, 6))
        entries = ", ".join(f"{{{pair.flags_initializer(flags)}}}" for flags in flags_by_order)
        lines.append(f"    {{{pair.moments_initializer(raw)}, {{{entries}}}}},")
    lines.append("};")
    print(f"seeded inputs of three coordinates whose branches change a moment in the order 0, 1, 2: {changing}")
    return lines


# --- Classical coordinates before the chyqmom coordinates ---------------------

def gaussian_raw(mean, cov):
    # E[prod X_d^e_d] of a Gaussian with the given mean and covariance matrix,
    # in any dimension, from Stein's lemma, E[X_d f] = mean_d E[f]
    # + sum_c cov(d, c) E[df/dX_c], in exact rational arithmetic.
    memo = {}

    def raw(*exponents):
        if all(order == 0 for order in exponents):
            return F(1)
        if exponents not in memo:
            d = next(k for k, order in enumerate(exponents) if order > 0)
            lowered = list(exponents)
            lowered[d] -= 1
            value = mean[d] * raw(*lowered)
            for c, order in enumerate(lowered):
                if order > 0:
                    twice = list(lowered)
                    twice[c] -= 1
                    value += cov[d][c] * order * raw(*twice)
            memo[exponents] = value
        return memo[exponents]

    return raw


def positive_definite(cov):
    # Sylvester's criterion: every leading minor is positive.
    for size in range(1, len(cov) + 1):
        rows = [list(row[:size]) for row in cov[:size]]
        determinant = F(1)
        for k in range(size):
            if rows[k][k] == 0:
                return False
            determinant *= rows[k][k]
            for r in range(k + 1, size):
                factor = rows[r][k] / rows[k][k]
                rows[r] = [a - factor * b for a, b in zip(rows[r], rows[k])]
        if determinant <= 0:
            return False
    return True


# The mean and covariance of a classical coordinate x and three chyqmom
# coordinates u, v and w, with binary entries. Two chyqmom coordinates take
# the leading entries of the mean and the leading three rows and columns of
# the covariance.
JOINT_GAUSSIANS = [
    ([F(1, 2), F(1), F(-1, 2), F(1, 4)], [[F(1), F(1, 2), F(-1, 4), F(1, 4)], [F(1, 2), F(1), F(1, 4), F(0)], [F(-1, 4), F(1, 4), F(3, 4), F(1, 8)],
                                          [F(1, 4), F(0), F(1, 8), F(1, 2)]]),
    ([F(-1, 4), F(2), F(3, 4), F(-1)], [[F(1, 2), F(1, 4), F(1, 8), F(-1, 8)], [F(1, 4), F(3, 2), F(-1, 2), F(1, 4)], [F(1, 8), F(-1, 2), F(1), F(1, 4)],
                                        [F(-1, 8), F(1, 4), F(1, 4), F(3, 4)]]),
]
PARENT_NODE_COUNT = 4


def chyqmom_set(chyqmom_count):
    # The moments of CHyQMOM as orders of the chyqmom coordinates: M0, the
    # orders 1 to 4 of each, and the cross moment of every pair.
    orders = [tuple([0] * chyqmom_count)]
    for c in range(chyqmom_count):
        for k in range(1, 5):
            orders.append(tuple(k if d == c else 0 for d in range(chyqmom_count)))
    for a in range(chyqmom_count):
        for b in range(a + 1, chyqmom_count):
            orders.append(tuple(1 if d in (a, b) else 0 for d in range(chyqmom_count)))
    return orders


def parent_moment_initializer(orders, value):
    padded = list(orders) + [0] * (4 - len(orders))
    return f"{{{{{', '.join(str(order) for order in padded)}}}, {float(value)!r}}}"


def joint_gaussian_lines():
    lines = ["const std::vector<JointGaussianCase> joint_gaussian_cases{"]
    for chyqmom_count in (2, 3):
        for mean, cov in JOINT_GAUSSIANS:
            dimensions = 1 + chyqmom_count
            mean = mean[:dimensions]
            cov = [row[:dimensions] for row in cov[:dimensions]]
            assert positive_definite(cov)
            raw = gaussian_raw(mean, cov)
            inputs = [((k,) + tuple([0] * chyqmom_count)) for k in range(2 * PARENT_NODE_COUNT)]
            inputs += [(k,) + orders for k in range(PARENT_NODE_COUNT) for orders in chyqmom_set(chyqmom_count)[1:]]
            reproduced = []
            for exponents in product(range(8), repeat=dimensions):
                if sum(exponents[1:]) <= 5 and sum(exponents) <= 7:
                    reproduced.append(exponents)
            sigma = [mp.sqrt(to_mp(cov[d][d])) for d in range(dimensions)]
            lines.append(f"    {{{chyqmom_count}, {{{fmt(mean)}}}, {{{fmt(sigma)}}},")
            lines.append(f"     {{{', '.join(parent_moment_initializer(orders, raw(*orders)) for orders in inputs)}}},")
            lines.append(f"     {{{', '.join(parent_moment_initializer(orders, raw(*orders)) for orders in reproduced)}}}}},")
    lines.append("};")
    return lines


def cluster_initializer(parent, weight, point_set, chyqmom_count):
    # A cluster of a point set at the given parent values, with the weights of
    # its points multiplied by the cluster's weight, and the terminal points
    # and the flags of the papers' form for its moments. The terminal points
    # are the chyqmom abscissas and the weight, in the order of the
    # reconstruction: the first level in increasing order of its coordinate
    # and the nodes of each child in increasing order of theirs.
    if chyqmom_count == 2:
        _, w, u, v = point_set
        w = [weight * x for x in w]
        weights, nodes_u, nodes_v, limited, projected = papers_terminal_nodes(points_raw(w, u, v))
        points = [[a, b, c] for a, b, c in zip(nodes_u, nodes_v, weights)]
        flags = (limited, projected, False, False, False, False, False)
        abscissas = [u, v]
    else:
        name, w, u, v, x = point_set
        w = [weight * value for value in w]
        points, flags, _, _ = pair.papers_form(pair.points_raw(w, u, v, x), [])
        assert flags == pair.EXPECTED_FLAGS[name], (name, flags)
        abscissas = [u, v, x]
    table = ", ".join(f"{{{fmt(point)}}}" for point in points)
    chyqmom = ", ".join(f"{{{fmt(values)}}}" for values in abscissas)
    return (f"{{{{{fmt(parent)}}}, {{{fmt(w)}}}, {{{chyqmom}}}, {{{pair.flags_initializer(flags)}}},\n"
            f"          {{{table}}}}}")


# The clusters under one or two classical coordinates, in the order of the
# parent nodes: by the value of the first parent, then of the second.
CLUSTER_CASES = [
    # parent node counts, chyqmom count, clusters as (parent values, weight, point set)
    ([4], 2, [([F(-3, 4)], F(1, 2), 0), ([F(-1, 4)], F(1, 4), 1), ([F(1, 2)], F(3, 4), 2), ([F(1)], F(3, 8), 3)]),
    ([4], 3, [([F(-3, 4)], F(1, 2), 0), ([F(-1, 4)], F(1, 4), 1), ([F(1, 2)], F(3, 4), 2), ([F(1)], F(3, 8), 3)]),
    ([3], 3, [([F(-1, 2)], F(1, 2), 4), ([F(1, 4)], F(1, 4), 5), ([F(1)], F(3, 4), 6)]),
    ([2, 2], 2, [([F(-1, 2), F(-1, 4)], F(1, 2), 0), ([F(-1, 2), F(3, 4)], F(1, 4), 1), ([F(1), F(-1, 4)], F(3, 4), 2), ([F(1), F(3, 4)], F(3, 8), 3)]),
    ([2, 2], 3, [([F(-1, 2), F(-1, 4)], F(1, 2), 0), ([F(-1, 2), F(3, 4)], F(1, 4), 1), ([F(1), F(-1, 4)], F(3, 4), 4), ([F(1), F(3, 4)], F(3, 8), 6)]),
]


def cluster_lines():
    lines = ["const std::vector<ClusterCase> cluster_cases{"]
    for parent_node_counts, chyqmom_count, clusters in CLUSTER_CASES:
        sets = POINT_SETS if chyqmom_count == 2 else pair.POINT_SETS
        entries = ",\n         ".join(cluster_initializer(parent, weight, sets[index], chyqmom_count) for parent, weight, index in clusters)
        lines.append(f"    {{{{{', '.join(str(n) for n in parent_node_counts)}}}, {chyqmom_count},")
        lines.append(f"     {{{entries}}}}},")
    lines.append("};")
    return lines


def main():
    lines = ["// Generated by chyqmom_coordinates.py; do not edit.", ""]
    for block in (gaussian_lines(), point_set_lines(), seeded_lines(), trivariate_gaussian_lines(), three_coordinate_point_set_lines(),
                  three_coordinate_seeded_lines(), joint_gaussian_lines(), cluster_lines()):
        lines += block + [""]
    Path(__file__).with_suffix(".inc").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
