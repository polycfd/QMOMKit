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
Writes chyqmom_coordinates.inc. Requires mpmath. Run it with -B, so that
importing chyqmom_child_statistics.py and chyqmom_pair_statistics.py leaves no
__pycache__ beside them.

    python3 -B chyqmom_coordinates.py
"""

from fractions import Fraction as F
from itertools import permutations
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


def main():
    lines = ["// Generated by chyqmom_coordinates.py; do not edit.", ""]
    for block in (gaussian_lines(), point_set_lines(), seeded_lines(), trivariate_gaussian_lines(), three_coordinate_point_set_lines(),
                  three_coordinate_seeded_lines()):
        lines += block + [""]
    Path(__file__).with_suffix(".inc").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
