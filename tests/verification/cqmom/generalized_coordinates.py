"""Generate the references of generalized_coordinates.cpp.

Three sets of weighted points in two dimensions. In each, x is classical with
n = 2 at exactly two points, so that its nodes are those points, and y is
generalized with n = 2 and N_G = 6, at four weighted points in each branch:
with the normal continuation, with the gamma continuation on its default
support [0, the largest double], and with the beta continuation on the given
bounds [-1, 4]. Every raw moment is exactly a double. For each set, the raw
moment tensor over the moment extents of its hierarchy and the terminal nodes
of the CQMOM quadrature reconstructed from those moments: in each branch, the
GQMOM rule of the moments of its points, from the reference functions of
tests/verification/qmom/generalized_quadrature_exact.py, which compute the
recurrence and the continuation in exact rational arithmetic and the Gauss
quadrature of the Jacobi matrix with mpmath at 50 digits.

The script asserts that the decisions QMOMKit takes on the conditional
moments in double are not marginal. Every sigma(k, k), k = 1, 2, exceeds a
thousandfold its rounding bound at the coordinate scale of y. The weights of
the classical two-node rule of each branch are far from rmin. The cases of
the beta continuation are taken with a margin, and the nodes of the gamma and
beta rules lie inside their supports with a margin. Prints the C++ arrays
stored in the test. Requires mpmath.

    python3 generalized_coordinates.py
"""

import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qmom"))
import generalized_quadrature_exact as gqmom  # noqa: E402

EPS = F(1, 2**52)
RMIN = 1.0e-10
EXTENTS = (4, 5)
N = 2
N_G = 6


def q(value):
    return mp.mpf(value.numerator) / value.denominator


def tensor(points):
    # The raw moments sum_j W_j x_j^p y_j^r, flattened with the last index
    # fastest, as qmomkit::flatten_multi_index. Each must be exactly a double.
    values = []
    for p in range(EXTENTS[0]):
        for r in range(EXTENTS[1]):
            value = sum(w * x**p * y**r for w, x, y in points)
            assert F(float(value)) == value, (p, r)
            values.append(value)
    return values


def coordinate_scale(values):
    # The coordinate scale sqrt(m_2 / m_0) of the marginal of y, rounded to
    # double, as src/coordinate_scales.cpp computes it.
    return F(float(mp.sqrt(q(values[2] / values[0]))))


def assert_decisions(m, scale):
    # The conditional moments have m_0 = 1. QMOMKit selects two base nodes and
    # continues them: sigma(1, 1) and sigma(2, 2) lie far above their rounding
    # bounds 100 eps max(bound, m_0 s^(2k)), and the classical two-node rule
    # passes the rmin test with a margin.
    _, _, diagonal = gqmom.recurrence(m, N)
    for k in range(1, N + 1):
        tau = max(diagonal[k][1], 100 * EPS * m[0] * scale ** (2 * k))
        assert diagonal[k][0] > 1000 * tau, k
    _, w = gqmom.classical(m, N)
    assert min(w) / max(w) > 10 * RMIN


def generalized_rule(m, continuation, bounds):
    # The GQMOM rule of the conditional moments m_0, ..., m_4 from n = 2 base
    # nodes, whose nodes lie inside the support of a bounded continuation with
    # a margin far beyond the tolerance of the bounds check.
    if continuation == "normal":
        x, w = gqmom.generalized(m, N, N_G, 1, N)
    elif continuation == "gamma":
        x, w = gqmom.gamma(m, N, N_G, bounds[0], N)
    else:
        _, _, choices = gqmom.beta_recurrence(m, N, N_G, bounds[0], bounds[1], N)
        assert all(margin > 1.0e-6 for _, _, margin in choices)
        x, w = gqmom.beta(m, N, N_G, bounds[0], bounds[1], N)
    if continuation != "normal":
        margin = 1.0e-9 * max(abs(v) for v in x)
        assert x[0] - q(bounds[0]) > margin
        assert q(bounds[1]) - x[-1] > margin
    return x, w


def case(branches, continuation, bounds):
    # Each branch is (x, W, [(local weight, y)]), with local weights summing to
    # one, so that the conditional moments of y in the branch are the moments
    # of its points.
    values = tensor([(W * v, x, y) for x, W, ys in branches for v, y in ys])
    scale = coordinate_scale(values)
    terminals = []
    for i, (x, W, ys) in enumerate(branches):
        assert sum(v for v, _ in ys) == 1
        m = [sum(v * y**r for v, y in ys) for r in range(2 * N + 1)]
        assert_decisions(m, scale)
        nodes, weights = generalized_rule(m, continuation, bounds)
        terminals += [((i, a), q(W) * weights[a], (q(x), nodes[a])) for a in range(N_G)]
    return values, terminals


def normal():
    return case(
        [
            (F(-1, 2), F(3, 8), [(F(1, 4), F(-1)), (F(1, 4), F(0)), (F(1, 4), F(1, 2)), (F(1, 4), F(2))]),
            (F(3, 2), F(5, 8), [(F(1, 8), F(-3, 2)), (F(3, 8), F(-1, 2)), (F(3, 8), F(1)), (F(1, 8), F(5, 2))]),
        ],
        "normal",
        None,
    )


def gamma():
    return case(
        [
            (F(-1, 2), F(3, 8), [(F(1, 4), F(1, 4)), (F(1, 4), F(1, 2)), (F(1, 4), F(1)), (F(1, 4), F(2))]),
            (F(3, 2), F(5, 8), [(F(1, 8), F(1, 2)), (F(3, 8), F(1)), (F(3, 8), F(3, 2)), (F(1, 8), F(3))]),
        ],
        "gamma",
        (F(0), F(gqmom.MAX_DOUBLE)),
    )


def beta():
    return case(
        [
            (F(-1, 2), F(3, 8), [(F(1, 4), F(-1, 2)), (F(1, 4), F(0)), (F(1, 4), F(1, 2)), (F(1, 4), F(2))]),
            (F(3, 2), F(5, 8), [(F(1, 8), F(-1, 2)), (F(3, 8), F(1, 2)), (F(3, 8), F(1)), (F(1, 8), F(5, 2))]),
        ],
        "beta",
        (F(-1), F(4)),
    )


def main():
    mp.mp.dps = 50
    fmt = lambda values: ", ".join(repr(float(v)) for v in values)
    for name, build in [("normal", normal), ("gamma", gamma), ("beta", beta)]:
        values, terminals = build()
        print(f"const std::vector<double> {name}_moments{{{fmt(values)}}};")
        print(f"const std::vector<ReferenceNode> {name}_nodes{{")
        for path, weight, abscissas in terminals:
            print(f"    {{{{{path[0]}, {path[1]}}}, {float(weight)!r}, {{{fmt(abscissas)}}}}},")
        print("};")


if __name__ == "__main__":
    main()
