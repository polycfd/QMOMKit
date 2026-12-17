"""Generate the references of generalized_coordinates.cpp.

Generalized last coordinates. Three sets of weighted points in two dimensions.
In each, x is classical with n = 2 at exactly two points, so that its nodes are
those points, and y is generalized with n = 2 and N_G = 6, at four weighted
points in each branch: with the normal continuation, with the gamma
continuation on its default support [0, the largest double], and with the beta
continuation on the given bounds [-1, 4]. For each set, the raw moment tensor
over the moment extents of its hierarchy and the terminal nodes of the CQMOM
quadrature reconstructed from those moments: in each branch, the GQMOM rule of
the moments of its points.

Generalized parents, whose children GCQMOM conditions through the classical
quadrature on which their GQMOM rule rests (Fox, Posey, Houim & Laurent 2024,
App. F):
- independent: x generalized with n = 3, N_G = 9 and the normal continuation
  at five points, and y classical with n = 2 at the same two points at every
  x. The moment tensor and the terminal nodes, the product of the GQMOM rule
  of x and the two points of y.
- joint_two_d: x generalized with n = 2, N_G = 6 and the gamma continuation at
  six positive points, each with two points of y, classical with n = 2. The
  moment tensor and the terminal nodes: each node of the GQMOM rule of x with
  the classical two-node rule of the child moments that the GCQMOM solve gives
  it.
- joint_three_d: x classical with n = 2 at exactly two points, y generalized
  with n = 2, N_G = 6 and the normal continuation at four points in each
  branch, and z classical with n = 2 at two points at each point of y. The
  moment tensor.
- boundary: x generalized with n = 2 and N_G = 6 at exactly two points, on the
  boundary of moment space, each with two points of y, classical with n = 2.
  The moment tensor.
- hard: x generalized with n = 5, N_G = 20 and the gamma continuation, a
  mixture of three gamma laws, each with one value of y, classical with
  n = 1. Of 200 seeded draws of such mixtures whose decisions have their
  margins, the one whose scaled GCQMOM matrix has the largest condition
  number, computed at 50 digits. Its exact moments rounded to double, and that
  condition number.

Except in the hard case, every raw moment is exactly a double. The GQMOM rules
come from the reference functions of
tests/verification/qmom/generalized_quadrature_exact.py, which compute the
recurrence and the continuation in exact rational arithmetic and the Gauss
quadrature of the Jacobi matrix with mpmath at 50 digits.

The script asserts that the decisions QMOMKit takes on the moments in double
are not marginal. For every GQMOM rule, every sigma(k, k), k = 1, ..., n,
exceeds a thousandfold its rounding bound at the coordinate scale of its
coordinate, or at scale zero for the root, and the weights of its classical
n-node rule are far from rmin. The cases of the beta continuation are taken
with a margin, and the nodes of the gamma and beta rules lie inside their
supports with a margin. Below a generalized parent, the script solves the
GCQMOM system at 50 digits and interpolates the children with the hat
functions, and asserts the same of the classical two-node rule of every child.
Prints the C++ arrays stored in the test, in about 20 seconds. Requires
mpmath.

    python3 generalized_coordinates.py
"""

import itertools
import math
import random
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


def tensor(points, extents=EXTENTS):
    # The raw moments sum_j W_j prod_d x_(d,j)^(k_d) of the points (W, x_0, x_1,
    # ...), flattened with the last index fastest, as
    # qmomkit::flatten_multi_index. Each must be exactly a double.
    values = []
    for index in itertools.product(*(range(extent) for extent in extents)):
        value = sum(w * math.prod(x**k for x, k in zip(coordinates, index)) for w, *coordinates in points)
        assert F(float(value)) == value, index
        values.append(value)
    return values


def coordinate_scale(values, extents=EXTENTS, dimension=1):
    # The coordinate scale sqrt(m_2 / m_0) of the marginal of a coordinate,
    # rounded to double, as src/coordinate_scales.cpp computes it.
    second = 2 * math.prod(extents[dimension + 1 :])
    return F(float(mp.sqrt(q(values[second] / values[0]))))


def decisions_hold(m, scale, n=N):
    # QMOMKit selects n base nodes and continues them: every sigma(k, k), k = 1,
    # ..., n, lies far above its rounding bound 100 eps max(bound, m_0 s^(2k)),
    # and the classical n-node rule passes the rmin test with a margin.
    _, _, diagonal = gqmom.recurrence(m, n)
    for k in range(1, n + 1):
        tau = max(diagonal[k][1], 100 * EPS * m[0] * scale ** (2 * k))
        if not diagonal[k][0] > 1000 * tau:
            return False
    _, w = gqmom.classical(m, n)
    return min(w) / max(w) > 10 * RMIN


def assert_decisions(m, scale, n=N):
    assert decisions_hold(m, scale, n)


def generalized_rule(m, continuation, bounds, n=N, n_g=N_G):
    # The GQMOM rule of the moments m_0, ..., m_2n from n base nodes, whose
    # nodes lie inside the support of a bounded continuation with a margin far
    # beyond the tolerance of the bounds check.
    if continuation == "normal":
        x, w = gqmom.generalized(m, n, n_g, 1, n)
    elif continuation == "gamma":
        x, w = gqmom.gamma(m, n, n_g, bounds[0], n)
    else:
        _, _, choices = gqmom.beta_recurrence(m, n, n_g, bounds[0], bounds[1], n)
        assert all(margin > 1.0e-6 for _, _, margin in choices)
        x, w = gqmom.beta(m, n, n_g, bounds[0], bounds[1], n)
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


def hat_values(classical_nodes, x):
    # The hat functions of GCQMOM that are nonzero at x (Fox et al. 2024, eq.
    # F.8): f_j = 1 - t and f_(j+1) = t at the position t of x between the
    # classical nodes c_j and c_(j+1), and f = 1 of the nearer outer node
    # beyond them.
    if x <= classical_nodes[0]:
        return {0: mp.mpf(1)}
    if x >= classical_nodes[-1]:
        return {len(classical_nodes) - 1: mp.mpf(1)}
    j = max(i for i in range(len(classical_nodes) - 1) if classical_nodes[i] <= x)
    t = (x - classical_nodes[j]) / (classical_nodes[j + 1] - classical_nodes[j])
    return {j: 1 - t, j + 1: t}


def gcqmom_children(m, rhs, continuation, bounds, n, n_g):
    # The GQMOM rule of the moments m of a parent, and the child moments at its
    # nodes. The rows Phi_b solve A Phi = rhs, with
    # A(p, b) = sum_a w_a xi_a^p f_b(xi_a) for p < n (eqs. F.5 and F.6), and
    # node a receives sum_b f_b(xi_a) Phi_b. rhs holds the mixed moments with
    # the parent orders p < n, one column per child moment.
    nodes, weights = generalized_rule(m, continuation, bounds, n, n_g)
    classical_nodes, _ = gqmom.classical(m, n)
    hats = [hat_values(classical_nodes, x) for x in nodes]
    A = mp.matrix(n, n)
    for x, w, hat in zip(nodes, weights, hats):
        for b, f in hat.items():
            for p in range(n):
                A[p, b] += w * x**p * f
    columns = len(rhs[0])
    phi = [[None] * columns for _ in range(n)]
    for c in range(columns):
        solution = mp.lu_solve(A, mp.matrix([q(rhs[p][c]) for p in range(n)]))
        for b in range(n):
            phi[b][c] = solution[b]
    children = [[sum(f * phi[b][c] for b, f in hat.items()) for c in range(columns)] for hat in hats]
    return nodes, weights, children


def child_rule(c, scale):
    # The classical two-node rule of a classical child with n = 2, from its
    # moments c_0, ..., c_3, with c_0 = 1: ascending nodes and their weights.
    # Its sigma(1, 1) lies far above its rounding bound
    # 100 eps max(bound, c_0 s^2), and the rule passes the rmin test with a
    # margin.
    assert abs(c[0] - 1) < mp.mpf(10) ** -40
    a_0 = c[1] / c[0]
    sigma_11 = c[2] - a_0 * c[1]
    tau = max(100 * q(EPS) * (abs(c[2]) + abs(a_0 * c[1])), 100 * q(EPS) * c[0] * q(scale) ** 2)
    assert sigma_11 > 1000 * tau
    a_1 = (c[3] - a_0 * c[2]) / sigma_11 - a_0
    b_1 = sigma_11 / c[0]
    values, vectors = mp.eigsy(mp.matrix([[a_0, mp.sqrt(b_1)], [mp.sqrt(b_1), a_1]]))
    order = sorted(range(2), key=lambda i: values[i])
    nodes = [values[i] for i in order]
    w = [c[0] * vectors[0, i] ** 2 for i in order]
    assert min(w) / max(w) > 10 * RMIN
    return nodes, w


def independent():
    # The GQMOM rule of x times the two points of y, whose local weights are
    # the same at every x.
    xs = [(F(-3, 2), F(1, 8)), (F(-1, 2), F(1, 4)), (F(1, 4), F(1, 4)), (F(1), F(1, 4)), (F(2), F(1, 8))]
    ys = [(F(-1), F(3, 8)), (F(3, 2), F(5, 8))]
    extents = (7, 4)
    values = tensor([(W * v, x, y) for x, W in xs for y, v in ys], extents)
    m = [sum(W * x**k for x, W in xs) for k in range(7)]
    assert_decisions(m, F(0), 3)
    nodes, weights = generalized_rule(m, "normal", None, 3, 9)
    child_rule([q(sum(v * y**k for y, v in ys)) for k in range(4)], coordinate_scale(values, extents, 1))
    terminals = [((a, j), weights[a] * q(v), (nodes[a], q(y))) for a in range(9) for j, (y, v) in enumerate(ys)]
    return values, terminals


def joint_two_d():
    # x at six positive points, each with the two points x / 2 - 1 and
    # x / 2 + 1 of y. The rows Phi_b are not realizable for every set of points,
    # as in classical CQMOM. These give children of the GQMOM nodes of x whose
    # variance is at least 0.8. The terminal nodes are each GQMOM node of x
    # with the classical two-node rule of its child.
    points = [(x, W, [(x / 2 - 1, F(1, 2)), (x / 2 + 1, F(1, 2))]) for x, W in [(F(1, 4), F(1, 8)), (F(1, 2), F(1, 8)), (F(1), F(1, 4)), (F(3, 2), F(1, 4)), (F(2), F(1, 8)), (F(3), F(1, 8))]]
    extents = (5, 4)
    values = tensor([(W * v, x, y) for x, W, ys in points for y, v in ys], extents)
    m = [sum(W * x**k for x, W, _ in points) for k in range(5)]
    assert_decisions(m, F(0))
    rhs = [[sum(W * v * x**p * y**c for x, W, ys in points for y, v in ys) for c in range(4)] for p in range(2)]
    nodes, weights, children = gcqmom_children(m, rhs, "gamma", (F(0), F(gqmom.MAX_DOUBLE)), 2, 6)
    terminals = []
    for a, child in enumerate(children):
        child_nodes, child_weights = child_rule(child, coordinate_scale(values, extents, 1))
        terminals += [((a, j), weights[a] * child_weights[j], (nodes[a], child_nodes[j])) for j in range(2)]
    return values, terminals


def joint_three_d():
    # x at exactly two points, y at four points in each branch, and z at the
    # two points y / 2 + x / 4 - 1 and y / 2 + x / 4 + 1 at each point of y,
    # correlated with both, which gives realizable children as in joint_two_d.
    branches = [
        (F(-1, 2), F(3, 8), [(F(-1), F(1, 4)), (F(0), F(1, 4)), (F(1, 2), F(1, 4)), (F(2), F(1, 4))]),
        (F(3, 2), F(5, 8), [(F(-3, 2), F(1, 8)), (F(-1, 2), F(3, 8)), (F(1), F(3, 8)), (F(5, 2), F(1, 8))]),
    ]
    branches = [(x, W, [(y, v, [(y / 2 + x / 4 - 1, F(1, 2)), (y / 2 + x / 4 + 1, F(1, 2))]) for y, v in ys]) for x, W, ys in branches]
    extents = (4, 5, 4)
    values = tensor([(W * v * u, x, y, z) for x, W, ys in branches for y, v, zs in ys for z, u in zs], extents)
    y_scale = coordinate_scale(values, extents, 1)
    z_scale = coordinate_scale(values, extents, 2)
    for _, _, ys in branches:
        assert sum(v for _, v, _ in ys) == 1
        m = [sum(v * y**k for y, v, _ in ys) for k in range(5)]
        assert_decisions(m, y_scale)
        rhs = [[sum(v * u * y**p * z**c for y, v, zs in ys for z, u in zs) for c in range(4)] for p in range(2)]
        _, _, children = gcqmom_children(m, rhs, "normal", None, 2, 6)
        for child in children:
            child_rule(child, z_scale)
    return values


def boundary():
    # x at exactly two points, whose sigma(2, 2) is zero, each with two points
    # of y.
    points = [(F(-1, 2), F(3, 8), [(F(-1), F(1, 2)), (F(1, 2), F(1, 2))]), (F(3, 2), F(5, 8), [(F(0), F(1, 4)), (F(2), F(3, 4))])]
    values = tensor([(W * v, x, y) for x, W, ys in points for y, v in ys], (5, 4))
    _, _, diagonal = gqmom.recurrence([sum(W * x**k for x, W, _ in points) for k in range(5)], 2)
    assert diagonal[2][0] == 0
    return values



def gcqmom_condition(m, n, n_g):
    # The infinity-norm condition number of the scaled GCQMOM matrix of a gamma
    # parent, A~(p, b) = A(p, b) / (2^(e p) A(0, b)), where 2^e is the power of
    # two above the largest |c_b| of the classical nodes, as QMOMKit scales it.
    nodes, weights = gqmom.gamma(m, n, n_g, F(0), n)
    classical_nodes, _ = gqmom.classical(m, n)
    e = math.frexp(float(max(abs(c) for c in classical_nodes)))[1]
    A = mp.matrix(n, n)
    for x, w in zip(nodes, weights):
        for b, f in hat_values(classical_nodes, x).items():
            for p in range(n):
                A[p, b] += w * (x / mp.mpf(2) ** e) ** p * f
    for b in range(n):
        first = A[0, b]
        for p in range(n):
            A[p, b] /= first
    return mp.mnorm(A, "inf") * mp.mnorm(A**-1, "inf")


def hard():
    # Mixtures of three gamma laws drawn as in the probe of the GCQMOM plan:
    # component weights from 1 to 20, normalized, shapes in [0.5, 20] by halves,
    # scales in [0.2, 3] by tenths, and one child value in [-1, 1] by tenths,
    # not zero, per component. x is generalized with n = 5, N_G = 20 and the
    # gamma continuation, and y classical with n = 1. Of 200 draws whose
    # decisions have their margins, the one whose scaled GCQMOM matrix has the
    # largest condition number. Its exact moments are rounded to double.
    rng = random.Random(4)
    best = None
    for _ in range(200):
        weights = [F(rng.randint(1, 20)) for _ in range(3)]
        total = sum(weights)
        weights = [w / total for w in weights]
        shapes = [F(rng.randint(1, 40), 2) for _ in range(3)]
        scales = [F(rng.randint(2, 30), 10) for _ in range(3)]
        child = [F(rng.choice([-1, 1]) * rng.randint(1, 10), 10) for _ in range(3)]
        moment = lambda i, p: scales[i] ** p * math.prod(shapes[i] + j for j in range(p))
        values = [F(float(sum(weights[i] * moment(i, p) * child[i] ** c for i in range(3)))) for p in range(11) for c in range(2)]
        m = values[0::2]
        if not decisions_hold(m, F(0), 5):
            continue
        _, continued_b = gqmom.gamma_recurrence(m, 5, 20, F(0), 5)
        if not all(v > 0 for v in continued_b[1:]):
            continue
        condition = gcqmom_condition(m, 5, 20)
        if best is None or condition > best[0]:
            best = (condition, values, m)
    condition, values, m = best
    generalized_rule(m, "gamma", (F(0), F(gqmom.MAX_DOUBLE)), 5, 20)
    return values, condition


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
    values, terminals = independent()
    print(f"const std::vector<double> independent_moments{{{fmt(values)}}};")
    print("const std::vector<ReferenceNode> independent_nodes{")
    for path, weight, abscissas in terminals:
        print(f"    {{{{{path[0]}, {path[1]}}}, {float(weight)!r}, {{{fmt(abscissas)}}}}},")
    print("};")
    values, terminals = joint_two_d()
    print(f"const std::vector<double> joint_two_d_moments{{{fmt(values)}}};")
    print("const std::vector<ReferenceNode> joint_two_d_nodes{")
    for path, weight, abscissas in terminals:
        print(f"    {{{{{path[0]}, {path[1]}}}, {float(weight)!r}, {{{fmt(abscissas)}}}}},")
    print("};")
    print(f"const std::vector<double> joint_three_d_moments{{{fmt(joint_three_d())}}};")
    print(f"const std::vector<double> boundary_moments{{{fmt(boundary())}}};")
    values, condition = hard()
    print(f"// The condition number of the scaled GCQMOM matrix of the hard case is {mp.nstr(condition, 3)}.")
    print(f"const std::vector<double> hard_moments{{{fmt(values)}}};")


if __name__ == "__main__":
    main()
