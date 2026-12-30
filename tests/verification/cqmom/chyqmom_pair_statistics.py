"""Generate the references of chyqmom_pair_statistics.cpp.

Every input is the sixteen moments of a 3D CHyQMOM block (Patel, Desjardins &
Fox 2019, eq. 26): M_{i,0,0}, M_{0,i,0} and M_{0,0,i} for i = 0 to 4, and the
cross moments M_{1,1,0}, M_{1,0,1} and M_{0,1,1}, computed in exact rational
arithmetic and rounded to double once:
- trivariate Gaussians, with their central moments of total degree at most 5
  from Isserlis' theorem;
- seven sets of weighted points, one for each case of the block, with the
  weighted points of the paper's form at 50 digits: the rules from the closed
  form of Fox, Laurent & Vie (2018, eqs. 16 and 19), the statistics of 2019
  eqs. 28 to 32 and A.24 to A.31 with the corrected flatness of A.29, the
  projection of 2018 section 4.3.2, and the two departures of the
  implementation: a conditional correlation of magnitude one gives the middle
  level the children on the line of its conditional mean, and a zero
  conditional variance at a node of u gives the degenerate cases of 2D CHyQMOM;
- seeded mixtures of two trivariate Gaussians, with the middle flatness of
  2019 eq. A.29 as printed, for inputs that take no branch;
- exactly degenerate weighted points over offsets, units and M_{0,0,0}, with
  100 random planes w = c_0 + c_2 v, half of them with the offset on v alone
  and w of mean zero;
- a plane w = c_0 + c_2 v disturbed so that the quotient of eq. 30 lies 1e-8
  below one in magnitude.
Writes chyqmom_pair_statistics.inc. Requires mpmath.

    python3 chyqmom_pair_statistics.py
"""

import random
from fractions import Fraction as F
from math import comb
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50


def to_mp(x):
    # An exact rational as an mpmath number at the working precision.
    return mp.mpf(x.numerator) / x.denominator


def isserlis(cov):
    # E[X^i Y^j Z^k] of a centred trivariate Gaussian with the covariance
    # matrix cov, from Stein's lemma, E[X f] = sum_d cov(X, d) E[df/dd], which
    # is Isserlis' theorem for monomials.
    memo = {}

    def moment(i, j, k):
        if min(i, j, k) < 0:
            return F(0)
        if (i, j, k) not in memo:
            if (i + j + k) % 2:
                value = F(0)
            elif i + j + k == 0:
                value = F(1)
            elif i > 0:
                value = (i - 1) * cov[0][0] * moment(i - 2, j, k) + j * cov[0][1] * moment(i - 1, j - 1, k) + k * cov[0][2] * moment(i - 1, j, k - 1)
            elif j > 0:
                value = (j - 1) * cov[1][1] * moment(0, j - 2, k) + k * cov[1][2] * moment(0, j - 1, k - 1)
            else:
                value = (k - 1) * cov[2][2] * moment(0, 0, k - 2)
            memo[(i, j, k)] = value
        return memo[(i, j, k)]

    return moment


def raw_from_central(m000, mean, central):
    def raw(i, j, k):
        return m000 * sum(comb(i, a) * comb(j, b) * comb(k, c) * mean[0] ** (i - a) * mean[1] ** (j - b) * mean[2] ** (k - c) * central(a, b, c)
                          for a in range(i + 1) for b in range(j + 1) for c in range(k + 1))

    return raw


def points_raw(weights, u, v, w):
    return lambda i, j, k: sum(p * x**i * y**j * z**k for p, x, y, z in zip(weights, u, v, w))


def central_of(raw):
    m000 = raw(0, 0, 0)
    mean = [raw(1, 0, 0) / m000, raw(0, 1, 0) / m000, raw(0, 0, 1) / m000]

    def central(i, j, k):
        return sum(comb(i, a) * comb(j, b) * comb(k, c) * (-mean[0]) ** (i - a) * (-mean[1]) ** (j - b) * (-mean[2]) ** (k - c) * raw(a, b, c)
                   for a in range(i + 1) for b in range(j + 1) for c in range(k + 1)) / m000

    return central


def fmt(values):
    return ", ".join(repr(float(value)) for value in values)


def moments_initializer(raw):
    # The BlockMoments of chyqmom_pair_statistics.cpp.
    first = [raw(k, 0, 0) for k in range(5)]
    second = [raw(0, k, 0) for k in range(5)]
    third = [raw(0, 0, k) for k in range(5)]
    return f"{{{{{fmt(first)}}}, {{{fmt(second)}}}, {{{fmt(third)}}}, {fmt([raw(1, 1, 0), raw(1, 0, 1), raw(0, 1, 1)])}}}"


def flags_initializer(flags):
    return ", ".join(str(flag).lower() for flag in flags)


# --- Trivariate Gaussians ------------------------------------------------------

GAUSSIANS = [
    # sigma, (rho_uv, rho_uw, rho_vw), mean, M_{0,0,0}
    ((F(1), F(2), F(1, 2)), (F(-9, 10), F(1, 2), F(-3, 10)), (F(0), F(0), F(0)), F(1)),
    ((F(3, 4), F(5, 4), F(1)), (F(0), F(0), F(0)), (F(3, 2), F(-5, 4), F(1, 2)), F(5, 2)),
    ((F(1, 2), F(3, 2), F(2)), (F(3, 10), F(-1, 5), F(1, 2)), (F(5, 4), F(-3, 2), F(0)), F(2)),
    ((F(5, 2), F(1, 4), F(1)), (F(19, 20), F(9, 10), F(4, 5)), (F(-5, 2), F(3, 4), F(1)), F(1, 8)),
]


def gaussian_lines():
    lines = ["const std::vector<GaussianCase> gaussian_cases{"]
    for sigma, (r_uv, r_uw, r_vw), mean, m000 in GAUSSIANS:
        r = [[F(1), r_uv, r_uw], [r_uv, F(1), r_vw], [r_uw, r_vw, F(1)]]
        cov = [[r[a][b] * sigma[a] * sigma[b] for b in range(3)] for a in range(3)]
        determinant = (r[0][0] * (r[1][1] * r[2][2] - r[1][2] ** 2) - r[0][1] * (r[0][1] * r[2][2] - r[1][2] * r[0][2])
                       + r[0][2] * (r[0][1] * r[1][2] - r[1][1] * r[0][2]))
        assert determinant > 0
        central = isserlis(cov)
        raw = raw_from_central(m000, mean, central)
        table = ", ".join(f"{{{i}, {j}, {k}, {float(central(i, j, k))!r}}}" for i in range(6) for j in range(6 - i) for k in range(6 - i - j))
        lines.append(f"    {{{{{fmt(mean)}}}, {{{fmt(sigma)}}}, {fmt([r_uv, r_uw, r_vw])}, {moments_initializer(raw)},")
        lines.append(f"     {{{table}}}}},")
    lines.append("};")
    return lines


# --- The paper's form ----------------------------------------------------------


def rule(statistics, on_boundary):
    """The rule of a distribution from its mean, variance, skewness and
    flatness, with weights that sum to one and nodes in ascending order: one
    node for a zero variance, the two nodes of the mean, variance and
    skewness on eta = 1 + q^2, and otherwise the three nodes of Fox, Laurent &
    Vie (2018, eqs. 16 and 19)."""
    mean, variance, q, eta = statistics
    if variance == 0:
        return [mean], [mp.mpf(1)]
    deviation = mp.sqrt(variance)
    if on_boundary:
        root = mp.sqrt(q**2 + 4)
        x = [(q - root) / 2, (q + root) / 2]
        return [mean + deviation * y for y in x], [x[1] / root, -x[0] / root]
    root = mp.sqrt(4 * eta - 3 * q**2)
    x = [(q - root) / 2, mp.mpf(0), (q + root) / 2]
    weights = [(1 + q / root) / (2 * (eta - q**2)), 1 - 1 / (eta - q**2), (1 - q / root) / (2 * (eta - q**2))]
    return [mean + deviation * y for y in x], weights


def child_statistics(nodes, weights, first, second, covariance, margins):
    """The child statistics of 2D CHyQMOM (2018, section 4.3; 2019, eqs. 29,
    31 and 32 in two dimensions, and A.24 to A.31 at the middle level) at the
    nodes and weights of the rule of the first coordinate, whose statistics
    are first, for the second coordinate, whose statistics are second, and
    their covariance. Returns the children, the limiter and projection flags,
    and the flatness of 2018 eq. 47 and 2019 eq. A.29 as printed. Appends the
    distance of each decision from its threshold to margins."""
    mean1, variance1, q1, eta1 = first
    mean2, variance2, q2, eta2 = second
    r = covariance / mp.sqrt(variance1 * variance2)
    b0 = 1 - r**2
    b1 = r * (q2 - r * q1)
    s = [(x - mean1) / mp.sqrt(variance1) for x in nodes]
    scaled = [b0 + b1 * y for y in s]
    margins.append(abs(min(scaled)) / b0)
    kappa = mp.mpf(1)
    if min(scaled) < 0:
        kappa, binding = min((b0 / (-b1 * y), k) for k, y in enumerate(s) if b1 * y < 0)
        scaled = [b0 + kappa * b1 * y for y in s]
        scaled[binding] = mp.mpf(0)
    three_halves = sum(p * c * mp.sqrt(c) for p, c in zip(weights, scaled))
    squares = sum(p * c**2 for p, c in zip(weights, scaled))
    weighted = sum(p * y * c * mp.sqrt(c) for p, y, c in zip(weights, s, scaled))
    skew = (q2 - r**3 * q1 - 3 * r**2 * (q2 - r * q1) * kappa) / three_halves
    flat = (eta2 - r**4 * eta1 - 6 * r**2 * (1 - r**2 + r * (q2 - r * q1) * kappa * q1) - 4 * r * skew * weighted) / squares
    printed = (eta2 - r**4 * eta1 - 6 * r * (r * (1 - r**2) + (q2 - r * q1) * q1) - 4 * r * skew * weighted) / squares
    margins.append(abs(flat - (1 + skew**2)) / (1 + abs(flat)))
    projected = flat < 1 + skew**2
    if projected:
        # The root t in (0, 1) of q^2 t^2 - B t + C = 0 (2018, section 4.3.2).
        linear = 2 * skew**2 + 3 - flat
        constant = skew**2 + 1 - flat
        t = 2 * constant / (linear + mp.sqrt((3 - flat) ** 2 + 8 * skew**2))
        assert 0 < t < 1
        skew = (1 - t) * skew
        flat = 1 + skew**2
    slope = covariance / variance1
    children = [(mean2 + slope * (x - mean1), variance2 * c, skew, flat) for x, c in zip(nodes, scaled)]
    return children, kappa < 1, projected, printed


def papers_form(raw, margins):
    """The weighted points of the paper's form at 50 digits from the exact
    moments, in the order of chyqmom_pair_statistics.cpp, with the flags, the
    conditional correlation and the middle flatness of A.29 as printed."""
    m000 = raw(0, 0, 0)
    central = central_of(raw)
    statistics = []
    for d in range(3):
        unit = [0, 0, 0]
        unit[d] = 1
        mean = to_mp(raw(*unit) / m000)
        variance = to_mp(central(*[2 * e for e in unit]))
        statistics.append((mean, variance, to_mp(central(*[3 * e for e in unit])) / variance**1.5, to_mp(central(*[4 * e for e in unit])) / variance**2))
    c110, c101, c011 = (to_mp(central(*k)) for k in [(1, 1, 0), (1, 0, 1), (0, 1, 1)])
    # The rule of u and the statistics of v and of w at its nodes, eqs. 28,
    # 29, 31 and 32, which are the 2D child statistics of (u, v) and (u, w).
    nodes_u, weights_u = rule(statistics[0], False)
    second, second_limited, second_projected, _ = child_statistics(nodes_u, weights_u, statistics[0], statistics[1], c110, margins)
    third, third_limited, third_projected, _ = child_statistics(nodes_u, weights_u, statistics[0], statistics[2], c101, margins)
    # The conditional correlation of eq. 30, with the partial covariance as
    # numerator.
    numerator = c011 - c110 * c101 / statistics[0][1]
    denominator = sum(p * mp.sqrt(a[1] * b[1]) for p, a, b in zip(weights_u, second, third))
    quotient = numerator / denominator if denominator > 0 else mp.mpf(0)
    margins.append(abs(abs(quotient) - 1))
    correlation_limited = abs(quotient) > 1
    rho = mp.sign(quotient) if correlation_limited else quotient
    # The middle level at each node of u (A.24 to A.31), with the departures.
    points = []
    middle_limited = middle_projected = False
    printed = None
    for a in range(len(nodes_u)):
        v_given_u, w_given_u = second[a], third[a]
        nodes_v, weights_v = rule(v_given_u, second_projected)
        if w_given_u[1] == 0:
            children, on_boundary = [(w_given_u[0], mp.mpf(0), mp.mpf(0), mp.mpf(1))] * len(nodes_v), False
        elif v_given_u[1] == 0:
            children, on_boundary = [w_given_u], third_projected
        elif abs(rho) == 1:
            slope = rho * mp.sqrt(w_given_u[1] / v_given_u[1])
            children, on_boundary = [(w_given_u[0] + slope * (x - v_given_u[0]), mp.mpf(0), mp.mpf(0), mp.mpf(1)) for x in nodes_v], False
        else:
            covariance = rho * mp.sqrt(v_given_u[1] * w_given_u[1])
            children, limited, projected, printed_here = child_statistics(nodes_v, weights_v, v_given_u, w_given_u, covariance, margins)
            middle_limited, middle_projected = middle_limited or limited, middle_projected or projected
            on_boundary = projected
            printed = printed_here if printed is None else printed
        for b in range(len(nodes_v)):
            nodes_w, weights_w = rule(children[b], on_boundary)
            for z, p in zip(nodes_w, weights_w):
                points.append((nodes_u[a], nodes_v[b], z, to_mp(m000) * weights_u[a] * weights_v[b] * p))
    flags = (second_limited, second_projected, third_limited, third_projected, correlation_limited, middle_limited, middle_projected)
    return points, flags, rho, printed


POINT_SETS = [
    # One set of weighted points for each case: no branch, the limiter of v,
    # the limiter of w, the middle limiter, a projection of v, a middle
    # projection, and the plane w = 1/4 - u/2 + 2 v, which takes kappa_vw.
    ("no_branch", [F(5, 8), F(1), F(3, 8), F(7, 8), F(1)], [F(-7, 4), F(9, 4), F(3), F(-2), F(-9, 4)], [F(3), F(1), F(-3, 4), F(1, 2), F(-9, 4)],
     [F(3), F(-3), F(1, 2), F(-3, 4), F(-1)]),
    ("kappa_v", [F(3, 8), F(3, 8), F(5, 8), F(1, 2), F(1, 2), F(5, 8)], [F(1, 2), F(0), F(1, 2), F(-1), F(-1), F(-1, 2)],
     [F(3, 4), F(0), F(1, 2), F(1, 2), F(-3), F(5, 4)], [F(-5, 4), F(-11, 4), F(5, 4), F(5, 2), F(1, 4), F(-1, 4)]),
    ("kappa_w", [F(1, 2), F(7, 8), F(1, 4), F(1, 8), F(1), F(1)], [F(-1), F(-1, 4), F(1, 2), F(-2), F(1), F(-3, 2)],
     [F(-5, 2), F(3, 4), F(2), F(-3, 2), F(-2), F(1, 4)], [F(-7, 4), F(-3, 2), F(-9, 4), F(11, 4), F(-5, 4), F(-1, 4)]),
    ("middle_limiter", [F(1, 4), F(1), F(3, 8), F(3, 4), F(3, 8)], [F(-11, 4), F(-1, 2), F(-5, 4), F(3), F(-9, 4)],
     [F(-1), F(3, 2), F(-3), F(0), F(-3)], [F(2), F(5, 4), F(-1), F(5, 4), F(5, 4)]),
    ("projection_of_v", [F(5, 8), F(1), F(1, 8), F(1), F(1), F(1, 2)], [F(5, 2), F(-5, 4), F(1, 2), F(-3, 2), F(-5, 4), F(11, 4)],
     [F(-9, 4), F(1, 2), F(-1, 2), F(-2), F(0), F(-3, 2)], [F(7, 4), F(11, 4), F(-1), F(1), F(-3), F(7, 4)]),
    ("middle_projection", [F(5, 8), F(1, 4), F(3, 8), F(1, 2), F(5, 8), F(5, 8)], [F(7, 4), F(5, 4), F(3, 2), F(-1, 4), F(-1, 4), F(-9, 4)],
     [F(-11, 4), F(-5, 2), F(9, 4), F(3, 4), F(-3, 4), F(1, 2)], [F(-7, 4), F(7, 4), F(11, 4), F(1), F(-3, 4), F(1, 2)]),
    ("kappa_vw", [F(5, 8), F(1, 8), F(1, 8), F(1, 8)], [F(-3, 4), F(1, 2), F(1), F(9, 4)], [F(-7, 4), F(-1), F(-1, 4), F(-3)],
     [F(1, 4) - x / 2 + 2 * y for x, y in zip([F(-3, 4), F(1, 2), F(1), F(9, 4)], [F(-7, 4), F(-1), F(-1, 4), F(-3)])]),
]
EXPECTED_FLAGS = {
    "no_branch": (False, False, False, False, False, False, False),
    "kappa_v": (True, False, False, False, False, False, False),
    "kappa_w": (False, False, True, False, False, False, False),
    "middle_limiter": (False, False, False, False, False, True, False),
    "projection_of_v": (False, True, False, False, False, False, False),
    "middle_projection": (False, False, False, False, False, False, True),
    "kappa_vw": (False, False, False, False, True, False, False),
}


def papers_lines():
    lines = ["const std::vector<PapersCase> papers_cases{"]
    smallest = mp.inf
    for name, w, u, v, x in POINT_SETS:
        raw = points_raw(w, u, v, x)
        margins = []
        points, flags, rho, _ = papers_form(raw, margins)
        assert flags == EXPECTED_FLAGS[name], (name, flags)
        smallest = min(smallest, min(margins))
        table = ", ".join(f"{{{fmt(point)}}}" for point in points)
        lines.append(f"    {{\"{name}\", {moments_initializer(raw)}, {{{flags_initializer(flags)}}}, {float(rho)!r},")
        lines.append(f"     {{{table}}}}},")
    lines.append("};")
    # Every decision of these inputs lies well away from its threshold, so
    # that rounding cannot take a different branch.
    assert smallest > 1e-3, smallest
    return lines


# --- Seeded mixtures -----------------------------------------------------------


def seeded_mixtures(count):
    # Two trivariate Gaussians with binary-fraction means and Cholesky
    # factors, mixed with a binary-fraction weight, so that every moment is
    # exact.
    generator = random.Random(20261228)
    grid = [F(k, 4) for k in range(-6, 7)]
    diagonal = [F(k, 4) for k in range(2, 7)]
    weights = [F(k, 8) for k in range(1, 8)]
    for _ in range(count):
        a = generator.choice(weights)
        components = []
        for _ in range(2):
            mean = tuple(generator.choice(grid) for _ in range(3))
            l11, l22, l33 = (generator.choice(diagonal) for _ in range(3))
            l21, l31, l32 = (generator.choice(grid) / 2 for _ in range(3))
            factor = [[l11, F(0), F(0)], [l21, l22, F(0)], [l31, l32, l33]]
            cov = [[sum(factor[r][k] * factor[c][k] for k in range(3)) for c in range(3)] for r in range(3)]
            components.append((mean, isserlis(cov)))

        def raw(i, j, k, components=components, a=a):
            parts = [raw_from_central(1, mean, central)(i, j, k) for mean, central in components]
            return a * parts[0] + (1 - a) * parts[1]

        yield raw


def seeded_lines():
    lines = ["const std::vector<SeededCase> seeded_cases{"]
    counts = [0] * 8
    for raw in seeded_mixtures(200):
        points, flags, rho, printed = papers_form(raw, [])
        no_branch = not any(flags)
        counts[0] += no_branch
        for k, flag in enumerate(flags):
            counts[k + 1] += flag
        value = repr(float(printed)) if no_branch else "std::numeric_limits<double>::quiet_NaN()"
        lines.append(f"    {{{moments_initializer(raw)}, {value}}},")
    lines.append("};")
    print("seeded inputs: no branch {}, v limited {}, v projected {}, w limited {}, w projected {}, kappa_vw {}, middle limited {}, "
          "middle projected {}".format(*counts))
    # At least half take no branch, and every limiter and projection acts
    # at least once.
    assert 2 * counts[0] >= 200
    assert counts[1] + counts[3] > 0 and counts[2] + counts[4] > 0 and counts[6] > 0 and counts[7] > 0
    return lines


# --- Degenerate inputs ---------------------------------------------------------

U = [F(-1), F(-1, 4), F(1, 2), F(5, 4), F(2)]
V = [F(1, 2), F(-3, 4), F(3, 2), F(0), F(5, 4)]
W = [F(-1, 2), F(1), F(1, 4), F(-3, 4), F(3, 2)]
SHAPES = {
    "u_constant": ([1, 2, 1, 3, 1], [F(1, 2)] * 5, V, W),
    "v_constant": ([1, 2, 1, 3, 1], U, [F(3, 4)] * 5, W),
    "w_constant": ([1, 2, 1, 3, 1], U, V, [F(-1, 2)] * 5),
    "points_on_a_line": ([1, 2, 1, 3, 1], U, [2 * x + F(3, 10) for x in U], [-x + F(1, 5) for x in U]),
    "points_on_a_plane": ([1, 2, 1, 3, 1], U, V, [F(1, 4) - x / 2 + 2 * y for x, y in zip(U, V)]),
    "points_on_a_plane_of_v": ([1, 2, 1, 3, 1], U, V, [F(1, 4) - 2 * y for y in V]),
}
OFFSETS = [F(0), F(1), F(10), F(100), F(1000)]
UNITS = [F(1, 10**6), F(1), F(10**6)]
MASSES = [F(1, 10**20), F(1), F(10**20)]
SLOPES = [F(k, 4) for k in (-12, -8, -6, -4, -3, -2, -1, 1, 2, 3, 4, 6, 8, 12)]


def transformed_raw(w, u, v, x, offset, unit, mass):
    return points_raw([mass * p for p in w], [unit * (y + offset) for y in u], [unit * (y + offset) for y in v], [unit * (y + offset) for y in x])


def random_planes_of_v(count):
    # Weighted points with binary-fraction weights and coordinates on random
    # planes w = c_0 + c_2 v, each at an offset, unit and M_{0,0,0} of the
    # degenerate inputs. u and v are neither constant nor on a line, so that
    # the quotient of Patel, Desjardins & Fox (2019, eq. 30) is exactly +1 or
    # -1. Every second plane has the offset on v alone and w = c_2 (v - mean_v),
    # of mean zero. The rounding of the denominator of eq. 30 through the
    # variance of v, which the offset carries, then exceeds that of its
    # numerator.
    generator = random.Random(20261229)
    for index in range(count):
        while True:
            n = generator.randint(5, 8)
            w = [F(generator.randint(1, 8), 8) for _ in range(n)]
            u = [F(generator.randint(-12, 12), 4) for _ in range(n)]
            v = [F(generator.randint(-12, 12), 4) for _ in range(n)]
            central = central_of(points_raw(w, u, v, v))
            if central(2, 0, 0) * central(0, 2, 0) - central(1, 1, 0) ** 2 != 0:
                break
        c2 = generator.choice(SLOPES)
        offset, unit, mass = generator.choice(OFFSETS), generator.choice(UNITS), generator.choice(MASSES)
        if index % 2:
            mean_v = sum(p * y for p, y in zip(w, v)) / sum(w)
            yield offset == 0, points_raw([mass * p for p in w], [unit * x for x in u], [unit * (y + offset) for y in v],
                                          [unit * c2 * (y - mean_v) for y in v])
        else:
            c0 = F(generator.randint(-8, 8), 4)
            yield offset == 0, transformed_raw(w, u, v, [c0 + c2 * y for y in v], offset, unit, mass)


def degenerate_lines():
    # The quotient of Patel, Desjardins & Fox (2019, eq. 30) on the plane with
    # c_1 nonzero exceeds one by far more than the offsets and units can change
    # it.
    margins = []
    _, flags, _, _ = papers_form(points_raw(*SHAPES["points_on_a_plane"]), margins)
    assert flags[4] and margins[4] > 1e-3, (flags, margins[4])
    lines = ["const std::vector<DegenerateCase> degenerate_cases{"]
    for name, (w, u, v, x) in SHAPES.items():
        for offset in OFFSETS:
            for unit in UNITS:
                for mass in MASSES:
                    raw = transformed_raw(w, u, v, x, offset, unit, mass)
                    lines.append(f"    {{DegenerateShape::{name}, {str(offset == 0).lower()}, {moments_initializer(raw)}}},")
    for without_offset, raw in random_planes_of_v(100):
        lines.append(f"    {{DegenerateShape::points_on_a_plane_of_v, {str(without_offset).lower()}, {moments_initializer(raw)}}},")
    lines.append("};")
    return lines


def near_plane_lines():
    # w = 1/4 - 2 v + delta W on the points of the plane shapes. The quotient
    # of Patel, Desjardins & Fox (2019, eq. 30) falls below one in magnitude as
    # delta^2, and delta, rounded to double, is chosen so that it lies 1e-8
    # below one.
    target = mp.mpf("1e-8")

    def near_plane(delta):
        raw = points_raw([1, 2, 1, 3, 1], U, V, [F(1, 4) - 2 * y + delta * z for y, z in zip(V, W)])
        _, flags, rho, _ = papers_form(raw, [])
        assert not flags[4]
        return raw, rho

    delta = F(1, 2**10)
    for _ in range(3):
        _, rho = near_plane(delta)
        delta = F(float(to_mp(delta) * mp.sqrt(target / (1 - abs(rho)))))
    raw, rho = near_plane(delta)
    assert abs(1 - abs(rho) - target) < target / 1000, 1 - abs(rho)
    return [f"const BlockMoments near_plane{moments_initializer(raw)};", f"constexpr double near_plane_correlation = {float(rho)!r};"]


def main():
    lines = ["// Generated by chyqmom_pair_statistics.py; do not edit.", ""]
    for block in (gaussian_lines(), papers_lines(), seeded_lines(), degenerate_lines(), near_plane_lines()):
        lines += block + [""]
    Path(__file__).with_suffix(".inc").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
