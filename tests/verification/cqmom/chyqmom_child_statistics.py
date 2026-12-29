"""Generate the references of chyqmom_child_statistics.cpp.

Every input is a set of moments of a 2D CHyQMOM block, M_{0,0}, ..., M_{4,0},
M_{0,0}, ..., M_{0,4} and M_{1,1}, computed in exact rational arithmetic and
rounded to double once:
- correlated Gaussians, with their central moments of degree at most 5 from
  Isserlis' theorem;
- four sets of weighted points, with the child statistics of the papers' form
  at 50 digits: the first level from the closed form of Fox, Laurent & Vie
  (2018, eqs. 16 and 19), the conditional means of their eq. 39, the
  conditional variances, skewness and flatness of Patel, Desjardins & Fox
  (2019, eqs. 29, 31 and 32 in two dimensions) and the projection of Fox,
  Laurent & Vie (2018, section 4.3.2);
- seeded mixtures of two Gaussians, with the flatness of Fox, Laurent & Vie
  (2018, eq. 47) as printed, for inputs that take neither the limiter nor the
  projection;
- exactly degenerate weighted points over offsets, units and M_{0,0}, and
  near-perfect correlations, one of them far from zero.
Asserts that the rounding of the covariance determinant, as the child
statistics evaluate it from the recurrence of Wheeler's algorithm, stays
within its bound over random clouds, and prints the margin. Writes
chyqmom_child_statistics.inc. Requires mpmath.

    python3 chyqmom_child_statistics.py
"""

import random
from fractions import Fraction as F
from math import comb
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50
EPS = 2.0**-52


def to_mp(x):
    # An exact rational as an mpmath number at the working precision.
    return mp.mpf(x.numerator) / x.denominator


def double_factorial(n):
    # (n - 1)!! for even n, the moment of order n of a standard normal.
    result = 1
    for k in range(n - 1, 0, -2):
        result *= k
    return result


def gaussian_central(i, j, var_u, cov, var_v):
    # Isserlis' theorem gives E[X^i Y^j] of a centred Gaussian as a sum over
    # the pairings, with k pairs XY and the remaining X and Y paired among
    # themselves.
    total = F(0)
    for k in range(min(i, j) + 1):
        if (i - k) % 2 or (j - k) % 2:
            continue
        pairings = comb(i, k) * comb(j, k) * [1, 1, 2, 6, 24, 120][k]
        total += pairings * cov**k * double_factorial(i - k) * var_u ** ((i - k) // 2) * double_factorial(j - k) * var_v ** ((j - k) // 2)
    return total


def raw_from_central(m00, mean_u, mean_v, central, i, j):
    return m00 * sum(comb(i, a) * comb(j, b) * mean_u ** (i - a) * mean_v ** (j - b) * central(a, b) for a in range(i + 1) for b in range(j + 1))


def block_moments(raw):
    # The moments the child statistics read, from a function of (i, j).
    return [raw(k, 0) for k in range(5)], [raw(0, k) for k in range(5)], raw(1, 1)


def points_raw(weights, u, v):
    return lambda i, j: sum(w * x**i * y**j for w, x, y in zip(weights, u, v))


def fmt(values):
    return ", ".join(repr(float(value)) for value in values)


def moment_initializer(moments):
    first, second, cross = moments
    return f"{{{fmt(first)}}}, {{{fmt(second)}}}, {float(cross)!r}"


# --- Correlated Gaussians ------------------------------------------------------

GAUSSIANS = [
    # rho, sigma_u, sigma_v, mean_u, mean_v, M_{0,0}
    (F(-9, 10), F(1), F(2), F(0), F(0), F(1)),
    (F(0), F(3, 4), F(5, 4), F(3, 2), F(-5, 4), F(5, 2)),
    (F(3, 10), F(1, 2), F(3, 2), F(5, 4), F(-3, 2), F(2)),
    (F(19, 20), F(5, 2), F(1, 4), F(-5, 2), F(3, 4), F(1, 8)),
]


def gaussian_lines():
    lines = ["const std::vector<GaussianCase> gaussian_cases{"]
    for rho, su, sv, mu, mv, m00 in GAUSSIANS:
        central = lambda i, j: gaussian_central(i, j, su * su, rho * su * sv, sv * sv)
        raw = lambda i, j: raw_from_central(m00, mu, mv, central, i, j)
        table = [[central(i, j) if i + j <= 5 else F(0) for j in range(6)] for i in range(6)]
        rows = ", ".join(f"{{{fmt(row)}}}" for row in table)
        lines.append(f"    {{{float(rho)!r}, {float(su)!r}, {float(sv)!r}, {float(mu)!r}, {float(mv)!r}, {moment_initializer(block_moments(raw))},")
        lines.append(f"     {{{rows}}}}},")
    lines.append("};")
    return lines


# --- The papers' form ----------------------------------------------------------

POINT_SETS = [
    # The point sets of the unit tests: neither branch, the limiter only, the
    # projection only, and both.
    ("neither", [F(5, 8), F(1, 8), F(1, 8), F(1, 8)], [F(-3, 4), F(1, 2), F(1), F(9, 4)], [F(-7, 4), F(-1), F(-1, 4), F(-3)]),
    ("limiter", [F(1, 8), F(1, 2), F(1, 8), F(1, 4)], [F(3, 4), F(-5, 2), F(-3, 2), F(3)], [F(-3, 4), F(3, 2), F(11, 4), F(-2)]),
    ("projection", [F(1, 8), F(1, 8), F(1, 8), F(5, 8)], [F(-1), F(-7, 4), F(3), F(9, 4)], [F(2), F(3), F(1, 4), F(-3, 4)]),
    ("both", [F(1, 8), F(1, 2), F(1, 4), F(1, 8)], [F(3), F(3), F(2), F(-3, 4)], [F(-11, 4), F(3, 2), F(7, 4), F(5, 2)]),
]


def central_moments(raw):
    m00 = raw(0, 0)
    mu, mv = raw(1, 0) / m00, raw(0, 1) / m00
    return lambda i, j: sum(comb(i, a) * comb(j, b) * (-mu) ** (i - a) * (-mv) ** (j - b) * raw(a, b) for a in range(i + 1) for b in range(j + 1)) / m00


def papers_form(raw, printed_flatness=False):
    """The child statistics of the papers' form at 50 digits, from the exact
    moments. Returns (children, limited, projected); with printed_flatness,
    the flatness of 2018 eq. 47 as printed, for inputs without the limiter."""
    m00 = raw(0, 0)
    mv = to_mp(raw(0, 1) / m00)
    c = central_moments(raw)
    c20, c11, c02 = (to_mp(c(*k)) for k in [(2, 0), (1, 1), (0, 2)])
    q1 = to_mp(c(3, 0)) / c20**1.5
    eta1 = to_mp(c(4, 0)) / c20**2
    q2 = to_mp(c(0, 3)) / c02**1.5
    eta2 = to_mp(c(0, 4)) / c02**2
    # The first level, Fox, Laurent & Vie (2018, eqs. 16 and 19).
    root = mp.sqrt(4 * eta1 - 3 * q1**2)
    u = [mp.sqrt(c20) * (q1 - root) / 2, mp.mpf(0), mp.sqrt(c20) * (q1 + root) / 2]
    rho = [(1 + q1 / root) / (2 * (eta1 - q1**2)), 1 - 1 / (eta1 - q1**2), (1 - q1 / root) / (2 * (eta1 - q1**2))]
    s = [x / mp.sqrt(c20) for x in u]
    # The conditional variances with the limiter (2019, eq. 29 in two
    # dimensions).
    r = c11 / mp.sqrt(c20 * c02)
    b0 = 1 - r**2
    b1 = r * (q2 - r * q1)
    cond = [b0 + b1 * x for x in s]
    kappa = mp.mpf(1)
    if min(cond) < 0:
        candidates = [(b0 / (-b1 * x), k) for k, x in enumerate(s) if b1 * x < 0]
        kappa, binding = min(candidates)
        cond = [b0 + kappa * b1 * x for x in s]
        cond[binding] = mp.mpf(0)
    # The shared skewness and flatness (2019, eqs. 31 and 32 in two
    # dimensions), or the flatness of 2018 eq. 47 as printed.
    s32 = sum(p * x**1.5 for p, x in zip(rho, cond))
    s2 = sum(p * x**2 for p, x in zip(rho, cond))
    s1 = sum(p * y * x**1.5 for p, y, x in zip(rho, s, cond))
    skew = (q2 - r**3 * q1 - 3 * r**2 * (q2 - r * q1) * kappa) / s32
    if printed_flatness:
        return (eta2 - r**4 * eta1 - 6 * r * (r * (1 - r**2) + (q2 - r * q1) * q1) - 4 * r * skew * s1) / s2
    flat = (eta2 - r**4 * eta1 - 6 * r**2 * (1 - r**2 + r * (q2 - r * q1) * kappa * q1) - 4 * r * skew * s1) / s2
    # The projection along the line toward (0, 3) onto eta = 1 + q^2 (2018,
    # section 4.3.2): the root t in (0, 1) of q^2 t^2 - B t + C = 0.
    projected = flat < 1 + skew**2
    if projected:
        big_b = 2 * skew**2 + 3 - flat
        big_c = skew**2 + 1 - flat
        t = big_c / big_b if skew == 0 else (big_b - mp.sqrt(big_b**2 - 4 * skew**2 * big_c)) / (2 * skew**2)
        assert 0 < t < 1
        skew = (1 - t) * skew
        flat = 1 + skew**2
    children = [(mv + c11 / c20 * x, c02 * y, skew, flat) for x, y in zip(u, cond)]
    return children, kappa < 1, projected


def papers_lines():
    lines = ["const std::vector<PapersCase> papers_cases{"]
    for name, w, u, v in POINT_SETS:
        raw = points_raw(w, u, v)
        children, limited, projected = papers_form(raw)
        kids = ", ".join(f"{{{fmt(child)}}}" for child in children)
        lines.append(f"    {{\"{name}\", {moment_initializer(block_moments(raw))}, {str(limited).lower()}, {str(projected).lower()},")
        lines.append(f"     {{{kids}}}}},")
    lines.append("};")
    return lines


# --- Seeded mixtures -----------------------------------------------------------


def seeded_mixtures(count):
    # Two bivariate Gaussians with binary-fraction means and Cholesky factors,
    # mixed with a binary-fraction weight, so that every moment is exact.
    generator = random.Random(20261224)
    grid = [F(k, 4) for k in range(-8, 9)]
    diagonal = [F(k, 4) for k in range(1, 7)]
    weights = [F(k, 8) for k in range(1, 8)]
    for _ in range(count):
        a = generator.choice(weights)
        components = []
        for _ in range(2):
            mean = (generator.choice(grid), generator.choice(grid))
            l11, l21, l22 = generator.choice(diagonal), generator.choice(grid) / 2, generator.choice(diagonal)
            components.append((mean, l11 * l11, l11 * l21, l21 * l21 + l22 * l22))

        def raw(i, j, components=components, a=a):
            parts = [raw_from_central(1, m[0], m[1], lambda p, q, vu=vu, cv=cv, vv=vv: gaussian_central(p, q, vu, cv, vv), i, j)
                     for m, vu, cv, vv in components]
            return a * parts[0] + (1 - a) * parts[1]

        yield raw


def seeded_lines():
    lines = ["const std::vector<SeededCase> seeded_cases{"]
    for raw in seeded_mixtures(200):
        children, limited, projected = papers_form(raw)
        printed = papers_form(raw, printed_flatness=True) if not limited and not projected else mp.nan
        lines.append(f"    {{{moment_initializer(block_moments(raw))}, {float(printed)!r}}},".replace("nan", "std::numeric_limits<double>::quiet_NaN()"))
    lines.append("};")
    return lines


# --- Degenerate inputs ---------------------------------------------------------

SHAPES = {
    "u_constant": ([1, 2, 1, 3], [F(0)] * 4, [F(-7, 10), F(1, 5), F(11, 10), F(5, 2)]),
    "v_constant": ([1, 2, 1, 3], [F(-1), F(1, 5), F(11, 10), F(5, 2)], [F(0)] * 4),
    "two_u_values": ([1, 2, 1, 3], [F(-7, 10), F(-7, 10), F(13, 10), F(13, 10)], [F(1, 10), F(13, 10), F(-1, 2), F(9, 10)]),
    "crossing_jets": ([F(2, 5), F(3, 5)], [F(-1), F(3, 2)], [F(2), F(-7, 10)]),
    "points_on_a_line": ([1, 2, 1, 3, 1], [F(-1), F(-1, 4), F(1, 2), F(5, 4), F(2)], [2 * x + F(3, 10) for x in [F(-1), F(-1, 4), F(1, 2), F(5, 4), F(2)]]),
}
OFFSETS = [F(0), F(1), F(10), F(100), F(1000)]
UNITS = [F(1, 10**6), F(1), F(10**6)]
MASSES = [F(1, 10**20), F(1), F(10**20)]


def degenerate_lines():
    lines = ["const std::vector<DegenerateCase> degenerate_cases{"]
    for name, (w, u, v) in SHAPES.items():
        for offset in OFFSETS:
            for unit in UNITS:
                for mass in MASSES:
                    raw = points_raw([mass * x for x in w], [unit * (x + offset) for x in u], [unit * (y + offset) for y in v])
                    lines.append(f"    {{DegenerateShape::{name}, {moment_initializer(block_moments(raw))}}},")
    lines.append("};")
    return lines


def near_perfect_lines():
    # v = 2 u + delta z, with z orthogonal to 1 and to u, so that
    # 1 - rho^2 = delta^2 var(z) / (4 var(u) + delta^2 var(z)), and delta chosen
    # so that 1 - rho^2 = 1e-8, and so that 1 - rho^2 = 1e-4 with u and v moved
    # by 1000, far from zero.
    u = [F(k, 4) for k in (-5, -3, -1, 1, 3, 5)]
    z = [F(1), F(-1), F(0), F(0), F(-1), F(1)]
    var_u = sum(x * x for x in u) / 6 - (sum(u) / 6) ** 2
    var_z = sum(x * x for x in z) / 6 - (sum(z) / 6) ** 2
    lines = []
    for name, gap, offset in (("near_perfect_correlation", F(1, 10**8), 0), ("near_perfect_correlation_far_from_zero", F(1, 10**4), 1000)):
        delta = F(float(mp.sqrt(to_mp(gap / (1 - gap) * 4 * var_u / var_z))))
        raw = points_raw([F(1)] * 6, [x + offset for x in u], [2 * x + delta * y + offset for x, y in zip(u, z)])
        exact_gap = 1 - central_moments(raw)(1, 1) ** 2 / (central_moments(raw)(2, 0) * central_moments(raw)(0, 2))
        assert abs(exact_gap - gap) < gap / 1000
        lines.append(f"const BlockMoments {name}{{{moment_initializer(block_moments(raw))}}};")
    return lines


# --- The determinant bound -----------------------------------------------------


def determinant_margin(clouds):
    """The largest |det(double) - det(exact)| / bound over random clouds, with
    det evaluated as the child statistics evaluate it: the means a_0 and
    variances b_1 of Wheeler's recurrence of each coordinate and the
    covariance M_{1,1} / M_{0,0} - mean_u mean_v."""
    generator = random.Random(42)
    worst = 0.0
    for _ in range(clouds):
        n = generator.randint(3, 9)
        offset_u = generator.choice(OFFSETS) * generator.choice([-1, 1])
        offset_v = generator.choice(OFFSETS) * generator.choice([-1, 1])
        unit = generator.choice(UNITS)
        mass = generator.choice(MASSES)
        base = [F(generator.randint(-64, 64), 32) for _ in range(n)]
        u = [unit * (x + offset_u) for x in base]
        v = [unit * (F(generator.randint(-64, 64), 40) + F(generator.randint(-32, 32), 32) * x + offset_v) for x in base]
        w = [mass * F(generator.randint(1, 32), 32) for _ in range(n)]
        raw = points_raw(w, u, v)
        exact = central_moments(raw)
        det_exact = exact(2, 0) * exact(0, 2) - exact(1, 1) ** 2
        m = {k: float(raw(*k)) for k in [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)]}
        mean_u = m[(1, 0)] / m[(0, 0)]
        mean_v = m[(0, 1)] / m[(0, 0)]
        var_u = (m[(2, 0)] - mean_u * m[(1, 0)]) / m[(0, 0)]
        var_v = (m[(0, 2)] - mean_v * m[(0, 1)]) / m[(0, 0)]
        cov = m[(1, 1)] / m[(0, 0)] - mean_u * mean_v
        det = var_u * var_v - cov * cov
        bound = 100 * EPS * (var_v * (var_u + 2 * mean_u * mean_u) + var_u * (var_v + 2 * mean_v * mean_v)
                             + 2 * abs(cov) * (abs(m[(1, 1)] / m[(0, 0)]) + abs(mean_u * mean_v)))
        worst = max(worst, abs(det - float(det_exact)) / bound)
    return worst


def main():
    margin = determinant_margin(2000)
    assert margin < 1.0, margin
    lines = ["// Generated by chyqmom_child_statistics.py; do not edit.", ""]
    for block in (gaussian_lines(), papers_lines(), seeded_lines(), degenerate_lines(), near_perfect_lines()):
        lines += block + [""]
    Path(__file__).with_suffix(".inc").write_text("\n".join(lines))
    print(f"Largest rounding of the covariance determinant over 2000 clouds: {margin:.3f} of its bound")


if __name__ == "__main__":
    main()
