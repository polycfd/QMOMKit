# QMOM

QMOM turns the raw moments $m_0,\ldots,m_{2N-1}$ of a one-dimensional number
density into an $N$-node Gauss quadrature with the Wheeler algorithm
[[Wheeler, 1974](https://www.doi.org/10.1216/RMJ-1974-4-2-287)]. The same
inversion reconstructs every one-dimensional sequence of recursive
[CQMOM](cqmom.md), except where a `hyperbolic` coordinate holds the $N+1$ nodes
of HyQMOM or a `generalized` coordinate the $N_G$ nodes of GQMOM. This is the
classical family; the others are in
[QMOM families](qmom_families.md). Public usage is in
[Moments and quadrature](../user/4_moments_and_quadrature.md#reconstruct);
moment and ordering conventions are in
[Numerical conventions](numerical_conventions.md).

## Wheeler inversion

`compute_recurrence` in [`src/wheeler.cpp`](../../src/wheeler.cpp) computes
Wheeler's $\sigma$ table row by row from $\sigma_{-1,l}=0$, $\sigma_{0,l}=m_l$,
$a_0=m_1/m_0$, $b_0=0$, for $k=1,\ldots,N-1$:

```math
\sigma_{k,l}=\sigma_{k-1,l+1}-a_{k-1}\,\sigma_{k-1,l}-b_{k-1}\,\sigma_{k-2,l},
\qquad
a_k=\frac{\sigma_{k,k+1}}{\sigma_{k,k}}-\frac{\sigma_{k-1,k}}{\sigma_{k-1,k-1}},
\qquad
b_k=\frac{\sigma_{k,k}}{\sigma_{k-1,k-1}} .
```

$a_k$ and $b_k$ are the three-term recurrence coefficients of the polynomials
orthogonal with respect to the moments. The Jacobi matrix $J$ has diagonal
$a_0,\ldots,a_{N-1}$ and off-diagonal $\sqrt{b_1},\ldots,\sqrt{b_{N-1}}$. With
normalized eigenvectors $Jv_i=\lambda_i v_i$,

```math
\xi_i=\lambda_i,\qquad w_i=m_0\,v_{0,i}^2 .
```

`symmetric_jacobi_eigen` ([Linear algebra](linear_algebra.md)) returns the
eigenvalues in ascending order, so abscissas come out sorted with their
weights. The moments are used as given, without centering or normalization,
and $\sum_i w_i=m_0$.

Since $\sigma_{k,k}=m_0\prod_{i=1}^{k}b_i$, a zero $\sigma_{k,k}$ means the
moments are carried by at most $k$ points, and a negative one after positive
ones that $m_0,\ldots,m_{2k}$ are the moments of no non-negative density.
Both tests below act on $\sigma_{k,k}$.

## Input checks and the cutoff

`compute_quadrature_at_scale` checks, in order:

1. `rmin` and `eabs` finite and non-negative, `cutoff` finite and positive;
   $N>0$; at least $2N$ moments, the first $2N$ finite. Failure is
   `invalid_input` with empty vectors. Higher moments are not read.
2. $m_0<0$: `not_realizable`.
3. $m_0<$ `cutoff`: `not_realizable`, message `Moment sequence has m0 < cutoff.`
4. $N=1$: one node $\xi=m_1/m_0$, $w=m_0$.

`cutoff` (default `1e-30`) is an absolute threshold on $m_0$ and the only
decision of the inversion that depends on the number density. Every other test
gives the same result after scaling all moments by a constant or changing the
unit of the coordinate. State candidates report $0\le m_0<$ `cutoff` as `empty`
instead of a failure ([Realizability](realizability.md#policies)).

## Rounding bound on the recurrence

`compute_recurrence` also runs the $\sigma$ recurrence with every term in
absolute value and takes a multiple of its diagonal as the rounding of
$\sigma_{k,k}$:

```math
\bar\sigma_{0,l}=|m_l|,\qquad
\bar\sigma_{k,l}=\bar\sigma_{k-1,l+1}+|a_{k-1}|\,\bar\sigma_{k-1,l}+|b_{k-1}|\,\bar\sigma_{k-2,l},
\qquad
\tau_k=100\,\varepsilon\,\max\!\left(\bar\sigma_{k,k},\ |m_0|\,s^{2k}\right),
```

with $\varepsilon$ the double epsilon and $s$ the coordinate scale below
($s=0$ drops the floor). Both $\sigma_{k,k}$ and $\tau_k$ scale as $m_0$
times the coordinate to the power $2k$, so the test depends on neither unit
nor number density. $\tau_k$ also grows with the cancellation of
a distribution far from the origin.

`compute_wheeler_recurrence` returns $a_k$, $b_k$, $\sigma_{k,k}$ and $\tau_k$
for $k=0,\ldots,N-1$ as `compute_recurrence` computes them for the
reconstruction, with $s=0$; entry 0 holds $\sigma_{0,0}=m_0$ and $\tau_0=0$,
since no test is made at $k=0$. The test of
[Fixed node count](#fixed-node-count) and step 1 of
[Adaptive reduction](#adaptive-reduction) act on these values. Its input
checks are those of `compute_quadrature_at_scale`, without the option and
`cutoff` tests, and $m_0=0$ is `not_realizable`.

## Fixed node count

With `adaptive = false`, the first $k\in\{1,\ldots,N-1\}$ with
$|\sigma_{k,k}|\le\tau_k$ ends the inversion with `not_realizable` and the
message `Moment sequence supports at most k nodes: …`, with $k$ filled in.
Without this test, rounding would decide whether a sequence on the boundary
passes, and that changes with unit and number density; an accepted quadrature
would also carry nodes made only of rounding. A non-finite recurrence or a
negative $b_k$ is also `not_realizable`. Otherwise the result has exactly $N$
nodes; `rmin` and `eabs` are not applied.

## Adaptive reduction

Adaptive inversion
[[Marchisio & Fox, 2013](https://www.doi.org/10.1017/CBO9781139016599)]
(`adaptive = true`, the default) selects its quadrature in two steps:

1. The usable count is $n=k$ for the first $k\in\{1,\ldots,N-1\}$ with
   $\sigma_{k,k}\le\tau_k$, zero within its rounding or negative, and $n=N$
   if there is none.
2. For $n_1=n,n-1,\ldots,2$, form the $n_1$-node quadrature from the leading
   coefficients and return the first that passes the two criteria below.

If $n=1$ or no quadrature passes, the result is the one-node quadrature
$(m_1/m_0,\ m_0)$ with `success`. A sequence with negative variance therefore
succeeds with one node that matches $m_0$ and $m_1$ only.

A quadrature with $n_1$ nodes is accepted when

```math
\frac{\min_i w_i}{\max_i w_i}>r_{\min},
\qquad
\begin{cases}
\dfrac{\min_{i\ne j}|\xi_i-\xi_j|}{\max_{i,j}|\xi_i-\xi_j|}>e_{\mathrm{abs}}, & n_1>2,\\
\dfrac{|\xi_1-\xi_0|}{\max(|\xi_0|,|\xi_1|)}>e_{\mathrm{abs}}, & n_1=2 .
\end{cases}
```

The weight ratio and, for $n_1>2$, the separation ratio are the criteria of
[[Yuan & Fox, 2011](https://www.doi.org/10.1016/j.jcp.2011.07.020)]. The
abscissas are sorted, so the smallest distance is the smallest gap between
neighbors and the largest is the span $\xi_{n_1-1}-\xi_0$. Two nodes have a
single distance, whose ratio to the span is always one. Yuan & Fox compare that
distance itself with `eabs`, which depends on the unit; QMOMKit divides it by
the larger abscissa magnitude instead, and two nodes at zero fail. Both
criteria are then independent of the unit, but the two-node test depends on the
origin: a pair whose gap is below `eabs` times its distance from zero collapses
to one node. `rmin` and `eabs` default to `1e-10` in
`QmomOptions` ([`include/qmomkit/qmom.hpp`](../../include/qmomkit/qmom.hpp))
and `WheelerOptions`
([`include/qmomkit/wheeler.hpp`](../../include/qmomkit/wheeler.hpp)); neither
has a `.qmom` key
([Reference](../user/8_reference.md#reconstruction-options)).

## Coordinate scales

`compute_quadrature(...)` and `compute_qmom(...)` use $s=0$: given moments
carry no solve rounding. CQMOM conditional moments do, so their inversion,
`internal::compute_conditional_quadrature`, or
`internal::compute_hyperbolic_conditional_quadrature` for the HyQMOM quadrature
of a `hyperbolic` coordinate
([QMOM families](qmom_families.md#hyperbolic-coordinates-in-cqmom)), or the
GQMOM reconstruction of a `generalized` coordinate
([QMOM families](qmom_families.md#generalized-coordinates-in-cqmom)), or the
three-node HyQMOM of the `chyqmom` coordinates
([QMOM families](qmom_families.md#chyqmom-in-cqmom)),
receives a positive $s$ in adaptive mode
([CQMOM](cqmom.md#the-recursion)): `cqmom_coordinate_scales`
([`src/coordinate_scales.cpp`](../../src/coordinate_scales.cpp)) takes
$s=\sqrt{M_2/M_0}$ of the marginal of the coordinate being inverted, else
$|M_1|/M_0$, else one. The CQMOM root inverts given moments and uses $s=0$. In
fixed mode CQMOM passes $s=0$ at every level, so its fixed-count test uses the
bound without the floor.

## Abscissa bounds

`QmomCase::abscissa_bounds` and the `compute_qmom(...)` overload taking
`std::optional<AbscissaBounds>` route through `select_bounded_quadrature`
([`src/internal/bounded_quadrature.hpp`](../../src/internal/bounded_quadrature.hpp)).
The bounds are an acceptance test around ordinary Wheeler inversion. A
candidate count $c$ inverts the first $2c$ moments and is accepted when it
succeeds with all nodes in $[\ell-t,\ u+t]$ with

```math
t=10^{-12}\max_i|\xi_i|.
```

Rounding can move a node that lies on a bound slightly outside it. That
rounding scales with the nodes, so the margin is relative to the largest node
magnitude. It decides the same in any unit and does not depend on the bounds. A
fixed reconstruction evaluates $c=N$ only and needs exactly $N$ nodes. An
adaptive one tries counts from $N$ down and keeps the first accepted. If none
is accepted, it returns the status and message of the last one tried. Its
inversion at $c$ returns fewer
nodes, $k$, when the moments carry fewer points or a larger rule fails the
`rmin` or `eabs` test. Each recurrence entry depends only on the moments up to
its own order, so every count from $k$ to $c$ gives the same rule. A rule of
$k$ nodes inside the bounds is therefore accepted, and one outside them makes
$k-1$ the next candidate. In evolution, an adaptive reconstruction starts
from the state's active count instead of $N$, and the post-source one may then
try one node more ([Phase-space evolution](phase_space_evolution.md#node-counts)).
Bounds must be finite with $\ell<u$, and $2N$ finite moments are required
whatever count is accepted.

## Cases, results and statuses

`QmomCase` holds `moments`, `node_count`, `qmom_options`, `abscissa_bounds`,
`family`, `generalized_options` and `absorbing_lower`. `compute_qmom(case)`
forwards all but `absorbing_lower`, which only state evolution reads
([Phase-space evolution](phase_space_evolution.md#absorbing-lower-boundary)).
`compute_qmom(...)` maps `QuadratureStatus` one to one onto `QmomStatus`:

| Status | Cause |
| --- | --- |
| `success` | A quadrature was accepted, in adaptive mode possibly with fewer nodes than requested. |
| `invalid_input` | Invalid options or bounds, bounds with a family that takes none, no nodes, too few or non-finite moments. |
| `not_realizable` | $m_0<0$, $m_0<$ `cutoff`, a fixed count the moments do not support, negative $b_k$, non-finite recurrence or eigenpairs, an unconverged eigensolve, or nodes outside the bounds. |

`ok()` is true only for `success`; the accepted node count is `weights.size()`.
Data returned with a failure is diagnostic, such as a one-node quadrature or the
rejected candidate, and empty for invalid input. Callers test the status, never
whether the vectors are empty.

## Where the code lives

| Function | File | Role |
| --- | --- | --- |
| `compute_qmom` | [`src/public_api.cpp`](../../src/public_api.cpp) | Public entry; family and bounds dispatch, status mapping. |
| `compute_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Public low-level Wheeler inversion, $s=0$. |
| `compute_wheeler_recurrence` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Public Wheeler recurrence and rounding bounds, $s=0$. |
| `compute_conditional_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Inversion of CQMOM conditional moments with scale $s$, for every branch except those that take the HyQMOM quadrature of a `hyperbolic` coordinate, those of a `generalized` coordinate and those of `chyqmom` coordinates. |
| `select_bounded_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Bounds acceptance for QMOM and CQMOM. |
| `cqmom_coordinate_scales` | [`src/coordinate_scales.cpp`](../../src/coordinate_scales.cpp) | Coordinate scales $s$. |
