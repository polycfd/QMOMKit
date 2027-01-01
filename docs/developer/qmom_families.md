# QMOM families

A QMOM family, `QmomCase::family`
([`include/qmomkit/qmom.hpp`](../../include/qmomkit/qmom.hpp)), decides how the
moments of one coordinate become a quadrature. `classical`, the default, is
QMOM with the Wheeler inversion of [QMOM](qmom.md): $m_0,\ldots,m_{2N-1}$ for
up to $N$ nodes. `hyperbolic` is HyQMOM: $m_0,\ldots,m_{2N}$ for up to $N+1$
nodes. `generalized` is GQMOM: $m_0,\ldots,m_{2N}$ for up to $N_G>N$ nodes,
with $N_G$ set in `QmomCase::generalized_options`. The value `chyqmom` is not a
QMOM family. It declares the two coordinates of a CQMOM hierarchy that CHyQMOM
reconstructs together ([CHyQMOM](#chyqmom)). This page describes where a family
enters the code and the mathematics of each family other than `classical`.

## Where a family enters the code

| Concern | Code | Behavior |
| --- | --- | --- |
| Moments read | `internal::qmom_required_moment_count` ([`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp)) | $2N$ for `classical` and $2N+1$ otherwise, for node count $N$, the one definition cases, state candidates, the evolution and the configuration use. |
| Maximum node count | `QmomState::maximum_node_count()` ([`include/qmomkit/qmom.hpp`](../../include/qmomkit/qmom.hpp)) | $N$, $N+1$ or $N_G$ for the case's node count $N$. |
| Reconstruction | `compute_qmom_from_moments` ([`src/public_api.cpp`](../../src/public_api.cpp)) | `compute_qmom(const QmomCase&)` and state candidates pass the case's family and its settings, which a state keeps (`QmomState::family()`, `QmomState::generalized_options()`). The `compute_qmom` overloads that take options pass `classical`. `classical` takes the paths of [QMOM](qmom.md), `hyperbolic` calls `compute_hyperbolic_quadrature` and `generalized` calls `compute_generalized_quadrature` for the normal continuation and `compute_bounded_generalized_quadrature` for the gamma, lognormal and beta continuations, each with `node_count` as $N$. `chyqmom` is `invalid_input` ([CHyQMOM](#chyqmom)). Abscissa bounds with `hyperbolic` or the normal continuation are `invalid_input` before any reconstruction. For `generalized`, `internal::takes_abscissa_bounds` ([`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp)) decides which continuations take bounds, for the reconstruction and the configuration alike. |
| Evolution | `holds_full_quadrature`, `full_quadrature_request`, `reduced_quadrature_request`, `current_reconstruction_request` ([`src/phase_space_evolution.cpp`](../../src/phase_space_evolution.cpp)) | The count rule of [Phase-space evolution](phase_space_evolution.md#node-counts). The family's full quadrature is requested from the family. A reduced quadrature is requested from the classical family for `classical` and `hyperbolic`, and from the family itself for `generalized`. Every request carries the state's abscissa bounds. A growth trial of `generalized` is a single attempt at the base node count it asks for, through `internal::compute_qmom_growth_trial` ([`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp), defined in [`src/public_api.cpp`](../../src/public_api.cpp)). |
| Configuration | `parse_qmom_family`, `parse_generalized_options`, `infer_qmom_initial_maximum_order`, `create_family_qmom_case`, `parse_cqmom_families`, `parse_cqmom_generalized_options`, `parse_cqmom_case_settings` ([`src/configuration.cpp`](../../src/configuration.cpp)) | `[phase_space] qmom_family`, the `generalized_node_counts`, `generalized_continuation` and `generalized_nu` of the generalized family, the default `[initial] maximum_order` from the moments the family reads, and the case with the family and its moments. In a CQMOM file, the `qmom_family` list and the lists of the generalized keys, with one entry per coordinate, the rules of the `chyqmom` coordinates, and the refusal of bounds on a `hyperbolic` or `chyqmom` coordinate and on a `generalized` coordinate with the `normal` continuation ([Configuration and output](configuration_and_output.md#mapping-to-objects)). A QMOM file refuses `chyqmom`. |
| CQMOM | `PhaseSpaceHierarchy::families()` ([`include/qmomkit/phase_space_hierarchy.hpp`](../../include/qmomkit/phase_space_hierarchy.hpp)) | The hierarchy holds the family of each coordinate and accepts `classical`, `hyperbolic` and `generalized` at every level of the conditioning order ([Hyperbolic coordinates in CQMOM](#hyperbolic-coordinates-in-cqmom), [Generalized coordinates in CQMOM](#generalized-coordinates-in-cqmom), [Children of a generalized coordinate](#children-of-a-generalized-coordinate)), and `chyqmom` for two or three coordinates that are the last in conditioning order, with only `classical` coordinates before them ([CHyQMOM in CQMOM](#chyqmom-in-cqmom)). |
| Characteristic speeds | `compute_hyqmom_characteristic_speeds` ([`src/public_api.cpp`](../../src/public_api.cpp)) | `invalid_input` for every family other than `hyperbolic`, for which they are the [speeds](#characteristic-speeds) of the quadrature reconstructed from the stored moments, with their [weights and the closure moment](#weights-and-closure-moment). |

Every `switch` over `QmomFamily` has a case per family and no `default`, so the
compiler's `-Wswitch` names each place a new family must handle.

## Hyperbolic

HyQMOM [[Fox & Laurent, 2022](https://www.doi.org/10.1137/21M1406143)] closes
$m_{2N+1}$ from $m_0,\ldots,m_{2N}$ on the real line so that the moment system
of free transport is globally hyperbolic, as shown for $N\le9$ (Fox & Laurent,
2022, Theorems 4.6 and 4.8). The internal `compute_hyperbolic_quadrature`
([`src/internal/hyperbolic_quadrature.hpp`](../../src/internal/hyperbolic_quadrature.hpp))
returns the $(N+1)$-node quadrature of that closure, which reproduces
$m_0,\ldots,m_{2N}$ and the closed $m_{2N+1}$. It uses $s=0$, as
`compute_quadrature(...)` does, and `compute_hyperbolic_conditional_quadrature`
takes the coordinate scale $s$ of conditional moments. HyQMOM is defined on the
real line, so abscissa bounds give the message
`The hyperbolic QMOM family takes no abscissa bounds.`

### Reconstruction

`compute_recurrence` runs the table of
[Wheeler inversion](qmom.md#wheeler-inversion) on $2N+1$ moments: one more
column in every row $k<N$, and row $N$, whose only entry is $\sigma_{N,N}$, with
$b_N=\sigma_{N,N}/\sigma_{N-1,N-1}$ and $\tau_N$. The entries for $k<N$ are
those of the $2N$-moment table. $a_N$ would need $m_{2N+1}$; the closure (Fox &
Laurent, 2022, eq. 4.16, or eq. 4.13 in standardized moments) sets it:

```math
a_N=\frac{1}{N}\sum_{k=0}^{N-1}a_k .
```

For $N=2$, this closure differs from that of the earlier HyQMOM
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025)], which
sets $a_2=0$ in standardized moments and so places the middle node at the mean.
The two closures give different characteristic speeds inside the realizable set
(Fox & Laurent, 2022, Sections 1 and 7).

The quadrature is the Gauss quadrature of $J_{N+1}$, with diagonal
$a_0,\ldots,a_N$ and off-diagonal $\sqrt{b_1},\ldots,\sqrt{b_N}$, the matrix
associated with the closure (Fox & Laurent, 2022, Section 7). For moments
symmetric about their mean, every $a_k$ is the mean, the closure is exact, and
the quadrature is the classical $(N+1)$-node Gauss quadrature of
$m_0,\ldots,m_{2N}$ and the symmetric $m_{2N+1}$. As $b_N\to0$, $J_{N+1}$ splits
into $J_N$ and the entry $a_N$: the quadrature tends to the classical $N$-node
quadrature and a node at $a_N$ of vanishing weight. On the boundary of the
realizable set the moments determine the distribution, a sum of at most $N$
weighted points (Fox & Laurent, 2022, Section 2.4), and the classical quadrature
is that distribution.

The input checks are those of
[Input checks and the cutoff](qmom.md#input-checks-and-the-cutoff) with $2N+1$
moments, messages naming `node_count`, the message `Moment sequence has fewer
than 2*n+1 entries.`, and no one-node shortcut: $N=1$ gives the two nodes of
$J_2$. The rounding test runs to $k=N$:

| Moments | Adaptive | Fixed |
| --- | --- | --- |
| Interior: $\sigma_{k,k}>\tau_k$ for $k=1,\ldots,N$ | Quadrature of $J_{N+1}$, without `rmin` and `eabs` | Quadrature of $J_{N+1}$ |
| On or below the boundary: first $k$ with $\sigma_{k,k}\le\tau_k$ | The classical selection from $k$, exactly what `compute_quadrature(moments, N, options)` returns | `supports at most k nodes` or the negative $b$ |

Before the quadrature of $J_{N+1}$, both modes check $a_0,\ldots,a_N$ and
$b_1,\ldots,b_N$ as in [Fixed node count](qmom.md#fixed-node-count), and a
failed eigensolve is the result. If $\sigma_{N,N}$ overflows, so does $\tau_N$.
Adaptive mode then takes the classical selection, since $\sigma_{N,N}\le\tau_N$
holds; fixed mode skips the non-finite $\tau_N$ and reports a non-finite
recurrence, even where `compute_quadrature(moments, N, options)`, which does not
read $m_{2N}$, would succeed.

Adaptive mode applies `rmin` and `eabs` only to the classical quadratures.
Applied to the quadrature of $J_{N+1}$, they would reduce interior moments to a
quadrature outside the closure: the classical $N$-node quadrature does not
reproduce $m_{2N}$, and its closure is QMOM's, which is only weakly hyperbolic
(Fox & Laurent, 2022, Theorem 4.3). They are not needed either. The rounding
test already excludes nodes made of rounding, as in fixed mode, and near the
boundary the node of small weight tends to $a_N$, a mean of well-determined
coefficients, with a weight that vanishes continuously. So every interior result
is the HyQMOM quadrature, and every boundary result its limit. A reduced result
is always a classical quadrature of at most $N$ nodes, and only on or below the
boundary.

### Characteristic speeds

The moment system $\partial_t m_k+\partial_x m_{k+1}=0$, $k=0,\ldots,2N$, closed
by HyQMOM has the characteristic polynomial $P_{2N+1}=Q_NR_{N+1}$, with $Q_N$
the $N$-th monic orthogonal polynomial of the recurrence and

```math
R_{N+1}(\lambda)=(\lambda-a_N)\,Q_N(\lambda)-\beta_NQ_{N-1}(\lambda),\qquad \beta_N=\frac{2N+1}{N}\,b_N
```

(Fox & Laurent, 2022, Theorem 4.6, eqs. 4.11, 4.13 and 4.16), shown for $N\le9$
and postulated beyond; the verification checks it for sample moments up to
$N=10$ ([QMOM verification](../../tests/verification/qmom/README.md#hyqmom)). Its
$2N+1$ roots, the characteristic speeds, are the eigenvalues of $J_N$, diagonal
$a_0,\ldots,a_{N-1}$ and off-diagonal $\sqrt{b_1},\ldots,\sqrt{b_{N-1}}$, and of
$K_{N+1}$, which is $J_{N+1}$ with $\sqrt{\beta_N}$ in place of $\sqrt{b_N}$
(Fox & Laurent, 2022, eqs. 4.17 and 4.18); $\beta_N$ enters only the speeds,
never the quadrature. For $\beta_N>0$ the roots of $R_{N+1}$ strictly separate
those of $Q_N$ (Fox & Laurent, 2022, Theorem 4.8), so the speeds are distinct.

The public `compute_hyqmom_characteristic_speeds(state)`
([`src/public_api.cpp`](../../src/public_api.cpp)) returns the speeds of the
quadrature that `compute_qmom(...)` reconstructs from the state's stored moments
with its node count, family and options:

| Quadrature reconstructed from the stored moments | Speeds |
| --- | --- |
| $N+1$ nodes | The eigenvalues of $J_N$ and $K_{N+1}$: $2N+1$ values |
| A classical quadrature of $k\le N$ nodes | Its $k$ abscissas, the roots of $Q_k$, each twice, and its closure $a_k$, the mean of $a_0,\ldots,a_{k-1}$, which is the trace of $J_k$ over $k$ and so the mean of the abscissas: $2k+1$ values |

The second row is the $k$-node system on its own boundary, $\beta_k=0$, where
$R_{k+1}(\lambda)=(\lambda-a_k)\,Q_k(\lambda)$ (Fox & Laurent, 2022, Remark
4.9). At $k=N$ it is the first row with $\beta_N=0$, so the speeds are
continuous as the moments approach the boundary. Fox & Laurent (2022) define no
speeds on the boundary for $k<N$; returning those of the $k$-node system is
QMOMKit's choice.

The speeds count only the nodes that the stored moments resolve.
[Node advection](phase_space_evolution.md#node-advection) moves the nodes
without reconstructing them, so a state can hold more nodes than its moments
resolve, for example after drag has brought its nodes together; its speeds are
then those of the fewer nodes of the quadrature reconstructed from its stored
moments. For a state that holds a classical quadrature, the speeds reproduce its
abscissas only to rounding, since they come from the quadrature reconstructed
from its stored moments, not from its nodes. Even when the moments resolve all
$N+1$ moved nodes, these nodes need not be the HyQMOM quadrature of the stored
moments, because $N+1$ nodes have one parameter more than $m_0,\ldots,m_{2N}$
fix. Their $m_{2N+1}$ is then not the closure. For this reason, the speeds and
the nodes for a host's fluxes
([Coupling QMOMKit](../user/6_coupling_qmomkit.md#fluxes-for-transport)) come
from the quadrature reconstructed from the stored moments, not from the moved
nodes.

The internal `compute_hyperbolic_characteristic_speeds(moments, N, options)` and
`compute_hyperbolic_quadrature` share `hyperbolic_recurrence`: the input checks,
the recurrence of $m_0,\ldots,m_{2N}$ with the closure, and the decision of
[Reconstruction](#reconstruction). The speeds therefore cannot decide
differently from the reconstruction. A failed reconstruction is returned with
its status and message, no speeds or weights and a zero closure moment, so
fixed mode is `not_realizable` when the moments no longer support $N+1$ nodes.
For $N+1$ nodes, the speeds take $J_N$ and $K_{N+1}$ from the recurrence in
place of the eigensolve of $J_{N+1}$. An eigensolve that does not converge, or
a speed or the closure moment beyond the range of a double, is
`not_realizable`. Each call records one `wheeler_calls`
([Performance counters](performance_counters.md)).

### Weights and closure moment

The speeds carry weights for a kinetic flux that splits the flux of $m_k$ over
the speeds instead of the nodes, as
[Patel, Desjardins & Fox (2019)](https://doi.org/10.1016/j.jcpx.2019.100006),
eqs. 13 and 14, do for the closure of Fox, Laurent & Vié (2018). For $N+1$
nodes, the $2N+1$ speeds are distinct, so exactly one set of weights, one per
speed, gives them the moments $m_0,\ldots,m_{2N}$. With $\mu^J$ the Gauss
weights of $J_N$ and $\mu^K$ those of $K_{N+1}$, $m_0$ times the squared first
components of their eigenvectors, these weights are

```math
w=\frac{N+1}{2N+1}\,\mu^J\ \text{at the eigenvalues of}\ J_N,\qquad
w=\frac{N}{2N+1}\,\mu^K\ \text{at the eigenvalues of}\ K_{N+1}.
```

The Gauss quadrature of $J_N$ has the moments $m_0,\ldots,m_{2N-1}$ and
$m_{2N}-h_N$, with $h_N=m_0b_1\cdots b_N$. That of $K_{N+1}$ shares
$a_0,\ldots,a_{N-1}$ and $b_1,\ldots,b_{N-1}$, so it has $m_0,\ldots,m_{2N-1}$
and $m_{2N}-h_N+\beta_Nh_{N-1}$. The two factors sum to one, and
$N\beta_N/(2N+1)=b_N$, so the weights give the speeds the moment $m_{2N}$. The
moment $m_{2N+1}$ of the quadrature of $J_{N+1}$ exceeds that of $J_N$ by
$h_N(2S+a_N)$, with $S=a_0+\cdots+a_{N-1}$, and the moment $m_{2N+1}$ of the
quadrature of $K_{N+1}$ exceeds that of $J_N$ by $\beta_Nh_{N-1}(2S+a_N)$. So
the weights also give the speeds $m_{2N+1}$ of the quadrature of $J_{N+1}$, the
closure. The same follows from
$\langle P_{2N+1}\rangle=0$ (Fox & Laurent, 2022, Corollary 3.3): any weights
that give the roots of $P_{2N+1}$ the moments $m_0,\ldots,m_{2N}$ give them the
closure as $m_{2N+1}$. For $\beta_N>0$ the Gauss weights are positive, and so
are the weights. The weights need no further eigensolve, since the speeds
already compute the eigenvectors of $J_N$ and $K_{N+1}$.

For a classical quadrature of $k$ nodes, the weights are the limit of those of
the $k$-node system as $\beta_k\to0$. $K_{k+1}$ then splits into $J_k$ and the
entry $a_k$, whose Gauss weight vanishes. The copy of each abscissa from $J_k$
has $(k+1)/(2k+1)$ of its weight, the copy from $K_{k+1}$ has $k/(2k+1)$, and
the mean has weight zero. Since the roots of $R_{k+1}$ separate those of $Q_k$
(Fox & Laurent, 2022, Theorem 4.8), the eigenvalue of $K_{k+1}$ that tends to
an abscissa below the mean $a_k$ approaches it from below, and one that tends
to an abscissa above the mean from above. So the copy from $K_{k+1}$ comes
first below the mean and second otherwise, and for $k=N$ the weights of an
abscissa that differs from the mean are continuous as the moments reach the
boundary. At an abscissa equal to the mean, which is always the case for one
node, two eigenvalues of $K_{k+1}$ approach it from both sides and share the
weight of the copy from $K_{k+1}$. The weights at the three equal speeds then
jump at the boundary, but their sum does not. The speeds have all moments of
the classical quadrature, so a kinetic flux over the speeds is the flux of its
nodes.

`closure_moment` is $m_{2N+1}$ of the reconstructed quadrature. For $N+1$ nodes,
`hyperbolic_closure_moment` computes it as $m_0$ times entry $(0,0)$ of
$J_{N+1}^{2N+1}$. A diagonal scaling that leaves $e_1$ unchanged takes $J_{N+1}$
to the tridiagonal matrix with the same diagonal, $b_1,\ldots,b_N$ above it and
ones below it, so the powers act on $e_1$ through that matrix, without square
roots. For a classical quadrature, it is $\sum_i w_i\xi_i^{2N+1}$ of its nodes.

### Hyperbolic coordinates in CQMOM

A coordinate of a CQMOM hierarchy is `hyperbolic` when its entry in
`HierarchyFamilies` says so
([CQMOM](cqmom.md#counts-of-a-coordinate)). With node count $N$, the
coordinate reads $m_0,\ldots,m_{2N}$ in every branch, and its quadrature holds
up to $N+1$ nodes. Each branch is reconstructed as a QMOM state of the
`hyperbolic` family is, by the count rule of
[Phase-space evolution](phase_space_evolution.md#node-counts). A branch whose
ceiling is $N+1$ is reconstructed by HyQMOM with node count $N$, as described
in [Reconstruction](#reconstruction). A branch whose ceiling is $c\le N$ is
reconstructed by the classical inversion with at most $c$ nodes. A branch that
grows therefore passes through the classical quadratures of $1,\ldots,N$ nodes
before it reaches the $N+1$ nodes of HyQMOM, and never grows from $N-1$ nodes
to $N+1$. In fixed mode, every branch must return $N+1$ nodes, so a branch
whose moments lie on the boundary fails as `qmom_failed`.

Conditional moments carry the rounding of the solve that produced them
([CQMOM](cqmom.md#the-recursion)). In adaptive mode, a branch below the root
therefore calls `compute_hyperbolic_conditional_quadrature` with the scale $s$
of its coordinate ([QMOM](qmom.md#coordinate-scales)), which adds the floor
$m_0 s^{2k}$ to the rounding bound $\tau_k$ of the recurrence, as
`compute_conditional_quadrature` does for the classical inversion. The root
reconstructs data and keeps $s=0$, and fixed mode passes $s=0$ at every level,
as for a classical coordinate. With $s=0$, the conditional function returns the
quadrature of `compute_hyperbolic_quadrature` bit for bit.

The children of a `hyperbolic` coordinate are conditioned on its $N+1$ nodes
$\xi_\alpha$ with weights $w_\alpha$. Their mixed moments $M_{p,q}$ have the
parent orders $p=0,\ldots,N$, one more than the children of a `classical`
coordinate with the same node count, so the conditional Vandermonde system is
square, of size $N+1$, and has one solution. Because the HyQMOM quadrature
reproduces $m_0,\ldots,m_{2N}$, this solution is exact for polynomial
conditional moments: if a conditional moment of the children is a polynomial
$P$ of degree at most $N$ in the parent coordinate, then
$\sum_\alpha w_\alpha \xi_\alpha^p P(\xi_\alpha) = M_{p,q}$ for every
$p\le N$, and the children receive $P(\xi_\alpha)$. The verification cases of
[`hyperbolic_coordinates.cpp`](../../tests/verification/cqmom/hyperbolic_coordinates.cpp)
check this exactness for a conditional mean of degree 2 with $N=2$, and for
conditional moments of degree up to 3 with $N=3$. A branch that holds a
classical quadrature of $k\le N$ nodes conditions its children on those nodes
with the parent orders $0,\ldots,k-1$, as a reduced classical branch does,
which a verification case checks for a hyperbolic parent on the boundary.

### Where the code lives

| Function | File | Role |
| --- | --- | --- |
| `compute_hyperbolic_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Internal HyQMOM reconstruction, $s=0$. |
| `compute_hyperbolic_conditional_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Internal HyQMOM reconstruction of conditional moments at the coordinate scale $s$, for the branches of a `hyperbolic` CQMOM coordinate. |
| `compute_hyqmom_characteristic_speeds` | [`src/public_api.cpp`](../../src/public_api.cpp) | Public HyQMOM characteristic speeds, their weights and the closure moment of a state: family dispatch, then the internal speeds of the stored moments with the state's node count and options. |
| `compute_hyperbolic_characteristic_speeds` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Internal speeds, weights and closure moment of $m_0,\ldots,m_{2N}$, those of the quadrature `hyperbolic_recurrence` decides. |
| `hyperbolic_closure_moment` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | $m_{2N+1}$ of the quadrature of $J_{N+1}$, from the recurrence. |
| `hyperbolic_recurrence`, `hyperbolic_closure` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The input checks, the recurrence with the closure and the decision that the reconstruction and the speeds share; the closure $a_N$. |

## Generalized

GQMOM [[Fox, Laurent & Passalacqua, 2023](https://doi.org/10.1016/j.jaerosci.2022.106096)]
reconstructs $m_0,\ldots,m_{2N}$ like QMOM and continues the recurrence of their
orthogonal polynomials beyond the coefficients the moments determine, so that
the quadrature has $N_G>N$ nodes and still reproduces $m_0,\ldots,m_{2N}$ (Fox
et al., 2023, eq. 14). The continuation chooses a number density among the many
with these moments, and its higher moments lie in the interior of moment space.
The internal `compute_generalized_quadrature`
([`src/internal/generalized_quadrature.hpp`](../../src/internal/generalized_quadrature.hpp))
returns the quadrature with its base node count. It takes the coordinate scale
$s$ ([QMOM](qmom.md#coordinate-scales)), which is zero for QMOM, as in
`compute_quadrature(...)`, and positive for the conditional moments of an
adaptive CQMOM branch
([Generalized coordinates in CQMOM](#generalized-coordinates-in-cqmom)).
`QmomCase::generalized_options` holds $N_G$,
which has no default, the continuation, and the parameter $\nu$ of the normal
continuation. The `normal` continuation is for a number density on the real
line, so abscissa bounds give the message
`The normal continuation of the generalized QMOM family takes no abscissa bounds.`
The `gamma` and `lognormal` continuations are for a number density on
$[\ell,\infty)$, with $\ell$ the lower abscissa bound, and the `beta`
continuation for one on $[\ell,u]$. Their nodes must lie within the bounds
([Gamma continuation](#gamma-continuation),
[Lognormal continuation](#lognormal-continuation),
[Beta continuation](#beta-continuation)).

### Reconstruction

`compute_recurrence` runs the table of
[Wheeler inversion](qmom.md#wheeler-inversion) on $2N+1$ moments. Its entries
for $k<N$ do not depend on $m_{2N}$, so they are those of the $2N$-moment table,
and row $N$, whose only entry is $\sigma_{N,N}$, adds $b_N$ and $\tau_N$. First,
a classical quadrature of $k\le N$ nodes is found:

| Mode | Classical quadrature |
| --- | --- |
| Adaptive | The classical selection from the first $k\le N$ with $\sigma_{k,k}\le\tau_k$, or from $N$, with `rmin` and `eabs`: exactly what `compute_quadrature(moments, N, options)` returns at $s=0$, and `internal::compute_conditional_quadrature` at a positive $s$ |
| Fixed | The checks of [Fixed node count](qmom.md#fixed-node-count) for $N$ nodes, then the $N$-node rule |

Then, since $\sigma_{k,k}=m_0b_1\cdots b_k$, the test $\sigma_{k,k}>\tau_k$
decides whether $b_k$ is resolvably positive. If it is, the $k$-node quadrature
is continued to $N_G$ nodes. Fixed mode gives `not_realizable` with the message
`Wheeler recurrence produced non-finite values.` where $\sigma_{k,k}$ or
$\tau_k$ is not finite. In adaptive mode, an overflowed $\sigma_{k,k}=\pm\infty$
has an infinite $\tau_k$, so $\sigma_{k,k}\le\tau_k$ holds and the result is
the classical $k$-node quadrature, whose coefficients are finite. Whether the
overflow gives $\pm\infty$ or NaN can depend on the build, for example on
whether it fuses multiply-adds. A NaN fails $\sigma_{k,k}\le\tau_k$, and
adaptive mode then reports the non-finite $b_k$ of the continuation as
`not_realizable`. If $\sigma_{k,k}$ is zero within $\tau_k$, the moments lie on
the boundary of moment space at $k$ nodes, where GQMOM is QMOM (Fox et al.,
2023, Section 5), and the result is the classical $k$-node quadrature. Below
$-\tau_k$, $b_k$ is negative and the moments lie below the boundary: adaptive
mode returns the classical $k$-node quadrature, as the classical selection
does, and fixed mode is `not_realizable` with the message of a negative $b$.
The base node count is $k$, so fixed mode always returns base node count $N$:
$N_G$ nodes in the interior and the classical $N$ nodes on the boundary.

The normal, gamma, lognormal or beta continuation, below, gives the
coefficients of $N_G$ nodes. The quadrature is the Gauss quadrature of
$J_{N_G}$, with diagonal $a_0,\ldots,a_{N_G-1}$ and off-diagonal
$\sqrt{b_1},\ldots,\sqrt{b_{N_G-1}}$, from the tridiagonal eigensolver of
[Linear algebra](linear_algebra.md#tridiagonal-eigensolver). The memory of
the eigensolver grows as $N_G$ and its time as about $N_G^2$. The eigensolver
keeps the small nodes of the gamma and lognormal continuations, whose
continued coefficients can grow by orders of magnitude, accurate relative to
their own size. Since $N_G$ has no cap, an $N_G$ too large for the memory
makes `compute_qmom(...)` throw `std::bad_alloc` or `std::length_error`.
Before the eigensolve, the continued coefficients are checked as in
[Fixed node count](qmom.md#fixed-node-count), so an overflow gives
`not_realizable` with the message
`Wheeler recurrence produced non-finite values.`

`rmin` and `eabs` act on the classical quadratures only. The continued nodes
carry the tails of the number density, whose weights can be far below `rmin`
(Fox et al., 2023, Fig. 1), and the test on $b_k$ already excludes nodes made of
rounding.

$N_G$ is carried in `generalized_options`, independently of $N$ and $k$, so a
reduced quadrature is continued to the same $N_G$ nodes as the full one. A
reconstruction with node count $k$ of the same moments that finds the same $k$
nodes returns the identical result, which is what the evolution relies on
([Phase-space evolution](phase_space_evolution.md#node-counts)).

The input checks, in this order:

| Condition | Status | Message |
| --- | --- | --- |
| abscissa bounds with the normal continuation | `invalid_input` | `The normal continuation of the generalized QMOM family takes no abscissa bounds.` |
| abscissa bounds with a non-finite value or $\ell\ge u$, with the gamma, lognormal or beta continuation | `invalid_input` | `Bounded-support interval must have finite lower < upper values.` |
| non-finite $\nu$ with the normal continuation | `invalid_input` | `The generalized parameter nu must be finite.` |
| $N_G\le N$, which includes an unset $N_G=0$ | `invalid_input` | `The generalized node count must exceed node_count.` |
| a continuation outside `GeneralizedContinuation` | `invalid_input` | `Unsupported generalized continuation.` |
| the checks of [Input checks and the cutoff](qmom.md#input-checks-and-the-cutoff) with $2N+1$ moments and no one-node shortcut, with the message `Moment sequence has fewer than 2*n+1 entries.` | | |

### Normal continuation

The normal continuation (Fox et al., 2023, Definition 1, eqs. 21 and 22)
continues the recurrence of $k$ nodes with

```math
a_i=\frac{1}{k}\sum_{j=0}^{k-1}a_j\quad(i\ge k),\qquad b_i=\Big(\frac{i}{k}\Big)^{\nu}b_k\quad(i>k).
```

Eq. 22 writes $a_i$ as the mean of $a_0,\ldots,a_{i-1}$, which equals the mean
of $a_0,\ldots,a_{k-1}$ for every $i\ge k$, so the code computes it once. For
Gaussian moments and $\nu=1$, these are the coefficients of the Hermite
polynomials (eq. 20), and the quadrature is the Gauss-Hermite rule. Larger
$\nu$ gives heavier tails, and $\nu=0$ with $k=1$ gives the Chebyshev
polynomials of the second kind on a finite interval (Fox et al., 2023, Fig. 1
and footnote 2). An overflow of $(i/k)^\nu$ for a large $\nu$ fails the check
of the continued coefficients.

A strongly negative $\nu$ makes the continued $b_i$ tiny. Where their square
roots fall below the resolution of the diagonal $a_i$, many continued nodes
coincide in double precision and their weights are zero, for example at
$k=1$, $N_G=101$ and $\nu=-20$. The result is still a success and reproduces
$m_0,\ldots,m_{2k}$ to rounding. This is a shortcoming of double precision,
not of the method, and QMOMKit leaves it as it is.

### Gamma continuation

The gamma continuation (Fox et al., 2023, Definition 2, eqs. 23–26) is for a
number density on $[\ell,\infty)$, with $\ell$ the lower abscissa bound.
Subtracting $\ell$ from every $a_i$ shifts the recurrence exactly to
$[0,\infty)$, where it is written with
$a_0=\zeta_1$, $a_i=\zeta_{2i}+\zeta_{2i+1}$ and $b_i=\zeta_{2i-1}\zeta_{2i}$
(eq. 23). The recurrence of $k$ nodes gives $\zeta_1,\ldots,\zeta_{2k}$, and
Definition 2's $\alpha=m_1^2/(m_2m_0-m_1^2)-1$ is $\zeta_1/\zeta_2-1$ in the
shifted moments. The continuation (eq. 25, with $k$ in place of $n$, as for the
normal continuation) is

```math
\zeta_{2i-1}=\frac{i+\alpha}{k+\alpha}\,\zeta_{2k-1},\qquad \zeta_{2i}=\frac{i}{k}\,\zeta_{2k}\qquad(i>k),
```

and eq. 26 gives $a_i=\zeta_{2i}+\zeta_{2i+1}$ for $i\ge k$ and
$b_i=\zeta_{2i-1}\zeta_{2i}$ for $i>k$, with every $a_i$ shifted back by $\ell$. Eq. 26 is
stated for $i>n$, but $a_n$ needs the continued $\zeta_{2n+1}$ as well, as the
paper's selection of every $\zeta_i$ with $i>2n$ implies. For the moments of a
gamma number density, these are the coefficients of the Laguerre polynomials
(eq. 24), from every $k$.

The abscissa bounds $[\ell,u]$, $[0,\text{DBL\_MAX}]$ without explicit bounds, are the
interval of the continuation. `compute_bounded_generalized_quadrature` selects
as bounded classical QMOM does ([Abscissa bounds](qmom.md#abscissa-bounds)): a
reconstruction is accepted when it succeeds and its nodes pass
`abscissas_inside_bounds`, the check of bounded classical QMOM. Fixed mode
tries node count $N$ only. When a reconstruction is rejected, adaptive mode
tries again with one node fewer than the base node count of the rejected
reconstruction, down to one node, so the continuation runs once per base node
count. A growth trial of the evolution makes a single attempt
instead ([Phase-space evolution](phase_space_evolution.md#node-counts)). Moments that are
not those of a number density on $[\ell,\infty)$ give a negative or zero
$\zeta$. The pivots of $J-\ell I$ are the odd $\zeta$, so a negative $\zeta$
puts a node below $\ell$, which the node check rejects. The continued $b_i$ are
$b_k\,i(i+\alpha)/(k(k+\alpha))$ with $\alpha>-1$, so they stay positive, and
only a zero $\zeta$ makes them non-finite, which the check of the continued
recurrence rejects. The continuation does not read $\nu$.

### Lognormal continuation

The lognormal continuation (Fox et al., 2023, Definition 3, eqs. 23, 26, 29 and
30) is also for a number density on $[\ell,\infty)$. Like the gamma
continuation, it uses the shifted $\zeta$ form, takes $a_k$ from the continued
$\zeta_{2k+1}$ and uses the abscissa bounds. Definition 3's
$\eta=\sqrt{m_2m_0}/m_1$ of the shifted moments satisfies
$\eta^2=1+\zeta_2/\zeta_1=1+b_1/\zeta_1^2$, so $\eta>1$ whenever $b_1>0$. The
continuation (eq. 30, with $k$ in place of $n$) is

```math
\zeta_{2i-1}=\eta^{4(i-k)}\,\zeta_{2k-1},\qquad \zeta_{2i}=\eta^{2(i-k)}\,\frac{\eta^{2i}-1}{\eta^{2k}-1}\,\zeta_{2k}\qquad(i>k).
```

For the moments of a lognormal number density, these are the coefficients of
the Stieltjes–Wigert polynomials (eq. 28), from every $k$. The continued $b_i$
are $b_k\,\eta^{6(i-k)}(\eta^{2i}-1)/(\eta^{2k}-1)$, so they stay positive, and
moments that are not those of a number density on $[\ell,\infty)$ are rejected
as for the gamma continuation. For a broad number density and a large $N_G$,
the powers of $\eta$ can overflow, which fails the check of the continued
coefficients. The continuation does not read $\nu$.

### Beta continuation

The beta continuation (Fox et al., 2023, Definition 4, eqs. 23, 26 and 31–35)
is for a number density on $[\ell,u]$, the abscissa bounds, $[0,1]$ without
explicit bounds. It uses the shifted $\zeta$ form, as the gamma continuation
does, and dividing every $\zeta$ by $u-\ell$ maps the recurrence to $(0,1)$,
where the canonical moments $p_i$ satisfy $\zeta_1=p_1$ and
$\zeta_i=p_i(1-p_{i-1})$ (eq. 31). The recurrence of $k$ nodes gives
$p_1,\ldots,p_{2k}$, and Definition 4's $\alpha$ and $\beta$ from $p_1$ and
$p_2$ (eq. 33) give the canonical moments of the beta number density
$x^\beta(1-x)^\alpha$ (eq. 32),

```math
p^J_{2i-1}=\frac{\beta+i}{2i+\alpha+\beta},\qquad p^J_{2i}=\frac{i}{2i+1+\alpha+\beta}.
```

Each continued $p_j$, $j>2k$, follows from the last known $p_l$ of the same
parity, $l=2k-1$ or $2k$ (eqs. 34 and 35, with $k$ in place of $n$):

```math
p_j=\begin{cases}\dfrac{p^J_j}{p^J_l}\,p_l, & p_l\le p^J_l\ \text{or}\ p^J_l\ge p^J_j,\\[1ex] \dfrac{p_l(1-p^J_j)+p^J_j-p^J_l}{1-p^J_l}, & \text{otherwise}.\end{cases}
```

The continued $\zeta_j=(u-\ell)\,p_j(1-p_{j-1})$ then give the coefficients
as for the gamma continuation. For the moments of a beta number density, these
are the coefficients of the Jacobi polynomials on $(0,1)$, from every $k$. With
$p_1$ and $p_2$ in $(0,1)$, $\alpha$ and $\beta$ exceed $-1$, so every $p^J$ lies
in $(0,1)$, and both cases keep every continued $p_j$ in $(0,1)$.

Moments with a known $p_i$ outside $[0,1]$ are not those of a number density on
$[\ell,u]$. A node then lies outside the bounds, or a continued coefficient is
negative or not finite, and the node check or the check of the continued
recurrence rejects the reconstruction. A known $p_i$ of exactly 0 or 1 puts the
moments on the boundary of those of a number density on $[\ell,u]$. Except for
$p_{2k}=1$, such a $p_i$ makes a known $b$ zero, and the classical quadrature is
returned. $p_{2k}=1$, as for the moments of the points 0, 1/2 and 1 on $[0,1]$
at $k=2$, makes the continued $b_{k+1}$ zero instead: the result holds the
$k+1$ points that carry the moments, and its other nodes have zero weight. For
$k=1$, $p_2=1$, which the moments of points at the two ends only give, makes
$\alpha=\beta=-1$ and $p^J_1=0/0$, which the check of the continued recurrence
rejects. The continuation does not read $\nu$.

### Absorbing lower boundary

A QMOM state of the `generalized` family can have an absorbing lower boundary,
the lower abscissa bound, at which state evolution removes the nodes after
every advection stage
([Phase-space evolution](phase_space_evolution.md#absorbing-lower-boundary)).
The `normal` continuation takes no bounds and can therefore have no such boundary. For the
`gamma`, `lognormal`, and `beta` continuations, the bounds are the interval of the
continuation, so the boundary is where the number density of the continuation
starts. Only explicit bounds make the boundary, not the default interval of a
continuation without bounds. In C++, the bounds $[0,\text{DBL\_MAX}]$ give the
default interval of the `gamma` and `lognormal` continuations exactly. A file takes
only finite bounds, so it gives a half-line by an upper bound above every node,
such as `1e300`.

The nodes that remain after a removal are no longer the quadrature continued
from the classical nodes, so the state keeps the smaller of its base node count
and the number of remaining nodes
([Phase-space evolution](phase_space_evolution.md#node-counts)). The
post-source reconstruction then places the $N_G$ nodes anew from the moments of
the remaining ones at every step. With enough nodes near the boundary, a node
reaches it in most steps, and the number density follows the exact one
closely. A classical state with its few nodes loses its particles one node at a
time, each node with a large share of them.

Removal moves whole weighted points. A step that removes no node keeps the
number density while the exact one decreases, and the next removal takes a
whole node, so the error is of the order of the weight of a node near the
boundary. That weight falls as $N_G$ grows, but at a given $N_G$ a shorter step
makes steps without a removal more frequent. In the GQMOM case of
[`absorbing_lower_boundary.cpp`](../../tests/verification/phase_space_evolution/absorbing_lower_boundary.cpp),
$N_G = 80$ removes no node in 1 of 40, 37 of 80 and 121 of 160 steps for
$\Delta t = 0.1$, $0.05$ and $0.025$, and the error is not monotonic in
$\Delta t$. In
[`gqmom_1d_droplet_evaporation_with-mc`](../../examples/gqmom_1d_droplet_evaporation_with-mc/README.md),
at steady state, $N_G = 80$ removes the injected droplets in every step, while
$N_G = 20$ removes a node in every third step only. The accuracy therefore
depends on $N_G$ and the step together.

### Generalized coordinates in CQMOM

A coordinate of a CQMOM hierarchy is `generalized` when its entry in
`HierarchyFamilies` says so, with its `GeneralizedOptions`
([CQMOM](cqmom.md#counts-of-a-coordinate)). With node count $N$, the
coordinate reads $m_0,\ldots,m_{2N}$ in every branch, its quadrature holds up
to $N_G$ nodes, and the mixed moments of its children have the parent orders
$0,\ldots,N-1$
([Children of a generalized coordinate](#children-of-a-generalized-coordinate)).
Each branch is reconstructed by
`compute_generalized_quadrature`, or by `compute_bounded_generalized_quadrature`
for the gamma, lognormal and beta continuations, with the bounds of the
coordinate or, without them, the default support of the continuation, as in
QMOM. In adaptive mode, a branch below the root passes the scale $s$ of its
coordinate ([QMOM](qmom.md#coordinate-scales)), so that the rounding of the
solve that produced its conditional moments counts as zero in the classical
selection and in the test of $\sigma_{k,k}$ against $\tau_k$. The root and
fixed mode pass $s=0$.

A branch follows the count rule of a QMOM state of the `generalized` family
([Phase-space evolution](phase_space_evolution.md#node-counts)), with the
record of the branch in place of the state:

- In fixed mode, a branch asks for node count $N$ and must return its $N_G$
  nodes. Where its moments lie on the boundary of moment space, GQMOM returns
  the classical $N$ nodes, and the branch fails as `qmom_failed`, as a fixed
  `hyperbolic` branch fails there. A fixed QMOM state of the `generalized`
  family holds the classical $N$ nodes instead.
- In adaptive mode, a branch without a record asks for node count $N$. A
  branch with a record asks for its recorded base node count $b$ and may
  return up to $N_G$ nodes, also where it held the classical $b$ nodes before,
  because the record limits the base node count and not the number of nodes.
- Where growth is allowed, which only the post-source reconstruction does, a
  branch whose reconstruction keeps base node count $b<N$ and at least its
  recorded number of nodes makes one growth trial. The trial asks for exactly
  $b+1$ base nodes and is kept only if it gets them, as
  `select_post_source_qmom` decides for a QMOM state.
- A branch whose number of nodes changes drops the records of its subtree,
  and a branch whose base node count alone changes keeps the records of its
  children ([CQMOM](cqmom.md#active-branch-counts)).

The verification cases of
[`generalized_coordinates.cpp`](../../tests/verification/cqmom/generalized_coordinates.cpp)
check, for the normal, gamma and beta continuations in fixed and in adaptive
mode, that each branch of a generalized last coordinate holds the GQMOM
quadrature of its conditional moments, against references from exact rational
arithmetic and mpmath.

### Children of a generalized coordinate

A branch of a `generalized` coordinate that holds the classical quadrature of
$k$ nodes conditions its children on those nodes by the Vandermonde system of
[CQMOM](cqmom.md#the-recursion), with the parent orders $0,\ldots,k-1$, as a
classical branch of $k$ nodes does. A branch that holds the $N_G$ nodes
$\xi_\alpha$ with weights $w_\alpha$, continued from the classical quadrature
of $k$ nodes, has more nodes than the layout has parent orders, so a
Vandermonde system at its nodes would have more unknowns than equations. Its
children are conditioned by GCQMOM
[[Fox, Posey, Houim & Laurent, 2024](https://doi.org/10.1016/j.ijmultiphaseflow.2023.104698), App. F]
through the classical quadrature on which the continued quadrature rests, with
its nodes $\hat\xi_1<\cdots<\hat\xi_k$:

1. Each classical node $\hat\xi_\beta$ carries a hat function $f_\beta$
   (eq. F.8), which is one at $\hat\xi_\beta$, zero at the other classical
   nodes and linear between two neighboring classical nodes. Beyond the outer
   classical nodes, the hat functions are constant, so $f_1=1$ below
   $\hat\xi_1$ and $f_k=1$ above $\hat\xi_k$, and for $k=1$, $f_1=1$
   everywhere. The hat functions are non-negative and sum to one, and at most
   two of them are nonzero at any abscissa.
2. One row $\Phi_\beta$ of child moments per classical node, with one column
   $q$ per trailing multi-index as in the Vandermonde system, solves the
   $k\times k$ system of eqs. F.5 and F.6,

   ```math
   \sum_{\beta=1}^{k} A_{p\beta}\,\Phi_{\beta,q} = M_{p,q},
   \qquad
   A_{p\beta} = \sum_{\alpha=1}^{N_G} w_\alpha\,\xi_\alpha^{p}\,f_\beta(\xi_\alpha),
   \qquad p = 0,\ldots,k-1,
   ```

   whose right-hand side is that of a classical branch of $k$ nodes.
3. The child of node $\xi_\alpha$ receives the moments
   $\sum_\beta f_\beta(\xi_\alpha)\,\Phi_{\beta,q}$ (eq. F.3), a combination of
   at most two rows.

QMOMKit adds no node of known value, such as the node at $\xi=0$ that the paper
adds for its application (eq. F.2). `reconstruct_child_slices` calls
`solve_gcqmom_system` with the classical abscissas that GQMOM returns with a
continued quadrature, and the solve scales the system and solves it with the
pivoted QR ([Linear algebra](linear_algebra.md#gcqmom-systems)). The children
use the child case of $k$ parent orders
([CQMOM](cqmom.md#branch-layouts)), so a `generalized` coordinate with node
count $N$ needs the parent orders $0,\ldots,N-1$, as a `classical` one does.

The solution has these properties:

- The children reproduce the moments of the branch with the parent orders below
  $k$ by construction, up to the rounding of the solve, since
  $\sum_\alpha w_\alpha\xi_\alpha^p\sum_\beta f_\beta(\xi_\alpha)\Phi_{\beta,q}=\sum_\beta A_{p\beta}\Phi_{\beta,q}=M_{p,q}$.
- The children are normalized. Column $q=0$ holds the moments
  $m_0,\ldots,m_{k-1}$ of the parent coordinate, which the continued quadrature
  reproduces, so $\Phi_{\beta,0}=1$ solves it, because the hat functions sum to
  one, and every child receives one, up to rounding.
- Each child receives a combination of at most two rows with non-negative
  coefficients that sum to one. Realizable moment vectors form a convex set, so
  the children of realizable rows are realizable.
- A successful solve gives the only rows that reproduce the moments of the
  branch with these hat functions, so the moments decide whether the rows are
  realizable. A child whose moment sequence is not
  realizable is reduced in adaptive mode and fails a fixed reconstruction, as
  the child of any other branch does.
- If the conditional moments do not depend on the parent coordinate,
  $M_{p,q}=m_p\,c_q$, then $\Phi_{\beta,q}=c_q$ solves the system, since the
  continued quadrature reproduces $m_p$, and every child receives $c_q$. The
  quadrature below every node of the branch is then the same.

The verification cases of
[`generalized_coordinates.cpp`](../../tests/verification/cqmom/generalized_coordinates.cpp)
check GCQMOM on data that
[`generalized_coordinates.py`](../../tests/verification/cqmom/generalized_coordinates.py)
builds, which also solves the GCQMOM system at 50 digits. They check that

- a child that does not depend on its generalized parent gives the product of
  the GQMOM quadrature of the parent and the quadrature of the child;
- the terminal nodes of a two-dimensional case, with GQMOM nodes below the
  first and above the last classical node, are those of the script's GCQMOM
  solution;
- the terminal nodes reproduce the moments of the layout in three dimensions,
  with the generalized coordinate in the middle of the conditioning order;
- the terminal nodes reproduce the moments of the layout for the case whose
  scaled GCQMOM matrix has the largest condition number of 200 seeded draws,
  $9.7\times10^4$;
- a generalized parent on the boundary of moment space gives the terminal
  nodes of a classical parent, bit for bit.

### Where the code lives

| Function | File | Role |
| --- | --- | --- |
| `compute_generalized_quadrature` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Internal GQMOM reconstruction at the coordinate scale $s$, with its base node count and, for a continued quadrature, the classical quadrature on which it rests. |
| `is_supported_continuation`, `normal_continuation`, `gamma_continuation`, `lognormal_continuation`, `beta_continuation` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The check of the continuation; the normal continuation of eqs. 21 and 22; the gamma continuation of eqs. 23–26; the lognormal continuation of eqs. 23, 26, 29 and 30; the beta continuation of eqs. 23, 26 and 31–35. |
| `known_zetas`, `recurrence_from_zetas` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The $\zeta$ form of the recurrence of $k$ nodes (eq. 23) and the recurrence of $N_G$ nodes from the continued $\zeta$ (eq. 26), shared by the gamma, lognormal and beta continuations. |
| `compute_bounded_generalized_quadrature`, `abscissas_inside_bounds` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The selection within abscissa bounds for the gamma, lognormal and beta continuations, with the node check of bounded classical QMOM. |
| `input_failure_through_m2n` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The input checks of $m_0,\ldots,m_{2N}$, shared with HyQMOM. |
| `default_continuation_support` | [`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp) | The default supports of the gamma, lognormal and beta continuations, for QMOM and CQMOM. |
| `compute_recursive_quadrature_from_validated_moment_data` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The reconstruction of a branch of a `generalized` CQMOM coordinate, its growth trial and the refusal of a fixed branch on the boundary. |
| `mixed_parent_order_count` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The parent orders $0,\ldots,N-1$ of the children of a `generalized` CQMOM coordinate. |
| `reconstruct_child_slices`, `solve_gcqmom_system` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | GCQMOM for the children of a branch that holds a continued GQMOM quadrature: the hat functions of eq. F.8, the scaled system of eqs. F.5 and F.6, and the interpolation of eq. F.3. |

## CHyQMOM

CHyQMOM reconstructs two or three coordinates together, each with up to three
nodes. Two coordinates
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025),
section 4] are reconstructed from ten moments: $M_{0,0}$, the moments of orders
1 to 4 of each coordinate and the cross moment $M_{1,1}$ (2018, eq. 35). The
first coordinate in conditioning order is reconstructed by the three-node
HyQMOM of its moments. At each node of the first coordinate, the second
coordinate receives a conditional mean, variance, skewness and flatness, the
child statistics, from which the same three-node rule builds its nodes
[[Patel, Desjardins & Fox, 2019](https://doi.org/10.1016/j.jcpx.2019.100006),
section 3.1]. Three coordinates are reconstructed from sixteen moments:
$M_{0,0,0}$, the moments of orders 1 to 4 of each coordinate and the cross
moment of every pair of coordinates (2019, eq. 26). At each node of the first
coordinate, the second and the third coordinate receive child statistics and
a conditional correlation, and at each node of the second coordinate, the
third coordinate receives child statistics again (2019, section 4.1 and
Appendix A; [Statistics of three coordinates](#statistics-of-three-coordinates)).
The weighted points reproduce the ten or sixteen moments unless a projection
of child statistics acts or a conditional correlation is set to $\pm1$. In this
section, the indices of a moment $M_{i,j}$ or $M_{i,j,k}$ and of a central
moment are in conditioning order, $i$ for the first coordinate, $j$ for the
second and $k$ for the third.

`chyqmom` is a value of `QmomFamily` but not a QMOM family. It declares the
coordinates of a CQMOM hierarchy that CHyQMOM reconstructs
([CHyQMOM in CQMOM](#chyqmom-in-cqmom)), and the reconstruction of a QMOM case
refuses it with `invalid_input` and the message
`The chyqmom family declares CQMOM coordinates that CHyQMOM reconstructs together and is not a QMOM family.`
Each coordinate lies on the real line, so abscissa bounds give the message
`The chyqmom family takes no abscissa bounds.`

### Three-node HyQMOM

The internal `compute_three_node_hyqmom`
([`src/internal/hyperbolic_quadrature.hpp`](../../src/internal/hyperbolic_quadrature.hpp))
reconstructs $m_0,\ldots,m_4$ of one coordinate by the HyQMOM of Fox, Laurent
& Vié (2018, section 2.4, eqs. 16–19). It is not the `hyperbolic` family with
$N=2$. Its closure of the central moment $C_5$,

```math
C_5=\frac{C_3}{C_2^2}\left(2C_2C_4-C_3^2\right)
```

(2018, eq. 17), puts the middle node at the mean, which the closure of the
`hyperbolic` family does not, and the two closures agree only for symmetric
moments ([Reconstruction](#reconstruction)). In the recurrence of
[Wheeler inversion](qmom.md#wheeler-inversion), $P_1(a_0)=0$ and
$P_2(a_0)=-b_1$, so a node at $a_0$ needs $P_3(a_0)=-b_1(a_0-a_2)=0$, and the
closure is $a_2=a_0$. `hyperbolic_recurrence` takes this closure in place of
the mean of $a_0$ and $a_1$, and the quadrature is the Gauss quadrature of
$J_3$. The input checks, the rounding test and the moments on or below the
boundary are handled as for the `hyperbolic` family with $N=2$. Adaptive mode
returns the classical selection of one or two nodes there, with `rmin` and
`eabs` applied to it only, and fixed mode requires three nodes. Moments beyond
$m_4$ are not read.

The function also returns the statistics of its quadrature, `ThreeNodeStatistics`:
the mean $\mu$, the variance $C_2$, the skewness $q=C_3/C_2^{3/2}$ and the
flatness $\eta=C_4/C_2^2$. For three nodes, they come from the recurrence,

```math
\mu=a_0,\qquad C_2=b_1,\qquad q=\frac{a_1-a_0}{\sqrt{b_1}},\qquad \eta=1+q^2+\frac{b_2}{b_1},
```

and for one or two nodes from the nodes themselves (`reduced_rule_statistics`).
The moments give three nodes where $b_2>0$, that is where $\eta>1+q^2$. Two
points have $\eta=1+q^2$ exactly, and one point has $C_2=0$, where its $q=0$ and
$\eta=1$ carry no information.

`three_node_hyqmom_from_statistics` builds the same rule from statistics
instead of moments, with weights that sum to one. It takes the Gauss quadrature
of the centred recurrence $a_0=a_2=0$, $a_1=q\sqrt{C_2}$, $b_1=C_2$ and
$b_2=C_2(\eta-q^2-1)$, and then shifts its nodes by $\mu$. With the mean on the
diagonal instead, the rounding of $a_1$ relative to the mean would cost the
weights accuracy in proportion to the ratio of the mean to the standard
deviation. A zero variance gives one node at the mean. With `on_boundary`, the
statistics lie on $\eta=1+q^2$, and the rule is the two-node quadrature of
$a_0$, $a_1$ and $b_1$. The function makes no rounding test and checks no
input. Its caller guarantees finite statistics, $C_2\ge0$, and $\eta>1+q^2$
unless `on_boundary` is set.

### Child statistics

`compute_chyqmom_child_statistics`
([`src/internal/recursive_quadrature.hpp`](../../src/internal/recursive_quadrature.hpp))
computes the statistics of the second coordinate at each node $\xi_\alpha$,
with weight $w_\alpha$, of the three-node rule of the first coordinate (Fox,
Laurent & Vié, 2018, section 4.3; Patel, Desjardins & Fox, 2019, section 3.1).
It reads $M_{0,0},\ldots,M_{0,4}$ and $M_{1,1}$. The marginal of the second
coordinate goes through `compute_three_node_hyqmom` with the options of the
case, so that its moments on or below the boundary take the classical
selection, and the statistics $\mu_2$, $C_{0,2}$, $q_2$ and $\eta_2$ of its
quadrature enter the children. When that rule fails, the result carries its
status and message and no children. With the statistics $\mu_1$, $C_{2,0}$,
$q_1$ and $\eta_1$ of the first coordinate, the covariance is
$C_{1,1}=M_{1,1}/M_{0,0}-\mu_1\mu_2$.

Three cases are degenerate (2018, section 4.3.1):

- A marginal of one node, where the second coordinate has zero variance, gives
  every child one node at $\mu_2$. $M_{1,1}$ then carries no covariance, so the
  moments are reproduced.
- A first coordinate of one node gives a single child, the marginal of the
  second coordinate, which lies on the boundary when its rule has two nodes
  (2018, eq. 43).
- A perfect correlation gives every child one node on the line of the
  conditional mean below. It is recognized when the determinant
  $D=C_{2,0}C_{0,2}-C_{1,1}^2$ lies within the rounding bound of its
  evaluation, $100\,\epsilon$ times
  $C_{0,2}(C_{2,0}+2\mu_1^2)+C_{2,0}(C_{0,2}+2\mu_2^2)+2|C_{1,1}|(|M_{1,1}/M_{0,0}|+|\mu_1\mu_2|)$,
  with the multiplier of Wheeler's rounding bound. In each product of $D$, the
  rounding of one factor, bounded by its absolute-value evaluation, is
  multiplied by the magnitude of the other.

Otherwise, the conditional mean is linear in the first coordinate (2018,
eq. 39):

```math
\mu_{2\mid\alpha}=\mu_2+\frac{C_{1,1}}{C_{2,0}}\left(\xi_\alpha-\mu_1\right).
```

The conditional variance at the standardized node
$s_\alpha=(\xi_\alpha-\mu_1)/\sqrt{C_{2,0}}$ is $C_{0,2}\,v_\alpha$ (2018,
eqs. 44 and 45; 2019, eq. 29 in two dimensions), with

```math
v_\alpha=b_0+\kappa\,b_1 s_\alpha,\qquad
b_0=1-\rho^2=\frac{D}{C_{2,0}C_{0,2}},\qquad
b_1=\rho\left(q_2-\rho\,q_1\right),
```

for the correlation $\rho=C_{1,1}/\sqrt{C_{2,0}C_{0,2}}$. Computed from the
determinant, $b_0$ cancels no digits near $|\rho|=1$. The limiter $\kappa$ is 1
unless $b_0+b_1s_\alpha<0$ at a node. It is then the largest value that keeps
every $v_\alpha$ non-negative, and $v_\alpha$ is set to exactly zero at the
node that decides it, whose child therefore holds one node. The limiter changes
none of the ten moments.

Every child has the same skewness and flatness (2019, eqs. 31 and 32 in two
dimensions),

```math
q^*=\frac{q_2-\rho^3q_1-3\rho\,\kappa\,b_1}{\sum_\alpha \bar w_\alpha v_\alpha^{3/2}},
\qquad
\eta^*=\frac{\eta_2-\rho^4\eta_1-6\rho^2\left(b_0+\kappa\,b_1q_1\right)-4\rho\,q^*\sum_\alpha \bar w_\alpha s_\alpha v_\alpha^{3/2}}{\sum_\alpha \bar w_\alpha v_\alpha^2},
```

with $\bar w_\alpha=w_\alpha/M_{0,0}$. This flatness follows from 2018, eq. 41.

Where $\eta^*<1+q^{*2}$, the children cannot hold three nodes. The projection
then moves $(q^*,\eta^*)$ along the line toward the Gaussian values $(0,3)$
onto the curve $\eta=1+q^2$ (2018, section 4.3.2). The point
$((1-t)q^*,\eta^*+t(3-\eta^*))$ lies on the curve for the root $t$ in $(0,1)$
of $q^{*2}t^2-Bt+C=0$, with $B=2q^{*2}+3-\eta^*$ and $C=q^{*2}+1-\eta^*$. It
is the only root there, since the quadratic is $C>0$ at $t=0$ and $-2$ at
$t=1$. The discriminant $B^2-4q^{*2}C$ equals $(3-\eta^*)^2+8q^{*2}$, and the
code evaluates the root as $t=2C/(B+\sqrt{(3-\eta^*)^2+8q^{*2}})$. In the first
form, the terms of order $q^{*4}$ cancel and can leave a negative value for a
large skewness, which strongly correlated coordinates produce. The
flatness is then set to $1+q^2$ exactly, so that the children lie on the curve
that `on_boundary` declares, and each child of non-zero variance holds two
nodes. The projection
changes $M_{0,3}$ and $M_{0,4}$, the third and fourth moments of the second
coordinate, and no other of the ten moments.

The result carries the flags `limited`, set where $\kappa<1$, and `projected`,
and `on_boundary`, which the projection sets, as does a single child whose
marginal rule has two nodes.

The function has two overloads. The overload for statistics takes the
three-node rule of the first coordinate with its statistics, the sum of the
rule's weights, the statistics of the second coordinate and whether they lie on
$\eta=1+q^2$, the covariance $C_{1,1}$, the determinant $D$ and whether the
caller treats the two coordinates as perfectly correlated, and computes the
children as above. The overload for moments computes these values from
$M_{0,0},\ldots,M_{0,4}$ and $M_{1,1}$, with the rounding bound of the perfect
correlation, and calls the overload for statistics with them. Two coordinates
and each pair of the first level of three coordinates go through the overload
for moments. The middle level of three coordinates calls the overload for
statistics directly.

### Statistics of three coordinates

`compute_chyqmom_pair_statistics`
([`src/internal/recursive_quadrature.hpp`](../../src/internal/recursive_quadrature.hpp))
computes the statistics that the first level of three coordinates passes to
its children (Patel, Desjardins & Fox, 2019, section 4.1). At each node
$\xi_\alpha$ of the rule of the first coordinate, the conditional means,
variances, skewness and flatness of the second and of the third coordinate
(2019, eqs. 28, 29, 31 and 32) are the child statistics of the first
coordinate paired with the second and paired with the third. The function
computes them with `compute_chyqmom_child_statistics` from
$M_{0,0,0},\ldots,M_{0,4,0}$ and $M_{1,1,0}$, and from
$M_{0,0,0},\ldots,M_{0,0,4}$ and $M_{1,0,1}$, so that each pair takes its own
degenerate cases, limiter and projection. When the rule of the marginal of the
second coordinate fails, the statistics of the third are not computed.

The conditional correlation of the second and the third coordinate is the same
at every node of the first (2019, eq. 30). Its numerator, written in the paper
with correlations of the marginals, is evaluated as the partial covariance

```math
N=C_{0,1,1}-\frac{C_{1,1,0}\,C_{1,0,1}}{C_{2,0,0}},
```

which needs no square roots, or as $N=C_{0,1,1}$ for a first coordinate of one
node. Its denominator is

```math
D_\rho=\sum_\alpha \bar w_\alpha\left(C_{0,2,0\mid\alpha}\,C_{0,0,2\mid\alpha}\right)^{1/2},
```

with the conditional variances of the second and the third coordinate at the
node $\xi_\alpha$, and the correlation is $\rho=N/D_\rho$. A denominator of
exactly zero gives $\rho=0$, as the paper sets it for conditional variances
close to zero (Appendix A.2). The degenerate cases and the limiter of the child
statistics set a zero variance exactly, so that a test for exactly zero finds
them.

For points on a plane, $|N/D_\rho|\ge1$ by the Cauchy–Schwarz inequality,
with equality where the conditional variances of the second and the third
coordinate are proportional across the nodes of the first. They are
proportional on a plane on which the third coordinate depends on the second
alone, where the quotient is $\pm1$ in exact arithmetic but its computed value
can lie a few $\epsilon$ on either side. Below one, the middle level would take
its general case with $1-\rho^2$ of the order of $\epsilon$. The function
therefore compares $|N|-D_\rho$ with the rounding bound $100\,\epsilon$ times

```math
A_N+D_\rho\left(\frac{C_{0,2,0}+2\mu_2^2}{C_{0,2,0}}+\frac{C_{0,0,2}+2\mu_3^2}{C_{0,0,2}}\right),
```

with the multiplier of Wheeler's rounding bound. $A_N$ bounds the rounding of
$N$ from absolute values, as the child statistics bound the rounding of their
determinant. Each covariance contributes its absolute-value evaluation, such as
$|M_{0,1,1}/M_{0,0,0}|+|\mu_2\mu_3|$ for $C_{0,1,1}$, and the rounding of the
last term of $N$ is that of each of its three factors times the magnitude of
the other two. The second term bounds the rounding that $D_\rho$ inherits from
the variances of the second and the third coordinate, which scale it. The bound
leaves out the rounding that the determinants of the two pairs pass to
$D_\rho$. That rounding grows without limit where the first and the second
coordinate lie close to a line, and a bound that included it would set
$\rho=\pm1$ there also for a third coordinate unrelated to the second, which
would change $M_{0,0,3}$ and $M_{0,0,4}$.

- Where $|N|$ differs from $D_\rho$ by at most the bound, $\rho=\pm1$
  exactly, and `correlation_limited` stays false. On a plane on which the third
  coordinate depends on the second alone, the line that the middle level then
  takes changes no moment beyond rounding. For points within the bound of such
  a plane without lying on it, the line changes $M_{0,0,3}$ and $M_{0,0,4}$ by
  a relative amount of the order of the square root of the bound divided by
  $D_\rho$. That is about as much as the projection of the general case of the
  middle level would change them, but without a flag.
- Where $|N|$ exceeds $D_\rho$ by more than the bound, $\rho=\pm1$ as well,
  which is the limiter of eq. 30 acting, and the result sets
  `correlation_limited`. The correlation of magnitude one then changes
  $M_{0,1,1}$, and through the middle level $M_{0,0,3}$ and $M_{0,0,4}$.

At each node of the rule of the second coordinate that belongs to the node
$\xi_\alpha$ of the first, the third coordinate receives the child statistics
of the second and the third coordinate (2019, Appendix A.3, eqs. A.24 to
A.31), the middle level. The traversal computes them with the overload of
`compute_chyqmom_child_statistics` for statistics, from the rule of the second
coordinate and its statistics at $\xi_\alpha$, the sum 1 of the rule's weights,
the statistics of the third coordinate at $\xi_\alpha$ and whether they lie on
$\eta=1+q^2$, the covariance and the determinant

```math
\rho\left(C_{0,2,0\mid\alpha}\,C_{0,0,2\mid\alpha}\right)^{1/2},\qquad
C_{0,2,0\mid\alpha}\,C_{0,0,2\mid\alpha}\,(1-\rho)(1+\rho),
```

and a perfect correlation where $|\rho|=1$, where the determinant is exactly
zero. The flatness of the middle level follows from 2018, eq. 41, as for two
coordinates. The paper's eq. A.29 carries the misprint of 2018, eq. 47, and is
not used. For a first coordinate of three nodes whose conditional variances
are positive, the scaled conditional variances, the skewness and the flatness
of the middle level are the same at every node of the first coordinate, as
Appendix A.2 states.

Two cases depart from the text of the paper:

- A conditional correlation of magnitude one gives every node of the second
  coordinate one node of the third on the line of the conditional mean, the
  perfect correlation of the child statistics, where eqs. A.28 and A.29 would
  divide by zero.
- A conditional variance of zero at a node of the first coordinate, which a
  limiter or a degenerate case of the first level sets, gives the degenerate
  cases of the child statistics at that node, with fewer nodes, rather than the
  coincident nodes of the remark in Appendix A.2.

The weighted points reproduce the sixteen moments unless a branch changes
them. A projection of the statistics of the second coordinate changes
$M_{0,3,0}$ and $M_{0,4,0}$, a projection of those of the third coordinate or
of the middle level changes $M_{0,0,3}$ and $M_{0,0,4}$, and a correlation set
to $\pm1$ beyond its rounding bound changes these and $M_{0,1,1}$. A correlation
set to $\pm1$ within the bound changes $M_{0,0,3}$ and $M_{0,0,4}$ by the amount
stated above where the points do not lie exactly on a plane. The limiters
change no moment.

### CHyQMOM in CQMOM

The coordinates of a CQMOM hierarchy are `chyqmom` when their entries in
`HierarchyFamilies` say so ([CQMOM](cqmom.md#counts-of-a-coordinate)).
`internal::chyqmom_block_error`
([`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp)) states
their rules, which the `PhaseSpaceHierarchy` constructor enforces with
`std::invalid_argument` and the configuration reports at the line of
`qmom_family`:

- each `chyqmom` coordinate has node count 2,
  `The node count of a chyqmom coordinate must be 2.`;
- a hierarchy has two or three `chyqmom` coordinates or none,
  `A CQMOM hierarchy must have two or three chyqmom coordinates or none.`;
- the `chyqmom` coordinates are the last coordinates in conditioning order,
  `The chyqmom coordinates must be the last coordinates in conditioning order.`;
- every coordinate before them is `classical`,
  `The coordinates before the chyqmom coordinates must be classical.`

With node count 2, each coordinate reads moments to order 4 and holds up to
three nodes. A branch holds one to three nodes, as its moments or statistics
allow, which fixed node counts cannot store. `internal::chyqmom_error`
therefore makes fixed mode `invalid_input` before any reconstruction, with the
message `The chyqmom family requires adaptive node counts.`, and bounds on a
`chyqmom` coordinate are `invalid_input` as well.

`chyqmom_moment_indices` lists the ten or sixteen moments of CHyQMOM: the
zeroth moment, the moments of orders 1 to 4 of each coordinate, with the
coordinates in conditioning order, and the cross moment of every pair of
coordinates, with the pairs in conditioning order, each stored in phase-space
order. `create_cqmom_moment_layout` lists the moments of the coordinates before
the `chyqmom` coordinates as in [Required moments](cqmom.md#required-moments).
At the level of the first `chyqmom` coordinate, it combines each combination
of the parent orders of the coordinates before it with each of these moments,
and the later levels add nothing. A hierarchy of `chyqmom` coordinates alone
thus requires the ten or sixteen moments. One `classical` coordinate of node
count 2 before the `chyqmom` coordinates raises the count to 22 or 34, and two
raise it to 46 or 70.
The child statistics take the place of conditional moments, so the children of
a `chyqmom` coordinate have no parent orders. The layout of a branch of the
first `chyqmom` coordinate therefore has no child cases, and its slice holds
the ten or sixteen moments in conditioning order.

The coordinates before the `chyqmom` coordinates are reconstructed as in
[CQMOM](cqmom.md#the-recursion). The conditional Vandermonde system of each
branch of the last of them gives each of its nodes the ten or sixteen moments
conditioned on the node. Each branch of the first `chyqmom` coordinate, one for
each node of the coordinates before it, thus receives the moments of CHyQMOM.
Without coordinates before the `chyqmom` coordinates, the root branch is the
only branch of the first `chyqmom` coordinate and holds the moments
themselves. The traversal reconstructs the `chyqmom` coordinates level by
level:

1. Each branch of the first coordinate reconstructs its coordinate with
   `compute_three_node_hyqmom` from its moments.
2. From the same slice, the branch computes the statistics of its
   children in place of the conditional Vandermonde system, with
   `compute_chyqmom_child_statistics` for two coordinates and with
   `compute_chyqmom_pair_statistics` for three. Each branch of the second
   coordinate receives a `BlockChild` instead of a slice: the statistics of its
   coordinate and whether they lie on $\eta=1+q^2$, and for three coordinates
   also the statistics of the next coordinate at its parent's node, whether
   they lie on $\eta=1+q^2$, and the conditional correlation.
3. Each branch of the second coordinate builds its rule with
   `three_node_hyqmom_from_statistics`. For three coordinates, it then computes
   the statistics of the third coordinate at its nodes with the overload of
   `compute_chyqmom_child_statistics` for statistics, the middle level
   ([Statistics of three coordinates](#statistics-of-three-coordinates)).
4. For three coordinates, each branch of the third coordinate builds its rule
   with `three_node_hyqmom_from_statistics` from the statistics it received.

Conditional moments carry the rounding of the solve that produced them
([CQMOM](cqmom.md#the-recursion)). Below the root, a branch of the first
`chyqmom` coordinate therefore passes the scale $s$ of its coordinate to
`compute_three_node_hyqmom` in step 1, and the scales of the second and the
third coordinate to the three-node HyQMOM of their marginals inside the
statistics of step 2 ([QMOM](qmom.md#coordinate-scales)). Each scale adds the
floor $m_0 s^{2k}$ to the rounding bound $\tau_k$ of the recurrence, as for a
`hyperbolic` coordinate. The root reconstructs data and passes $s=0$ for every
coordinate.

These levels ignore the active branch counts of a previous reconstruction.
Every branch holds as many nodes as its moments or statistics give, in every
reconstruction, and makes no growth trial. A branch of three nodes has the base
node count 2, as a `hyperbolic` branch of $N+1$ nodes has $N$, and a branch of
fewer nodes has their number. The `classical` coordinates before the `chyqmom`
coordinates keep their active branch counts and grow by at most one node per
source step, and a change in the count of one of their branches resets the
counts of the branches below it ([CQMOM](cqmom.md#active-branch-counts)).

The conditioning order decides which coordinate takes the three-node rule of
its moments and which the child statistics, in two orders for two coordinates
and in six for three. For three coordinates, every order reproduces the
sixteen moments where no projection acts and no correlation is set to $\pm1$.
For two coordinates, both orders reproduce the ten moments where neither
projects, and they close the higher moments as follows, here with indices in
phase-space order. $M_{2,1}$ and $M_{1,2}$ agree where the limiter acts in
neither order, since both orders close them as
$C_{2,1}=C_{1,1}C_{3,0}/C_{2,0}$ and $C_{1,2}=C_{1,1}C_{0,3}/C_{0,2}$ (2018,
sections 4.3.1 and 4.3.2). The moments of fourth order $M_{2,2}$, $M_{3,1}$ and
$M_{1,3}$ close differently in the two orders (2018, section 4.4).

A record carries the flags of the child statistics that its branch computed.
The record of each branch of the first coordinate, one for each node of the
coordinates before it, carries those of the statistics of the second
coordinate as `CqmomDiagnostics::chyqmom_limited` and `chyqmom_projected`. For
three coordinates, it also carries those of the statistics of the third
coordinate as `chyqmom_third_limited` and `chyqmom_third_projected`, and
`chyqmom_correlation_limited` where the conditional correlation was set to
$\pm1$ beyond its rounding bound. Each record of the second coordinate then
carries `chyqmom_limited` and `chyqmom_projected` of the statistics of the third
coordinate that its middle level computed. Like every record of a successful
branch, these records are published at the levels `basic` and `detailed` only
([CQMOM](cqmom.md#diagnostics)). Their `requested_node_count` is 3, and
`adaptive_node_count_reduced` is set where a branch holds fewer nodes. The
`chyqmom` levels solve no conditional system, so the solver fields of their
records keep their defaults.

A failure of the rule of the first coordinate, such as for $M_{0,0}<0$, is
`qmom_failed` in the first coordinate. A failure of the rule of the marginal of
the second coordinate inside the child statistics, or of the third coordinate
inside the pair statistics, is `qmom_failed` in that coordinate, with one
record at its level whose parent path is the path of the branch of the first
coordinate that computed the statistics, since the marginal is conditioned on
no node of the `chyqmom` coordinates. The path is empty when no coordinates
precede the `chyqmom` coordinates. No valid input reaches these
failures. The rule of a marginal fails only for a negative zeroth moment, for a
zeroth moment below the cutoff or for invalid options, which make the rule of
the first coordinate fail first, and non-finite moments are refused before the
traversal. The middle level has no failure of its own.

A state stores the moments of its quadrature
([Phase-space evolution](phase_space_evolution.md#states)), so a state whose
child statistics were projected stores the third and fourth moments of the
projected quadrature, and a state of three coordinates whose conditional
correlation was set to $\pm1$ beyond its rounding bound stores the
$M_{0,1,1}$, $M_{0,0,3}$ and $M_{0,0,4}$ of its quadrature. Under classical
coordinates before the `chyqmom` coordinates, a projection or a correlation set
to $\pm1$ at one parent node changes these moments combined with every parent
order. Such a state is not a fixed point of reconstruction. These moments
change the skewness of a marginal and with it $b_1$, or the conditional
correlation, so the reconstruction of the stored moments computes other child
statistics and, in general, another quadrature. A source step with zero rates
can therefore change the quadrature of such a state.

Under classical coordinates before the `chyqmom` coordinates, the moments that
a branch of the first `chyqmom` coordinate receives come from the conditional
Vandermonde system and carry the rounding of its solve, which grows with the
distance of the parent nodes from zero relative to their spread. This rounding
can exceed the bounds by which CHyQMOM recognizes a perfect correlation or a
rule of fewer nodes. The conditional moments of an exactly degenerate
distribution, such as two weighted points in the `chyqmom` coordinates that do
not depend on the coordinates before them, are then not recognized as
degenerate. The reconstruction still reproduces the stored moments to within
the rounding of the solve, but it holds extra nodes of tiny weight and can set
the flags of the limiter and of the projection. Conditional moments close to
the boundary of moment space can likewise give distant nodes of tiny weight.
The child statistics treat a determinant $D$ at or below its rounding bound
([Child statistics](#child-statistics)), a negative one included, as a perfect
correlation and set no flag. The conditional moments at a parent node follow
from the stored moments and the nodes of the parent, so whether they are
jointly realizable is a property of the data. Where they are not, $D$ can be
negative, and the child statistics take this path.

The verification cases of
[`chyqmom_child_statistics.cpp`](../../tests/verification/cqmom/chyqmom_child_statistics.cpp)
check the child statistics against the moments of correlated Gaussians and
against the formulas of the papers at 50 digits, including the limiter, the
projection and the degenerate cases. Those of
[`chyqmom_pair_statistics.cpp`](../../tests/verification/cqmom/chyqmom_pair_statistics.cpp)
check the statistics of three coordinates, the conditional correlation with its
rounding bound and the middle level likewise, against trivariate Gaussians and
the paper's formulas. Those of
[`chyqmom_coordinates.cpp`](../../tests/verification/cqmom/chyqmom_coordinates.cpp)
check the reconstruction of two and of three coordinates through
`compute_cqmom`, a prepared case and its states, in every conditioning order.
Under classical coordinates before the `chyqmom` coordinates, these cases check
joint Gaussians, whose moments the terminal quadrature must reproduce, and
clusters of weighted points at the values of one or two classical coordinates,
whose terminal nodes must equal those of the papers' form at each parent node.

### Where the code lives

| Function | File | Role |
| --- | --- | --- |
| `compute_three_node_hyqmom`, `reduced_rule_statistics` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | Internal three-node HyQMOM of $m_0,\ldots,m_4$, with the statistics of its quadrature. |
| `three_node_hyqmom_from_statistics` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The three-node rule of given statistics, two nodes on the boundary and one at zero variance. |
| `hyperbolic_recurrence`, `hyperbolic_closure` | [`src/wheeler.cpp`](../../src/wheeler.cpp) | The recurrence with the closure $a_2=a_0$, and the checks and selection shared with the `hyperbolic` family. |
| `compute_chyqmom_child_statistics` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The child statistics: the degenerate cases, the limiter, the shared skewness and flatness, and the projection, in the overload for statistics, and the rounding bound of the perfect correlation in the overload for moments. |
| `compute_chyqmom_pair_statistics` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The statistics of the first level of three coordinates: the child statistics of both pairs and the conditional correlation with its rounding bound. |
| `chyqmom_block_error`, `chyqmom_error` | [`src/internal/qmom_family.hpp`](../../src/internal/qmom_family.hpp) | The rules of the `chyqmom` coordinates, their place in conditioning order included, and of adaptive mode, for the hierarchy, the reconstruction and the configuration. |
| `chyqmom_moment_indices`, `create_cqmom_moment_layout` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The ten or sixteen moments, combined with the parent orders of the coordinates before them. |
| `mixed_parent_order_count`, `validate_coordinate_support`, `branch_base_node_count` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | No parent orders, no abscissa bounds, and the base node count 2 of three nodes. |
| `compute_recursive_quadrature_from_validated_moment_data` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The levels of the `chyqmom` coordinates, the middle level of three, the coordinate scales below the root, the statistics a branch receives (`BlockChild`), and the flags on the records of the branches that computed the statistics. |

## Adding a family

The list below is for a QMOM family. `chyqmom` is a value of `QmomFamily` for
CQMOM only ([CHyQMOM](#chyqmom)).

A family is a value of `QmomFamily` with:

1. its moment count in `internal::qmom_required_moment_count` and its maximum in
   `QmomState::maximum_node_count()`;
2. its reconstruction, dispatched in `compute_qmom_from_moments`, with the
   options and bounds it accepts and what it returns where the moments do not
   support its maximum count. The reconstruction also sets the base node count
   of every successful result, because the evolution takes the node count of a
   state's own reconstructions from it;
3. its full quadrature and its reduced quadratures, as listed in
   [Phase-space evolution](phase_space_evolution.md#node-counts).
   `full_quadrature_request` requests the full quadrature from the family's
   reconstruction with node count $N$. `reduced_quadrature_request` requests a
   reduced quadrature with base node count $k$, from the classical family for
   `classical` and `hyperbolic` and from the family itself for `generalized`.
   A reduced state grows back by at most one base node per step up to $N$, and
   where the full quadrature has more than $N$ nodes, one more accepted trial
   restores it;
4. its `qmom_family` value and message in `parse_qmom_family`, the keys of its
   settings, and its default `[initial] maximum_order`;
5. its settings, if it has any, as members of `QmomCase`, `QmomState` and
   `QmomReconstructionRequest`, as for `generalized`;
6. if CQMOM accepts it, as for `hyperbolic` and `generalized`, in
   [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp): the
   checks of its settings, if it has any, in `validated_families`, its maximum
   node count in the `PhaseSpaceHierarchy` constructor, the parent orders of its
   children in `mixed_parent_order_count`, the reconstruction of its branches in
   `compute_branch_quadrature`, or in the branch loop of
   `compute_recursive_quadrature_from_validated_moment_data` where, as for
   `generalized`, a record limits its base node count, and, if the Vandermonde
   system at its nodes does not condition its children, as it does not for a
   continued `generalized` branch, their conditioning in
   `reconstruct_child_slices`; its settings in
   `internal::same_hierarchy`; and in
   [`src/configuration.cpp`](../../src/configuration.cpp): its name in
   `parse_cqmom_families`, the keys of its settings, as
   `parse_cqmom_generalized_options` reads them, and the bounds it takes in
   `parse_cqmom_case_settings`;
7. unit tests of each of these, a verification case against an independent
   reference ([Testing](testing.md)), and public-header coverage;
8. a section here, and its row and section in the user guide's
   [QMOM families](../user/7_qmom_families.md).
