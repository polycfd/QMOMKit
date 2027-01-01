# QMOM families

QMOM, CQMOM, and the methods derived from them share one idea: a quadrature that
reproduces the moments of a number density function. The number of coordinates
selects QMOM or CQMOM ([Concepts](3_concepts.md#qmom-and-cqmom)), whereas the
*family* decides how the moments of a coordinate become quadrature nodes. The
other pages of this guide assume the default, `classical` QMOM. A specific QMOM
family can be selected on the case, for instance

```cpp
qmom_case.family = qmomkit::QmomFamily::hyperbolic;
```

or in a file with `[phase_space] qmom_family = hyperbolic`.

| Family | Use it for | Moments for node count $N$ | Nodes | Bounds | Used with |
| --- | --- | --- | --- | --- | --- |
| `classical` | the default, any coordinate | $m_0, \ldots, m_{2N-1}$ | up to $N$ | yes | QMOM, CQMOM |
| `hyperbolic` | a velocity coordinate whose moments your code transports in physical space | $m_0, \ldots, m_{2N}$ | up to $N + 1$ | no | QMOM, CQMOM |
| `generalized` | source terms that $N$ nodes evaluate poorly | $m_0, \ldots, m_{2N}$ | up to $N_G > N$ | with `gamma`, `lognormal` or `beta` | QMOM, CQMOM |
| `chyqmom` | two or three velocity components whose moments your code transports in physical space | the zeroth moment, the moments up to order 4 of each coordinate, and the cross moment of each pair, with $N = 2$ | up to 3 per coordinate | no | CQMOM, as its last two or three coordinates, with only `classical` coordinates before them |

How each family reconstructs its quadrature is described in the developer
docs' [QMOM families](../developer/qmom_families.md).

## Hyperbolic

The hyperbolic version of QMOM is HyQMOM
[[Fox & Laurent, 2022](https://www.doi.org/10.1137/21M1406143)]. It is meant for
a coordinate that is the velocity of the population elements, such as the
velocity of the droplets of a spray, when your code also transports the moments
in physical space with that velocity. With classical QMOM, the equations of that
transport are only weakly hyperbolic: their characteristic speeds, the speeds at
which changes in the moments travel, coincide in pairs (Fox & Laurent, 2022,
Theorem 4.3). HyQMOM chooses the moment that closes the transport equations so
that the equations are hyperbolic, with real characteristic speeds that are
distinct inside the realizable set. For the same node count, HyQMOM uses one
moment and one node more than classical QMOM. For $N = 2$, HyQMOM closes the
transport equations differently from the earlier HyQMOM
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025)], which
places the middle node at the mean. The two closures give different
characteristic speeds inside the realizable set (Fox & Laurent, 2022,
Section 1).

Inside the realizable set, HyQMOM returns $N + 1$ nodes with base node count
$N$. On the boundary of the realizable set or outside it, an adaptive
reconstruction returns the classical quadrature of $m_0, \ldots, m_{2N-1}$, and
a fixed reconstruction fails.

### Characteristic speeds

Your code needs the characteristic speeds to transport the moments, for example
for the fluxes and the time step of a finite-volume scheme. A state of the
hyperbolic family gives the speeds, a weight for each speed, and the moment
$m_{2N+1}$ that closes the flux of $m_{2N}$:

```cpp
const qmomkit::HyqmomCharacteristicSpeeds result = qmomkit::compute_hyqmom_characteristic_speeds(state);
if (result.ok())
{
    // The speeds are in ascending order: front(), the first element, is the
    // most negative speed, and back(), the last element, the most positive.
    // weights[i] is the weight of speeds[i].
    const double leftmost = result.speeds.front();
    const double rightmost = result.speeds.back();
    const double closure = result.closure_moment;
}
```

The speeds, their weights and `closure_moment` are those of the quadrature
reconstructed from the state's moments: $2N + 1$ speeds for $N + 1$ nodes, and
$2k + 1$ for a classical quadrature of $k \le N$ nodes. With their weights, the
speeds have the moments $m_0, \ldots, m_{2N+1}$ of that quadrature. For moments
your code changed, create a new state with `state_candidate(...)`
([Coupling QMOMKit](6_coupling_qmomkit.md#moments-changed-by-your-code)). The
Reference lists the [statuses](8_reference.md#statuses) and
[messages](8_reference.md#troubleshooting).

The HLL scheme of Fox & Laurent (2022, Section 6) takes the leftmost and
rightmost speeds and, in the flux $(m_1, \ldots, m_{2N+1})$ of each cell,
`closure_moment` as $m_{2N+1}$. A kinetic flux
[[Patel, Desjardins & Fox, 2019](https://doi.org/10.1016/j.jcpx.2019.100006),
eqs. 13 and 14] splits the flux of $m_k$ over all speeds $\lambda_i$ with their
weights $w_i$, in place of the nodes that
[Coupling QMOMKit](6_coupling_qmomkit.md#fluxes-for-transport) uses:

```math
F^{+}_{k} = \sum_{i} w_i \max(\lambda_i, 0)^{k+1},
\qquad
F^{-}_{k} = \sum_{i} w_i \min(\lambda_i, 0)^{k+1}.
```

Inside the realizable set, the weights are positive. For a classical
quadrature, the two copies of each abscissa share its weight and the mean of
the abscissas has weight zero, so the flux is that of the nodes.

The [`hyqmom_characteristic_speeds`](../../examples/hyqmom_characteristic_speeds/README.md)
example computes the speeds of Fig. 1 of Fox & Laurent (2022) and their
weights, and
[`hyqmom_1d_drag_bgk-collisions`](../../examples/hyqmom_1d_drag_bgk-collisions/README.md)
evolves a velocity distribution with the hyperbolic family.

### Hyperbolic coordinates in CQMOM

In a CQMOM hierarchy, each coordinate has its own family:

```cpp
qmomkit::HierarchyFamilies families;
families.coordinates = {{qmomkit::QmomFamily::hyperbolic}, {qmomkit::QmomFamily::classical}};
const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families);
```

or in a file with `[phase_space] qmom_family = hyperbolic, classical`, one
entry per coordinate in phase-space order.

A hyperbolic coordinate with node count $N$ reads its moments up to order $2N$,
so a full tensor needs the extent $2N + 1$ on its axis. It holds up to $N + 1$
nodes in each branch, the count `hierarchy.maximum_node_counts()` gives for
sizing storage, and it takes no bounds. As in QMOM, a branch takes the HyQMOM
quadrature inside the realizable set. On or outside its boundary, an adaptive
branch takes a classical quadrature, and a fixed reconstruction fails with
`qmom_failed`. An adaptive branch gains at most one node per step, through the
classical node counts up to $N$ and then to the $N + 1$ nodes of HyQMOM. If
your code needs the full $N + 1$ nodes, for example for its own transport,
check that every entry of `active_branch_counts()` whose
`phase_space_dimension` is the coordinate has an `active_node_count` equal to
its `configured_node_count`, the maximum node count. A fixed state holds them
in every branch.

Below a hyperbolic parent, the conditional moments at its nodes are exact when
they are polynomials of degree at most $N$ in the parent coordinate, and can
otherwise be non-realizable at a node. Adaptive mode then reduces that branch,
and the state keeps the moments of the reduced quadrature. Fixed mode fails,
even when the weight of the node is negligible
([developer docs](../developer/qmom_families.md#hyperbolic-coordinates-in-cqmom)).
The
[`cqmom_2d_hyperbolic_drag_dispersion_with-mc`](../../examples/cqmom_2d_hyperbolic_drag_dispersion_with-mc/README.md)
example runs one case in both conditioning orders.

## Generalized

The generalized version of QMOM is GQMOM
[[Fox, Laurent & Passalacqua, 2023](https://doi.org/10.1016/j.jaerosci.2022.106096)].
From the same moments $m_0, \ldots, m_{2N}$, GQMOM reconstructs many more
nodes, $N_G$, which still reproduce these moments and represent a continuous
number density rather than $N$ points. More nodes can improve the evaluation
of source terms without more moments, but $N$ still controls the accuracy of
the moment method.

$N_G$ has no default and must exceed $N$:

```cpp
qmom_case.family = qmomkit::QmomFamily::generalized;
qmom_case.generalized_options.node_count = 20;
```

or in a file with `[phase_space] qmom_family = generalized` and
`generalized_node_counts`.

The continuation decides which number density the $N_G$ nodes represent.
`normal`, the default, is for a number density on the real line and takes no
bounds. Its parameter $\nu$, `generalized_options.nu` or `generalized_nu`, 1
by default, controls the tails: $\nu = 1$ gives Gaussian tails, $\nu = 2$
exponential tails, $\nu = 0$ a number density on a bounded interval (Fox et
al., 2023, Fig. 1), and a negative $\nu$ can give several modes. `gamma` and
`lognormal` are for a number density on $[0, \infty)$, such as that of sizes
or volumes, and `beta` for one on $[0, 1]$, such as that of fractions. None of
them has a parameter:

```cpp
qmom_case.generalized_options.continuation = qmomkit::GeneralizedContinuation::gamma;
```

or `generalized_continuation = gamma` in a file, and `lognormal` and `beta`
likewise. With abscissa bounds $[\ell, u]$, the number density of `gamma` and
`lognormal` starts at $\ell$ instead of 0, that of `beta` lies in $[\ell, u]$
instead of $[0, 1]$, and the nodes must lie within the bounds.

An adaptive reconstruction first finds a classical quadrature of $k \le N$
nodes, with the `rmin` and `eabs` tests. Where $m_0, \ldots, m_{2k}$ lie inside
the realizable set, GQMOM continues it to $N_G$ nodes, which reproduce these
moments and have base node count $k$. `rmin` and `eabs` do not apply to the
$N_G$ nodes. Where these moments lie on or below the boundary, the result is
the classical quadrature itself. A fixed reconstruction takes $k = N$, so it
returns $N_G$ nodes or, on the boundary, the classical $N$ nodes, and fails
otherwise. With `gamma`, `lognormal` or `beta`, as with bounds in classical
QMOM, nodes outside the bounds, or without them outside the interval of the
continuation, make a fixed reconstruction fail and an adaptive one take a
smaller $k$.

The [`gqmom_1d_absolute_value_loss`](../../examples/gqmom_1d_absolute_value_loss/README.md)
example evolves a number density under a loss at a rate proportional to
$|\xi|$ with GQMOM and with classical QMOM, and compares both with the exact
solution. The
[`gqmom_1d_droplet_breakup_with-mc`](../../examples/gqmom_1d_droplet_breakup_with-mc/README.md)
example compares both for droplets that break up above a critical volume, with
the `gamma` continuation, against a Monte Carlo reference. The
[`gqmom_1d_catalyst_deactivation_with-mc`](../../examples/gqmom_1d_catalyst_deactivation_with-mc/README.md)
example does the same for catalyst particles removed above a critical coked
fraction, with the `beta` continuation.

### Generalized coordinates in CQMOM

In CQMOM, the settings of a `generalized` coordinate are those of
`generalized_options` in QMOM:

```cpp
qmomkit::HierarchyFamilies families;
families.coordinates = {{qmomkit::QmomFamily::classical}, {qmomkit::QmomFamily::generalized}};
families.coordinates[1].generalized_options.node_count = 20;
families.coordinates[1].generalized_options.continuation = qmomkit::GeneralizedContinuation::beta;
const qmomkit::PhaseSpaceHierarchy hierarchy({3, 2}, {0, 1}, families);
```

In a file, the keys of the generalized family hold one entry per coordinate,
with `none` for a coordinate that does not read them:

```ini
[phase_space]
node_counts = 3, 2
qmom_family = classical, generalized
generalized_node_counts = none, 20
generalized_continuation = none, beta
```

A generalized coordinate with node count $N$ reads its moments up to order
$2N$, so a full tensor needs the extent $2N + 1$ on its axis, and it holds up
to $N_G$ nodes in each branch. Each branch reconstructs its quadrature from its
moments as GQMOM does in QMOM, with the continuation and bounds of the
coordinate. The one difference concerns a fixed node count,
`qmom_options.adaptive = false` or `[qmom] adaptive = false`. Where the moments
of a branch lie on the boundary of the realizable set, the reconstruction fails
with `qmom_failed` instead of returning the classical $N$ nodes, so use
adaptive node counts where the moments can reach the boundary. Each entry of
`active_branch_counts()` gives the base node count of the quadrature of its
branch in `base_node_count`, which is below $N$ where adaptive reconstruction
has reduced the branch.

A `generalized` coordinate can take any place in the conditioning order. The
children of a branch with $N_G$ nodes are conditioned by GCQMOM
[[Fox, Posey, Houim & Laurent, 2024](https://doi.org/10.1016/j.ijmultiphaseflow.2023.104698)],
which interpolates their moments linearly between the classical nodes on which
the GQMOM quadrature rests. The children therefore need the orders of the
coordinate only up to $N - 1$, as those of a `classical` coordinate do.

The
[`cqmom_2d_generalized_catalyst_deactivation_with-mc`](../../examples/cqmom_2d_generalized_catalyst_deactivation_with-mc/README.md)
example adds the particle diameter to the catalyst example above. It runs the
coked fraction as a `generalized` coordinate with the `beta` continuation, last
and first in the conditioning order, and as a `classical` coordinate, beside a
Monte Carlo reference. The
[`cqmom_3d_catalyst_deactivation_drag_with-mc`](../../examples/cqmom_3d_catalyst_deactivation_drag_with-mc/README.md)
example adds the particle velocity to that example as a `hyperbolic`
coordinate, so that one hierarchy uses all three families.

## CHyQMOM

The conditional hyperbolic version of QMOM is CHyQMOM
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025);
[Patel, Desjardins & Fox, 2019](https://doi.org/10.1016/j.jcpx.2019.100006)].
It reconstructs two or three coordinates of a CQMOM hierarchy together,
typically velocity components whose moments your code transports in physical
space. For two coordinates, it reads ten moments: $M_{0,0}$, the moments up to
order 4 of each coordinate, and $M_{1,1}$. For three, it reads sixteen, with
the cross moment of each pair. Each coordinate has node count 2 and holds up to
three nodes in each branch, so the quadrature holds up to 9 or 27 nodes. Each
of these coordinates takes the family:

```cpp
qmomkit::HierarchyFamilies families;
families.coordinates = {{qmomkit::QmomFamily::chyqmom}, {qmomkit::QmomFamily::chyqmom}};
const qmomkit::PhaseSpaceHierarchy hierarchy({2, 2}, {0, 1}, families);
```

or in a file with `node_counts = 2, 2` and `qmom_family = chyqmom, chyqmom`,
or with three entries each for three coordinates. The `chyqmom` coordinates
must be the last coordinates in the conditioning order, and the coordinates
before them, such as a particle size, must be `classical`. CHyQMOM then
reconstructs the `chyqmom` coordinates at each node of the `classical`
coordinates from their moments conditioned on that node, so each such node
carries up to 9 or 27 nodes. CHyQMOM requires adaptive node counts and takes no
bounds.

The first `chyqmom` coordinate in the conditioning order takes the three-node
HyQMOM of its moments. At each of its nodes, the second coordinate takes a rule
of up to three nodes, built from its conditional mean, variance, skewness and
flatness. For three coordinates, the third coordinate likewise takes a rule at
each node of the second, built from its conditional statistics and its
conditional correlation with the second. Where the skewness and flatness do not
allow three nodes, CHyQMOM moves them to values that allow two. This projection
changes the third and fourth moments of the coordinate it acts on, and a state
stores the changed moments. Where the conditional correlation would exceed
$\pm1$, it is set to $\pm1$, which changes the cross moment of the second and
the third coordinate and the third and fourth moments of the third. At
`[cqmom] diagnostic_level = basic` or `detailed`, the record of the first
`chyqmom` coordinate in `CqmomResult::diagnostics`, one for each node of the
`classical` coordinates before it, reports the projection of the second
coordinate in `chyqmom_projected`, and for three coordinates that of the third
in `chyqmom_third_projected` and the correlation set to $\pm1$ in
`chyqmom_correlation_limited`. The records of the second coordinate report the
projection of the third at their nodes in `chyqmom_projected`. Where no
conditioning order changes moments in these ways, the orders reproduce the same
moments but give different moments of fourth order, such as $M_{2,2}$ for two
coordinates.

Unlike a branch of the other families, a branch of CHyQMOM holds as many nodes
as its moments allow in every step, so it can grow from one node to three in
one step.

The
[`chyqmom_2d_quadratic_drag_with-mc`](../../examples/chyqmom_2d_quadratic_drag_with-mc/README.md)
example evolves sand grains under quadratic drag, gravity and turbulent
dispersion in both conditioning orders, beside a Monte Carlo reference. The
[`chyqmom_3d_polydisperse_sand_drag_with-mc`](../../examples/chyqmom_3d_polydisperse_sand_drag_with-mc/README.md)
example evolves sand grains of different sizes, with the grain diameter as a
`classical` coordinate before the two `chyqmom` coordinates.
