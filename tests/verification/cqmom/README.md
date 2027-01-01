# CQMOM verification

## Purpose

These cases verify that CQMOM recovers a quadrature known in advance:
positions, weights, conditioning paths and branch node counts, stored in
phase-space order for any conditioning order, in fixed and adaptive mode, with
rebuilt moments equal to the given ones. Further cases cover moment
reconstruction, abscissa bounds and branch growth. See
[CQMOM](../../../docs/developer/cqmom.md) for the recursion and
[QMOM](../../../docs/developer/qmom.md) for the inversion on each branch.

Every reference is a set of weighted points whose raw moments
$M_k = \sum_q W_q \prod_d \xi_{q,d}^{k_d}$ are summed by the test or written
into the `.qmom` fixture, never computed by QMOMKit; the expected result is the
set of points itself. The exceptions are named below:
`recursive_1d_reduces_to_wheeler`, compared with `compute_quadrature`; the
velocity-collapse case, which starts from non-realizable moments; the
power-of-two case, which compares the reconstruction with itself under exact
scaling; `failure_paths`, which expects exceptions; the cases of
`hyperbolic_coordinates.cpp` and `generalized_coordinates.cpp`, whose HyQMOM
and GQMOM rules are not the points and are computed by the scripts
`hyperbolic_coordinates.py` and `generalized_coordinates.py` beside the
tests; and the cases of `chyqmom_child_statistics.cpp`,
`chyqmom_pair_statistics.cpp` and `chyqmom_coordinates.cpp`, whose references
come from `chyqmom_child_statistics.py`, `chyqmom_pair_statistics.py` and
`chyqmom_coordinates.py`. `recursive_quadrature.cpp` and `recursive_cqmom.cpp`
call the internal recursion, and `chyqmom_child_statistics.cpp` and
`chyqmom_pair_statistics.cpp` call the internal CHyQMOM functions; all other
cases use the public API.
Failures of `compute_cqmom(...)` are covered in
[`cqmom_compute_failures.cpp`](../../component_regression/cqmom_compute_failures.cpp).

## Cases

### Two dimensions

`verification_cqmom_{independent_product,deterministic_affine,branch_dependent}`
(`cqmom_2d_analytical.cpp`): node counts {2, 2}, conditioning order {0, 1}.

| Case | Rule | Adaptive | Branch counts |
| --- | --- | --- | --- |
| `independent_product` | $\xi_0 \in \{1, 3\}$, weights {0.4, 0.6}; independently $\xi_1 \in \{-1, 2\}$, weights {0.25, 0.75} | no | {2, 2} |
| `deterministic_affine` | same $\xi_0$; $\xi_1 = 2\xi_0 + 1$ | yes | {1, 1} |
| `branch_dependent` | $\xi_0 \in \{1, 3\}$, weights {0.35, 0.65}; $\xi_1 = -0.5$ on $\xi_0 = 1$, and $\{1, 4\}$ with weights {0.3, 0.7} on $\xi_0 = 3$ | yes | {1, 2} |

Checked: parent and conditional positions and weights, terminal paths, positive
weights summing to $M_{0,0} = 1$, node counts in the diagnostics, and the
rebuilt required moments.

### Three to six dimensions

`verification_cqmom_{affine_chain_5d,independent_product_[3-6]d,mixed_affine_independent_4d}`
(`cqmom_high_dimensional_analytical.cpp`): two nodes per coordinate. The
configured moments are first checked against the reference rule.

- `independent_product_3d` to `_6d`, fixed: products of two-point rules, with
  conditioning orders {1, 0, 2}, {2, 0, 3, 1}, {4, 1, 3, 0, 2} and
  {5, 2, 0, 4, 1, 3}. Every branch must recover the same rule for its
  coordinate.
- `affine_chain_5d`, adaptive: $\xi_0 \in \{-0.5, 1.5\}$, each later coordinate
  affine in the one before, so every branch below the root reduces to one node.
- `mixed_affine_independent_4d`, adaptive, order {0, 2, 1, 3}: independent
  two-point $\xi_0$ and $\xi_2$, with $\xi_1 = 2\xi_0 + 1$ and
  $\xi_3 = -\xi_1 + 0.5\xi_2$; only the affine levels reduce.

Checked: terminal positions, global and local weights, branch counts, the affine
relations, positive weights summing to the reference number density, and the
full rebuilt tensor.

### Coordinate units

`verification_cqmom_{unit_invariance,disparate_units}` (`unit_invariance.cpp`)
use a ragged adaptive five-point rule in three dimensions with order {2, 0, 1},
with coordinate $d$ in units scaled by $s_d$: $s = (1, 1, 1)$ and
$(10^6, 10^{-6}, 10^3)$ from the two `unit_invariance_*_3d.qmom` fixtures, and
$(10^8, 10^{-8}, 10^4)$ summed in the test, with required moments from about
$10^{-24}$ to $10^{28}$. Checked: paths, positions divided by $s$, weights, the
required moments $M_k$ divided by $\prod_d s_d^{k_d}$, and branch counts for the
fixtures. The adaptive rounding bound scales with the coordinate
([QMOM](../../../docs/developer/qmom.md#rounding-bound-on-the-recurrence)), so
units must not change the result.

`verification_cqmom_power_of_two_scaling_results_scale_exactly`
(`power_of_two_scaling.cpp`) scales coordinate $d$ by $2^{p_d}$ and the number
density by $2^q$. These scalings change every moment exactly, so on seeded
random rules in two and three dimensions with random conditioning orders, in
fixed and adaptive mode and with every Vandermonde solver, the status, the
terminal node count, the abscissas and the weights must scale bit for bit,
failed reconstructions included.
`verification_cqmom_power_of_two_scaling_generalized_results_scale_exactly`
checks the same for a generalized parent with the normal continuation, whose
children GCQMOM conditions, and a generalized last coordinate with the gamma
continuation on its default support.

### Public workflows

`verification_cqmom_public_workflows` (`cqmom_public_workflows.cpp`) loads
`independent_product.qmom` as the default `CqmomPreparedCase` and as the open
`CqmomCase`. Both results are compared with the reference rule, since agreement
alone would pass if both were wrong, and with each other. The `CqmomCase` must
hold exactly the ten required moments in their documented order.

### Moment reconstruction

`verification_cqmom_moment_reconstruction_*` (`moment_reconstruction.cpp`):
`qmom_all_orders` for a three-point rule, which also requires an unsuccessful
1D quadrature to throw. The other cases rebuild moments from the quadrature of
`independent_product.qmom` and compare them with that rule's moments:
`cqmom_selected`, where the request {2,0}, {0,0}, {1,1}, {0,2}, {2,0}, {3,1}
keeps its order and duplicate; `cqmom_required_layout`, aligned with
`layout.required_indices`; and `failure_paths`, where a wrong-rank request and
a mismatched hierarchy each throw.

### Recursive inversion

`verification_recursive_quadrature_manufactured_*` (`recursive_quadrature.cpp`)
covers adaptive branches with fewer points than requested, in two and three
dimensions and both 2D orders, mostly through the rebuilt tensor. In one
dimension, `recursive_1d_reduces_to_wheeler`, the result must equal the Wheeler
result of `compute_quadrature`.
`recursive_adaptive_reduction_to_an_intermediate_count` requests three nodes
in each coordinate from five points, three of them at $\xi_0 = -1$ and two at
$\xi_0 = 2$. The root and the branch at $\xi_0 = 2$ must each return two nodes
and report the reduction, and the positions and weights must be those of the
points.
`recursive_adaptive_velocity_collapse_reduces_for_both_conditioning_orders`
uses non-realizable moments {1, 0, -1, 0} for $\xi_1$ instead of a rule and
checks only its reduction to one node in either conditioning order.

`verification_cqmom_recursive_*` (`recursive_cqmom.cpp`) compares positions and
weights in six fixed cases, `1d` to `4d_adversarial_non_identity` (clustered
positions, a weight of 0.09, a check of path-to-storage mapping), and in the
eight-point ragged `4d_adversarial_adaptive_non_identity`. The fixed cases also
require one diagnostic record per branch, the root's first.
`dimension_sweep_D2` to `D6` compare moments only.

### Hyperbolic coordinates

`verification_cqmom_hyperbolic_coordinates_*` (`hyperbolic_coordinates.cpp`):
hierarchies in two dimensions with `hyperbolic` coordinates
([QMOM families](../../../docs/developer/qmom_families.md)). The script
`hyperbolic_coordinates.py` builds points whose raw moments are exactly
doubles and computes each HyQMOM rule from the recurrence and closure in exact
rational arithmetic and the eigenvalues of $J_{n+1}$ with mpmath at 60 digits.

- `hyperbolic_parent_with_a_polynomial_conditional_mean`: a hyperbolic parent
  with $n = 2$ and a one-node child equal to a quadratic $f$ of the parent at
  each of five points. The terminal nodes must be $(x_a, f(x_a))$ with the
  HyQMOM nodes $x_a$ and weights of the parent marginal.
- `hyperbolic_parent_with_polynomial_conditional_moments`: a hyperbolic parent
  with $n = 3$ and a two-node child at $f(x) \pm 1/2$ with $f$ linear. The
  terminal nodes must be $(x_a, f(x_a) \pm 1/2)$ with half the parent weights.
- `hyperbolic_last_coordinate`: a classical parent at exactly two points and a
  hyperbolic child with $n = 2$. Each branch must return the HyQMOM rule of its
  conditional moments.
- `joint_moments_are_reproduced`: two hyperbolic coordinates with $n = 2$ and
  conditioning order {1, 0}. The terminal quadrature must reproduce every
  required moment of twelve correlated points.
- `boundary_branch_adaptive_returns_the_classical_rule` and
  `boundary_branch_fixed_fails`: as `hyperbolic_last_coordinate`, with two
  points in the second branch. Adaptive mode must return those two points, and
  fixed mode must fail as `qmom_failed` in the child coordinate.
- `hyperbolic_parent_on_the_boundary_conditions_on_its_classical_nodes`: a
  hyperbolic parent with $n = 2$ at exactly two points and a classical child
  with two points at each. Adaptive mode must return the two parent points as
  the classical rule of two nodes, and the children, conditioned on those
  nodes, must return their points.

For the two cases whose conditional moments are polynomials of the hyperbolic
parent coordinate, the script also checks at 60 digits that the conditional
moments solved at the HyQMOM nodes are the polynomials the points were built
from, so the reference does not rely on QMOMKit's solve. Every case
with nodes runs in fixed and in adaptive mode, except the cases on the
boundary.

### Generalized coordinates

`verification_cqmom_generalized_coordinates_*` (`generalized_coordinates.cpp`).
The cases of a generalized last coordinate have a classical parent with $n = 2$
at exactly two points, so that its nodes are those points, and a `generalized`
child with $n = 2$ and $N_G = 6$ at four points in each branch
([QMOM families](../../../docs/developer/qmom_families.md)).
Each branch must return the GQMOM rule of the moments of its points, with its
weights scaled by the weight of its parent node, in fixed and in adaptive mode.
The script `generalized_coordinates.py` builds points whose raw moments are
exactly doubles and computes each GQMOM rule with the reference functions of
[`generalized_quadrature_exact.py`](../qmom/generalized_quadrature_exact.py):
the recurrence and the continuation in exact rational arithmetic and the Gauss
quadrature with mpmath at 50 digits. It also checks that every decision
QMOMKit takes on the conditional moments has a wide margin.

- `generalized_last_coordinate_normal`: the normal continuation with
  $\nu = 1$.
- `generalized_last_coordinate_gamma_on_its_default_support`: the gamma
  continuation without abscissa bounds, on $[0, \text{the largest double}]$.
- `generalized_last_coordinate_beta_on_given_bounds`: the beta continuation on
  the abscissa bounds $[-1, 4]$.

The cases of a generalized parent check that GCQMOM (Fox, Posey, Houim &
Laurent, 2024, App. F) conditions its children on the nodes of its GQMOM rule.
The script also solves the GCQMOM system at 50 digits and checks that every
child has a wide margin to the boundary of moment space.

- `generalized_parent_with_an_independent_child_gives_the_product_rule`: a
  generalized parent with $n = 3$, $N_G = 9$ and the normal continuation at five
  points, with the same two child points at every point. The terminal nodes
  must be the product of the GQMOM rule of the parent and the two points, with
  the tolerance $10^{-12}$.
- `generalized_parent_gives_the_gcqmom_quadrature_in_two_dimensions`: a
  generalized parent with $n = 2$, $N_G = 6$ and the gamma continuation at six
  positive points, each with two child points, with GQMOM nodes below its
  first and above its last classical node. The terminal nodes must be the GQMOM
  nodes, each with the classical rule of the child moments that the script's
  GCQMOM solve gives it, and must reproduce every moment of the layout,
  relative to the corresponding absolute moment, with the tolerance $10^{-12}$.
- `generalized_middle_coordinate_reproduces_the_joint_moments_in_three_dimensions`:
  a classical, a generalized and a classical coordinate, with the generalized
  one in the middle of the conditioning order. The terminal nodes must
  reproduce every moment of the layout with the tolerance $10^{-11}$.
- `generalized_parent_at_its_condition_number_extreme_reproduces_the_joint_moments`:
  a generalized parent with $n = 5$, $N_G = 20$ and the gamma continuation, a
  mixture of three gamma laws with one child point each. Of 200 seeded draws of
  such mixtures, the script keeps the one whose scaled GCQMOM matrix has the
  largest condition number, $9.7\times10^4$. In fixed mode, the terminal nodes
  must reproduce every moment of the layout with the tolerance $10^{-10}$.
- `generalized_parent_on_the_boundary_equals_a_classical_parent`: a generalized
  parent at exactly two points, in adaptive mode, holds its classical rule and
  must give the terminal nodes of a classical parent, bit for bit.

### CHyQMOM child statistics

`verification_cqmom_chyqmom_child_statistics_*`
(`chyqmom_child_statistics.cpp`): the conditional statistics of the second
coordinate $v$ at each node of the three-node rule of the first coordinate $u$
of a 2D CHyQMOM block (Fox, Laurent & Vié 2018, section 4.3; Patel, Desjardins
& Fox 2019, section 3.1). Each case composes the block's weighted points from
`compute_three_node_hyqmom` of the $u$ moments, the child statistics and
`three_node_hyqmom_from_statistics` of each child. The script
`chyqmom_child_statistics.py` computes every input moment in exact rational
arithmetic and rounds it to double once.

- `correlated_gaussians_are_exact`: four correlated Gaussians. The children
  must have the linear conditional mean, the conditional variance
  $\sigma_v^2 (1 - \varrho^2)$, skewness 0 and flatness 3, and the composed
  points must reproduce every central moment of degree at most 5, from
  Isserlis' theorem.
- `children_match_the_papers_form`: four sets of weighted points that take
  neither the limiter nor the projection, the limiter only, the projection only
  and both. The children and flags must equal the papers' form, which the
  script evaluates at 50 digits.
- `seeded_inputs_reproduce_the_ten_moments`: 200 seeded mixtures of two
  Gaussians. The composed points must reproduce the ten moments of the minimal
  set, all but $M_{0,3}$ and $M_{0,4}$ where the projection acts. At least half
  of the inputs must take neither branch, and each branch must be taken by at
  least one input. On at least one input the implemented flatness must differ
  by more than 0.1 from 2018 eq. 47 as printed.
- `degenerate_inputs_take_their_branch`: a constant $u$, a constant $v$, two
  values of $u$, crossing jets and points on a line, at offsets from 0 to 1000
  standard deviations, in units from $10^{-6}$ to $10^{6}$ and with $M_{0,0}$
  from $10^{-20}$ to $10^{20}$, must give the degenerate children, and a
  near-perfect correlation, $1 - \varrho^2 = 10^{-8}$, and
  $1 - \varrho^2 = 10^{-4}$ with $u$ and $v$ moved by 1000, the general case.
  The script asserts that the rounding of the covariance determinant stays
  within the bound that decides a perfect correlation, with the largest ratio
  0.009.
- `order_inside_the_block_keeps_the_ten_moments`: the seeded inputs with $u$
  and $v$ exchanged. Both orders must reproduce the ten moments where neither
  projects, and their cross moments must differ.

### CHyQMOM pair statistics

`verification_cqmom_chyqmom_pair_statistics_*`
(`chyqmom_pair_statistics.cpp`): the statistics that the first level of a 3D
CHyQMOM block passes to its children, those of $v$ and of $w$ at each node of
$u$ and their conditional correlation, and the middle level, which applies the
2D child statistics to $v$ and $w$ at each node of $u$ (Patel, Desjardins &
Fox 2019, section 4.1 and Appendix A). Each case composes the block's weighted
points from `compute_three_node_hyqmom` of the $u$ moments,
`compute_chyqmom_pair_statistics`, `three_node_hyqmom_from_statistics` for the
rules of $v$, the overload of `compute_chyqmom_child_statistics` for
statistics, and `three_node_hyqmom_from_statistics` for the rules of $w$. The
middle level takes the covariance
$\varrho (C_{2,0\mid\alpha} C_{0,2\mid\alpha})^{1/2}$ and the determinant
$C_{2,0\mid\alpha} C_{0,2\mid\alpha} (1 - \varrho)(1 + \varrho)$ for the
conditional correlation $\varrho$, and treats $v$ and $w$ as perfectly
correlated where $\lvert\varrho\rvert = 1$. The script
`chyqmom_pair_statistics.py` computes every input moment in exact rational
arithmetic and rounds it to double once.

- `trivariate_gaussians_are_exact`: four trivariate Gaussians. The
  statistics of $v$ and $w$ at the nodes of $u$ must have the linear
  conditional means, the variances $\sigma^2 (1 - \varrho^2)$, skewness 0 and
  flatness 3, the conditional correlation must be the partial correlation of
  $v$ and $w$, and the composed points must reproduce every central moment of
  total degree at most 5, from Isserlis' theorem.
- `points_match_the_papers_form`: seven sets of weighted points that take no
  branch, the limiter of $v$, the limiter of $w$, the limiter of the middle
  level, the projection of $v$, the projection of the middle level and a
  conditional correlation beyond one. The flags, the correlation and the
  composed points must equal the paper's form, which the script evaluates at
  50 digits with the corrected flatness of A.29. The script departs from the
  paper as the implementation does: a correlation of magnitude one gives the
  middle level the children on the line of its conditional mean, where A.28
  and A.29 would divide by zero, and a zero conditional variance at a node of
  $u$ gives the degenerate cases of 2D CHyQMOM instead of three coincident
  nodes. It asserts that every decision of these inputs lies at least
  $10^{-3}$ from its threshold.
- `seeded_inputs_reproduce_the_sixteen_moments`: 200 seeded mixtures of two
  trivariate Gaussians. The composed points must reproduce the sixteen moments
  of eq. 26, except $M_{0,3,0}$ and $M_{0,4,0}$ where $v$ projects,
  $M_{0,0,3}$ and $M_{0,0,4}$ where $w$ or the middle level projects, and
  $M_{0,1,1}$, $M_{0,0,3}$ and $M_{0,0,4}$ where the correlation is set to
  $\pm 1$. At least half of the inputs must take no branch, and every limiter
  and projection must act on at least one input. On at least one input the
  implemented flatness of the middle level must differ by more than 0.1 from
  A.29 as printed.
- `degenerate_inputs_take_their_branch`: a constant $u$, a constant $v$, a
  constant $w$, points on a line, points on a plane
  $w = c_0 + c_1 u + c_2 v$ with $c_1 \ne 0$ and points on a plane
  $w = c_0 + c_2 v$, at offsets from 0 to 1000 standard deviations, in units
  from $10^{-6}$ to $10^{6}$ and with $M_{0,0,0}$ from $10^{-20}$ to
  $10^{20}$, and 100 random planes $w = c_0 + c_2 v$ at these offsets, units
  and $M_{0,0,0}$, half of them with the offset on $v$ alone and $w$ of mean
  zero, must give finite points and the degenerate statistics, and without
  offset the sixteen moments that their branches keep. A plane
  $w = c_0 + c_2 v$ makes the two conditional variances proportional, so that
  the quotient of eq. 30 is $\pm 1$ up to rounding, and the correlation must
  be $\pm 1$ exactly without `correlation_limited`. Such a plane, disturbed so
  that the quotient lies $10^{-8}$ below one in magnitude, must keep the
  quotient, from the paper's form at 50 digits, as its correlation.
- `order_inside_the_block_keeps_the_sixteen_moments`: the seeded inputs in
  each of the six conditioning orders. The composed points must reproduce the
  sixteen moments where no projection acts and the correlation is not set to
  $\pm 1$, which must hold for at least half of the combinations.
- `middle_level_does_not_depend_on_the_node_of_u`: the seeded inputs whose
  conditional variances at the nodes of $u$ are positive. The middle level
  must have the same scaled variances, skewness and flatness at every node of
  $u$, as 2019 Appendix A.2 states for three nodes.

### CHyQMOM coordinates

`verification_cqmom_chyqmom_coordinates_*` (`chyqmom_coordinates.cpp`):
a hierarchy of two or three `chyqmom` coordinates, alone or under classical
coordinates before them, through `compute_cqmom`, a prepared case and its
states. The script `chyqmom_coordinates.py` takes the inputs and the child
statistics of the papers' form from `chyqmom_child_statistics.py`, and the
inputs of three coordinates and the paper's form from
`chyqmom_pair_statistics.py`.

- `correlated_gaussians_reproduce_the_central_moments`: the four correlated
  Gaussians, in both conditioning orders. The terminal quadrature must
  reproduce every central moment of degree at most 5.
- `terminal_nodes_match_the_papers_form`: the four sets of weighted points. The
  terminal weights and abscissas must equal those of the papers' form, which
  the script evaluates at 50 digits with the three-node rule of 2018 eqs. 16
  and 19 for the first coordinate and for each child, and the record of the
  first level must report the papers' flags.
- `states_store_the_ten_moments`: the 200 seeded mixtures. A state must store
  the moments of its quadrature, which are the ten moments, all but $M_{0,3}$
  and $M_{0,4}$ where the papers' form projects, and the record of the first
  level must report the projection exactly for those inputs.
- `two_weighted_points_are_recovered`: two weighted points, in both
  conditioning orders, must give the same two points to rounding, with one
  node at each child.
- `order_inside_the_block_keeps_the_ten_moments`: the 200 seeded mixtures with
  $v$ first. The record of the first level must report the projection exactly
  where the papers' form projects. For the inputs that it projects in neither
  order, the states of both orders must store the ten moments. $M_{2,1}$ and
  $M_{1,2}$ of the two quadratures must agree where the papers' form limits in
  neither order, since both orders close them alike, and each of $M_{2,2}$,
  $M_{3,1}$ and $M_{1,3}$ must differ for more than half of the inputs.
- `trivariate_gaussians_reproduce_the_central_moments`: the four trivariate
  Gaussians, in all six conditioning orders. The terminal quadrature must
  reproduce every central moment of total degree at most 5.
- `terminal_nodes_of_three_coordinates_match_the_papers_form`: the seven sets
  of weighted points of the pair statistics. The terminal weights and
  abscissas must equal those of the paper's form at 50 digits, the record of
  the first level must report the paper's flags of the statistics of $v$ and
  of $w$ and of the correlation, and the records of the second level those of
  the middle level.
- `states_store_the_sixteen_moments`: the 200 seeded mixtures of the pair
  statistics. A state must store the moments of its quadrature, which are the
  sixteen moments except those that a projection or a correlation set to
  $\pm 1$ of the paper's form changes, and the records must report these
  branches exactly where the paper's form takes them.
- `order_inside_three_coordinates_keeps_the_sixteen_moments`: the seeded
  mixtures in each of the six conditioning orders. The records must report the
  branches that change moments exactly where the paper's form takes them in
  that order, and where it takes none, the state must store the sixteen
  moments, which must hold for at least half of the combinations.
- `joint_gaussians_under_a_classical_coordinate_reproduce_the_moments`: two
  joint Gaussians of a classical coordinate of node count 4 and two `chyqmom`
  coordinates, and two with three, whose raw moments the script computes with
  Stein's lemma in exact rational arithmetic. The moments of the `chyqmom`
  coordinates conditioned on the classical one are polynomials in it of degree
  at most 4, which the conditional solve on its four nodes gives exactly, and
  each node holds a conditional Gaussian, whose moments CHyQMOM reproduces to
  total degree 5. The terminal quadrature must therefore reproduce every joint
  moment of order at most 5 in the `chyqmom` coordinates and at most 7 in all.
- `terminal_nodes_under_a_classical_coordinate_match_the_papers_form`: the
  point sets above as clusters at values near zero of one classical
  coordinate: the four sets of two coordinates under a node count of 4, four
  sets of three under a node count of 4 and the other three under a node count
  of 3. At each parent node, the terminal points must equal those of the
  papers' form for the moments of its cluster, at the cluster's value, and the
  records of that parent node must report the papers' flags of the cluster.
- `terminal_nodes_under_two_classical_coordinates_match_the_papers_form`: as
  the previous case, for four clusters on a grid of two classical coordinates
  of node count 2, with two and with three `chyqmom` coordinates.

### Abscissa bounds

`verification_cqmom_quadrature_bounds_*` (`quadrature_bounds.cpp`): a rule
inside its bounds is returned unchanged; one with a point outside fails as
`qmom_failed`, the point not moved onto the bound; and in 2D with order {1, 0}
each inversion uses the bound of its own coordinate.

### Branch growth

`verification_cqmom_adaptive_branch_growth_adaptive_branch_reinjection`
(`adaptive_branch_growth.cpp`): a constant source carries one $\xi_1$ per
$\xi_0$ branch to two on the branch $\xi_0 = 1$ over unit time. Checked: branch
counts, paths, the recorded growth, positions, weights and moments
([active branch counts](../../../docs/developer/cqmom.md#active-branch-counts)).

## Tolerances

Errors are absolute unless relative, $|a - e| / \max(|e|, 1)$.

| Cases | Tolerance | Metric | Why |
| --- | --- | --- | --- |
| Two dimensions | $10^{-12}$ | positions, weights; relative moments | observed $10^{-15}$; moments reach $10^3$ |
| Three to six dimensions | $10^{-11}$ | positions, weights; relative moments | error grows from $10^{-15}$ in 3D to $5 \times 10^{-13}$ in 6D; the bound sits a factor of 20 above |
| Coordinate units | $2 \times 10^{-10}$; `disparate_units` $10^{-10}$ | relative positions divided by $s$; weights; relative moments divided by $\prod_d s_d^{k_d}$ | safety bounds, observed below $10^{-15}$ |
| Power-of-two scaling | none | exact equality of status, node count, positions and weights | power-of-two scalings are exact in floating point |
| Workflows, reconstruction, bounds | $10^{-12}$ | positions, weights, moments | observed $10^{-15}$; moments below $10^2$ |
| Hyperbolic coordinates | $10^{-12}$ | positions relative to the largest position of their coordinate, weights relative to the total weight, relative moments | as for two dimensions; observed $3 \times 10^{-15}$ |
| Generalized coordinates | $10^{-12}$ | positions relative to the largest position of their coordinate, weights relative to the total weight | as for two dimensions; observed $1.1 \times 10^{-15}$ |
| CHyQMOM child statistics | $10^{-12}$ | means and variances relative to the standard deviation and variance of $v$, skewness and flatness relative to $1 + \lvert e\rvert$, central moments relative to $\sigma_u^i \sigma_v^j$, raw moments relative to $M_{0,0} (\lvert\bar u\rvert + \sigma_u)^i (\lvert\bar v\rvert + \sigma_v)^j$ | as for two dimensions; observed $4.5 \times 10^{-15}$ |
| CHyQMOM pair statistics | $10^{-12}$; skewness and flatness of the middle level across the nodes of $u$ $10^{-11}$ | positions relative to the standard deviation of their coordinate, weights relative to $M_{0,0,0}$, statistics, central and raw moments as for the child statistics, in three coordinates, and the correlation absolutely | as for two dimensions; observed $1.6 \times 10^{-14}$. The middle level's skewness and flatness spread by up to $6.3 \times 10^{-13}$ on random weighted points, $9.4 \times 10^{-16}$ on the seeded inputs |
| CHyQMOM coordinates | $10^{-12}$ | weights relative to $M_{0,0}$ or $M_{0,0,0}$, positions relative to the standard deviation of their coordinate, central and raw moments as for the child statistics, in two or three coordinates; under classical coordinates, weights relative to the total weight, positions relative to the standard deviation of their coordinate in the cluster, parent positions relative to the larger of 1 and the parent's value, and joint moments relative to the product of the mean's magnitude plus the standard deviation to the power of each order | as for two dimensions; observed $5.8 \times 10^{-15}$ for two coordinates and $2.2 \times 10^{-14}$ for three. Under classical coordinates, the conditional moments carry the rounding of the solve, which the rules amplify near their branches: observed $7.2 \times 10^{-15}$ for the joint Gaussians and $6.5 \times 10^{-14}$ for the clusters |
| Recursive inversion | $10^{-12}$ to $10^{-7}$ per case | positions, weights, moments | safety bounds; the loosest cover 3D moments with errors of $10^{-11}$ |
| Branch growth | $5 \times 10^{-11}$ | positions, weights, moments | safety bound: SSP-RK3 integrates a constant rate exactly; observed $10^{-16}$ |
| `failure_paths` | none | the expected exception | |

## Reproduce

```bash
ctest --test-dir build-tests -R '^verification_(cqmom_|recursive_quadrature_manufactured_)' --output-on-failure
```

See [Building and running](../../../docs/developer/testing.md#building-and-running).
