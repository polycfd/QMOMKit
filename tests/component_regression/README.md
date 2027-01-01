# Component regression tests

## Purpose

These tests pin behavior a change could break while verification still
passes: operator results and diagnostics, status mapping, agreement between
`CqmomCase` and the default `CqmomPreparedCase`, and recorded CQMOM results
([Testing](../../docs/developer/testing.md#the-test-tree),
[CQMOM](../../docs/developer/cqmom.md),
[Phase-space evolution](../../docs/developer/phase_space_evolution.md)).

## Cases

All names start with `component_regression_`.

- `moment_source_*` (3): `advance_qmom_moments_with_source(...)` with constant,
  linear and coupled sources, against the exact one-step SSP-RK3 result.
- `node_advection_*` (6): `advance_nodes(...)` on QMOM and 2×2 CQMOM
  quadratures, against closed-form trajectories; weights unchanged, step
  counts, and a tighter RK23 tolerance landing closer to the exact node.
- `phase_space_evolution_*` (3): zero rates keep the moments; one node under
  constant velocity and linear source matches the exact translation and the
  SSP-RK3 amplification factor; a Strang-split CQMOM state matches
  `advance_nodes(...)`, so dimension order is kept.
- `cqmom_compute_*` (8): $M_{0,0} < 0$ gives `qmom_failed` through both case
  types; without a realizability policy, a bounded reconstruction rejects only
  the node Wheeler returns outside $[0, 1]$; extraction throws on structural
  mistakes; `CqmomCase` reports `invalid_input` for bad moment data.
- `cqmom_prepared_case_moment_replacement_*` (2): replaced moments match parsed
  ones, and `CqmomMomentData` matches a full tensor, in settings, quadrature,
  diagnostics, state and one evolution step.
- `cqmom_drag_and_degenerate_moments_*` (3): moments of eight prescribed
  three-dimensional nodes, after drag or with two velocity nodes
  $1.5 \times 10^{-6}$ apart, reconstruct and reproduce every required moment,
  and the drag case also recovers its nodes; the conditional moments of one
  branch of the drag case also give back its two velocities and their
  conditional weights with 1D QMOM.
- `cqmom_hyperbolic_coordinates_*` (5): hierarchies with `hyperbolic`
  coordinates. An adaptive branch that starts from one point grows by one node
  per source step, through the classical rule of two nodes to the three nodes of
  HyQMOM, and never from one node to three. Node advection with a constant
  velocity moves every node by the same distance and keeps every weight and node
  count, for a hyperbolic parent and child, fixed and adaptive. `CqmomCase` and
  `CqmomPreparedCase` agree bit for bit, and so do replaced moments and the case
  built from them, for three hyperbolic coordinates, whose middle one is both a
  child and a parent. A fixed hyperbolic branch on the boundary fails as
  `qmom_failed` through `compute_cqmom(...)`, `state_candidate(...)` and the
  post-source reconstruction.
- `cqmom_generalized_coordinates_*` (5): hierarchies with a `generalized`
  coordinate. With a generalized last coordinate, an adaptive branch that
  starts from one point grows by one base node per source step, from 1 to 2
  and then to 3, and holds the $N_G$ nodes of the continued rule as soon as it
  is continued. A branch whose record holds its classical rule of two nodes
  holds the $N_G$ nodes within a later stage of a source step whose moments are
  interior, since its record limits its base node count, not its number of
  nodes. A generalized parent grows in the same way, and the steps that change
  only its base node count record no transition. Its children keep their
  records when only its base node count grows, so each child grows by one node
  instead of starting from its node count. A `CqmomCase` and its
  `CqmomPreparedCase` with a generalized parent give the same quadrature and
  initial state, and replacing their moments with
  `config::with_initial_moments` gives the quadrature of a case built from
  those moments, bit for bit.
- `cqmom_chyqmom_coordinates_*` (16): a hierarchy of two `chyqmom`
  coordinates. A first level that fails on $M_{0,0} < 0$ reaches
  `compute_cqmom(...)`, `state_candidate(...)` and the post-source
  reconstruction as `qmom_failed` in the first coordinate. Fixed node counts are
  `invalid_input` for `compute_cqmom(...)` and `state_candidate(...)` and make
  `initial_state()` throw. A Strang step with linear drag and velocity diffusion
  agrees to $10^{-10}$ with the step built from the exact drag of the nodes, the
  exact change of the ten moments and the reconstruction from these moments,
  with and without the projection. After one source step that makes the moments interior,
  each child of a state of two weighted points grows from one node to three.
  `CqmomCase` and `CqmomPreparedCase` agree bit for bit. The same five tests
  run for three `chyqmom` coordinates. Under a classical coordinate x before
  two or three `chyqmom` coordinates, a failure of the rule of x reaches the
  same workflows as `qmom_failed` in x, fixed node counts are refused alike,
  and a Strang step agrees with the step built by hand in every order of the
  `chyqmom` coordinates. x grows by at most one node in a source step while the
  branches of the first `chyqmom` coordinate grow from one node to three. The
  open and the prepared case agree bit for bit, and the state that
  `state_candidate(...)` creates from other moments is the initial state of a
  case of those moments.
- `qmom_absorbing_lower_boundary_*` (2): QMOM states with `absorbing_lower`
  under constant shrinkage. In a Strang step with constant nucleation above the
  bound, $m_0$ changes by the source's $J\,\Delta t$ and the reported
  `removed_number_density` and by nothing else, for a classical and a `gamma`
  state that each lose one node in each advection stage. When the second
  advection stage removes the last node, the step fails with `advection_failed`
  at `second_advection_half_step`, returns the input state and its start time,
  and reports the nodes removed in both stages.
- `cqmom_physical_transport`: a fixture of unknown provenance, so it pins
  behavior, not correctness. Adaptive reconstruction collapses each terminal
  branch to one node, and zero-rate evolution keeps those counts.
- `cqmom_reference_*` (20): the matrix of `cqmom_case_matrix.*` over
  dimension, conditioning order, node counts, adaptive branches, bounds, every
  Vandermonde solver and every splitting scheme. Static cases must recover the
  nodes they are built from; all must match their recorded values, with both
  case types agreeing bit for bit. The solver cases agree to about $10^{-15}$
  relative, so solver selection is verified in
  [`vandermonde/`](../verification/vandermonde/README.md) instead.

`cqmom_reference_values.inc` has no shipped generator. Changing it needs the
justification of any numerical change, and the header of
[`cqmom_reference_values.cpp`](cqmom_reference_values.cpp) says how to record
it.

## Tolerances

| Cases | Bound | Observed | Why |
| --- | --- | --- | --- |
| moment source | $10^{-15}$ | $10^{-16}$ | round-off of one exact step |
| SSP-RK3 linear velocity | $2 \times 10^{-7}$, $3 \times 10^{-9}$ | $10^{-7}$, $10^{-9}$ | truncation error of one step |
| RK23 | $2 \times 10^{-8}$, $10^{-7}$ | $5 \times 10^{-9}$, $4 \times 10^{-8}$ | relative tolerance $10^{-8}$ |
| recorded values | $10^{-12}$ relative, $10^{-15}$ floor | $10^{-15}$ | see below |

Every other bound, $10^{-14}$ to $5 \times 10^{-9}$, is a safety bound;
observed errors are of order $10^{-14}$ or less. Recorded values cannot compare
exactly, because another compiler changes the last bits, by up to 27
representable values with GCC; the bound sits far above that and far below any
change of algorithm, ordering or branch selection. Running the suite before and
after a refactor with one compiler pins it bit for bit.

## Reproduce

```bash
ctest --test-dir build-tests -R '^component_regression_' --output-on-failure
```

See [Building and running](../../docs/developer/testing.md#building-and-running).
