# CQMOM

CQMOM [[Yuan & Fox, 2011](https://www.doi.org/10.1016/j.jcp.2011.07.020)]
reconstructs a multidimensional quadrature one coordinate at a time, each
conditioned on the coordinates before it. QMOMKit applies this recursively
through all coordinates
[[Bouguezzoul, 2026](https://publications.polymtl.ca/76505/)]. The user-level
picture is in [Concepts](../user/3_concepts.md#qmom-and-cqmom).

The hierarchy stores node counts in phase-space order, and the conditioning
order is a separate permutation that only sets the traversal; see
[Numerical conventions](numerical_conventions.md). Below, $c_l$ is the
coordinate at conditioning level $l$, $N_l$ its node count and $K_l$ its
maximum node count.

Each coordinate is `classical`, `hyperbolic`, `generalized` or `chyqmom`
([Counts of a coordinate](#counts-of-a-coordinate)). A branch of a `classical`
coordinate is inverted by the Wheeler inversion of [QMOM](qmom.md), a
branch of a `hyperbolic` coordinate by HyQMOM or by a classical quadrature of at
most $N_l$ nodes
([QMOM families](qmom_families.md#hyperbolic-coordinates-in-cqmom)), and a
branch of a `generalized` coordinate by GQMOM
([QMOM families](qmom_families.md#generalized-coordinates-in-cqmom)). The
children of a branch that holds a continued GQMOM quadrature are conditioned by
GCQMOM ([QMOM families](qmom_families.md#children-of-a-generalized-coordinate)).
Two or three `chyqmom` coordinates, the last in conditioning order, are
reconstructed together by CHyQMOM. Any coordinates before them are
`classical`, and CHyQMOM then reconstructs the `chyqmom` coordinates at each
node of the `classical` coordinates
([QMOM families](qmom_families.md#chyqmom-in-cqmom)).
A `CqmomCase` holds `QmomOptions`, which carry no family.

## The recursion

A *branch* at level $l$ is identified by its parent path, the node indices
chosen at levels $0,\ldots,l-1$. Each branch carries a *slice*: the moments it
needs, indexed in conditioning order with $c_l$ first.

1. **Root.** The root slice is the required moment data, with each
   multi-index permuted into conditioning order. Its leading sequence
   $M_{k\,e_{c_0}}$, $k<S_0$, is the marginal of $c_0$, with $S_l=2N_l$ moments
   for a `classical` coordinate and $S_l=2N_l+1$ for a `hyperbolic` or
   `generalized` one. The marginal of a `classical` coordinate is inverted by
   the Wheeler algorithm
   [[Wheeler, 1974](https://www.doi.org/10.1216/RMJ-1974-4-2-287)] as in
   [QMOM](qmom.md), the marginal of a `hyperbolic` coordinate by HyQMOM, and the
   marginal of a `generalized` coordinate by GQMOM.
   The root weights add up to $M_{0,\ldots,0}$.
2. **Conditional moments.** For a nonterminal branch whose inversion accepted
   $n$ nodes $\xi_i$ with weights $w_i$, the slices of its $n$ children solve
   one weighted Vandermonde system with one column per trailing multi-index $q$:

   ```math
   \sum_{i=0}^{n-1} w_i\, \xi_i^{p}\, C_{i,q} = M_{p,q},
   \qquad p = 0,\ldots,n-1,
   \qquad\text{that is}\qquad
   V^{\mathsf T}\mathrm{diag}(w)\, C = M,\quad V_{ip} = \xi_i^{p}.
   ```

   $M_{p,q}$ is the slice moment of order $p$ in $c_l$ and $q$ in the later
   coordinates; row $i$ of $C$ is the slice of child $i$. All columns
   are solved together by `solve_conditional_vandermonde_system`;
   [Linear algebra](linear_algebra.md) describes how. Only parent orders
   $p<n$ enter, so a branch with fewer nodes than its maximum node count solves
   a square system of its own size. Column $q=0$ reproduces moments that the
   inversion matched, so $C_{i,0}=1$ up to rounding: child slices are
   normalized conditional moments, and weights below the root are conditional
   probabilities.

   A branch of a `generalized` coordinate that holds the $N_G$ nodes continued
   from a classical quadrature of $k$ nodes has more nodes than the layout has
   parent orders, so a Vandermonde system at its nodes would have more unknowns
   than equations. Its children come from the GCQMOM system instead, which
   `solve_gcqmom_system` solves for one row of child moments at each of the $k$
   classical nodes, from the parent orders $p<k$. Each child receives an
   interpolation between at most two of these rows
   ([QMOM families](qmom_families.md#children-of-a-generalized-coordinate)).
   These children are normalized conditional moments as well. The children of
   a `chyqmom` coordinate receive the child statistics of CHyQMOM instead of
   conditional moments ([QMOM families](qmom_families.md#child-statistics)).
3. **Next level.** The leading sequence of every child slice is inverted as
   at the root, by the family of its coordinate.
   Conditional moments carry the rounding of the solve that produced them,
   relative to the scale of their coordinate rather than to their own
   magnitude, so in adaptive mode each inversion receives that scale
   ([QMOM](qmom.md#coordinate-scales)).
4. **Terminal nodes.** At the last level, every accepted node becomes a
   terminal node. Its weight is the product of the local weights along its
   path, and its abscissas are collected in phase-space order.

The traversal visits levels in order and branches within a level in path
order. It stops at the first failing branch. The driver is
`compute_recursive_quadrature_from_validated_moment_data` in
[`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp); the
conditional step is the file-local `reconstruct_child_slices`.

## Counts of a coordinate

The hierarchy holds the family of each coordinate, a `CoordinateFamily` in
`HierarchyFamilies`, which `families()` returns. The constructor accepts
`classical`, `hyperbolic`, and `generalized` at every level of the conditioning
order. It throws `std::invalid_argument` for a `generalized` coordinate whose
generalized node count $N_G$ does not exceed its node count and for `chyqmom`
coordinates that are not two or three, each with node count 2, the last in
conditioning order, with only `classical` coordinates before them
([QMOM families](qmom_families.md#chyqmom-in-cqmom)). The
reconstruction checks the continuation and $\nu$, as for QMOM. When
every coordinate is `classical`, the families are empty, also for a hierarchy
built with `classical` entries, and otherwise they hold one entry per
phase-space dimension. A hierarchy is copied into every layout, quadrature and
state, several times per step, so an all-classical hierarchy stores neither
families nor maximum node counts, and `maximum_node_counts()` returns its node
counts. Code that reads the family of one coordinate goes through
`internal::coordinate_family`.

Each coordinate has two counts. Its node count $N_l$, `node_counts()` and
`node_count(dimension)`, is the node count of its reconstruction: it fixes the
moments the coordinate requires. Its maximum node count $K_l$,
`maximum_node_counts()`, is the largest number of nodes its quadrature holds:
it fixes the node structure. $K_l=N_l$ for a `classical` coordinate,
$K_l=N_l+1$ for a `hyperbolic` or `chyqmom` one and $K_l=N_G$ for a
`generalized` one. The mixed moments of the children of a coordinate have the
parent orders $0,\ldots,P_l-1$, with $P_l=K_l$ for a `classical` or
`hyperbolic` coordinate and $P_l=N_l$ for a `generalized` one, whose continued
branches condition their children through their classical quadrature of at
most $N_l$ nodes. $P_l=0$ for a `chyqmom` coordinate, whose children receive
statistics instead of conditional moments. The code
reads each count for its own purpose:

| Use | Count | Read through |
| --- | --- | --- |
| Node structure: storage, flat node indices, path bounds, the enumeration of nodes, active branch counts and their ceilings | $K_l$ | `maximum_node_counts()`, `total_nodes()` |
| The number of nodes a branch may return | at most $K_l$ | a branch's ceiling: the maximum node count, or the count recorded for the branch |
| The node count passed to HyQMOM, and to GQMOM without a record | $N_l$ | `node_counts()` |
| The moments of the coordinate while it is the active axis | $S_l$: $2N_l$, or $2N_l+1$ for `hyperbolic`, `generalized` and `chyqmom` | `moment_extents()` |
| The parent orders of the mixed moments of its children | $0,\ldots,P_l-1$ | `mixed_parent_order_count` |

A branch's ceiling is a count of nodes of the quadrature. For a `classical`
coordinate, it is the node count requested from Wheeler and from the bounded
selection. For a `hyperbolic` coordinate, the ceiling decides the inversion by
the count rule of a QMOM state
([Phase-space evolution](phase_space_evolution.md#node-counts)). The ceiling
$N_l+1$ asks for HyQMOM with node count $N_l$, and a ceiling $c\le N_l$ asks for
the classical inversion with at most $c$ nodes. A branch therefore grows
through the classical counts to the $N_l+1$ nodes of HyQMOM, one node at a time.
For a `generalized` coordinate, a record limits the base node count instead of
the number of nodes. The branch asks GQMOM for its recorded base node count, or
for $N_l$ without a record, and may return up to $N_G$ nodes
([QMOM families](qmom_families.md#generalized-coordinates-in-cqmom)).

Every check that compares two hierarchies, those of layouts, of prepared
metadata and of quadratures, goes through `internal::same_hierarchy`, which
compares the node counts, the conditioning order and the family of each
coordinate, and for a `generalized` coordinate its $N_G$, its continuation and,
with the `normal` continuation, its $\nu$.

## Required moments

`create_cqmom_moment_layout` lists the moments the recursion reads. At level
$l$ it enumerates, in conditioning order:

| Coordinates | Orders | Reason |
| --- | --- | --- |
| $c_j$, $j<l$ | $0,\ldots,P_j-1$ | rows of the conditional systems at earlier levels |
| $c_l$ | $0,\ldots,S_l-1$ | the sequence inverted at level $l$ |
| $c_j$, $j>l$ | $0$ | not yet reached |

The union over levels, deduplicated in first-occurrence order, is stored in
phase-space order in `CqmomMomentLayout::required_indices`. Each level adds the
indices whose order in $c_l$ is positive, so the layout holds
$S_0 + \sum_{l\ge1}\bigl(\prod_{j<l}P_j\bigr)(S_l-1)$ moments. Both the set
and its size depend on the conditioning order. The layout is the same in
adaptive mode, where a reduced branch reads only part of it. At the level $L$
of the first `chyqmom` coordinate, the layout instead combines each
combination of the parent orders of the coordinates before it with the $C=10$
or $16$ moments of CHyQMOM, and the later levels add nothing. For $L\ge1$, it
then holds

```math
S_0 + \sum_{l=1}^{L-1}\Bigl(\prod_{j<l}P_j\Bigr)(S_l-1) + \Bigl(\prod_{j<L}P_j\Bigr)(C-1)
```

moments, and for $L=0$ the $C$ moments alone
([QMOM families](qmom_families.md#chyqmom-in-cqmom)).

`CqmomMomentData` aligns one value with each required index. It is built with
`extract_cqmom_moments` from a full tensor, which throws `std::out_of_range`
when a required moment lies outside the tensor, or with
`create_cqmom_moment_data` from a successful `SelectedRawMomentResult` with
exactly the layout's indices in layout order. A missing moment is never
treated as zero. Reconstruction requires exactly the required layout of the
hierarchy and compares against it once: when a `CqmomPreparedCase` is
constructed, in `CqmomCase::initial_state()`, `compute_cqmom(cqmom_case)`,
`state_candidate(...)` and `config::with_initial_moments(...)`. An aggregate
`CqmomCase` checks nothing when it is built. The root slice then takes the
values in stored order without lookups.

### Branch layouts

`create_branch_moment_layout` turns a slice's indices, with the number of parent
orders $P_l$ of each level, into lookup metadata: the offsets of the Wheeler
sequence, a table from each multi-index to its position, and, for each number
of parent orders, a *child case*: the slice offsets that form each
right-hand-side column and the child slice's own layout, built recursively. The
numbers of parent orders are passed in, since the extent $2N_l+1$ of a
`hyperbolic` or `generalized` coordinate does not determine them. Child cases
depend only on the number of parent orders, so every branch that conditions its
children through the same number uses the same one. That number is the
accepted count of the branch, or the base node count of a `generalized` branch
that holds a continued GQMOM quadrature. A fixed layout has a child case only
for $P_l$, and an adaptive layout has one for every number from one to $P_l$.

## Fixed and adaptive reconstruction

`QmomOptions::adaptive` decides both whether each Wheeler inversion may
reduce its node count and whether branches may differ in size. In fixed mode, a
branch that returns any other count than its maximum node count fails with
`qmom_failed`. A fixed `generalized` branch thus needs its $N_G$ nodes. Where
its moments lie on the boundary of moment space, GQMOM returns the classical
$N_l$ nodes, and the branch fails with the Wheeler status `not_realizable` and
a message that says so, unlike fixed GQMOM in QMOM, which returns those nodes.
A hierarchy with `chyqmom` coordinates requires adaptive mode, and fixed mode is
`invalid_input` for it.
In adaptive mode, each branch accepts at most its ceiling, and
the children of a reduced branch use the child case of the number of parent
orders they are conditioned through ([Branch layouts](#branch-layouts)). The
two storage layouts are in
[Numerical conventions](numerical_conventions.md#quadrature-storage).

### Active branch counts

A reconstruction that creates an adaptive `CqmomState` records one
`CqmomActiveBranchCount` per accepted branch at every level: the level, the
parent path, the phase-space dimension, the maximum node count, in the field
`configured_node_count`, the accepted count, and the base node count of the
branch's quadrature, as `QmomState::base_node_count()` defines it for a QMOM
state.

A later reconstruction can receive these records.
`validate_active_branch_counts` then checks, in one pass over the sorted
records, that each matches the hierarchy, that every reachable branch has
exactly one record and that no record belongs to an unreachable branch; records
in another order are sorted into a copy first, and a malformed set is
`invalid_input`. Only the records of a `generalized` coordinate are read for
their base node count, which must lie between one and $N_l$. Such a record
must hold $N_G$ nodes or as many nodes as its base node count. For the other
families the
accepted count determines the base node count, so their records may leave it
at zero. A fixed reconstruction ignores the records, and so do the levels of
`chyqmom` coordinates, whose branches hold as many nodes as their moments or
statistics give and make no growth trial
([QMOM families](qmom_families.md#chyqmom-in-cqmom)).
`recursive_branch_node_count_limit` makes each branch's recorded count its
ceiling. If growth is allowed, which only the post-source reconstruction does, a
branch that returns exactly its recorded count, below its maximum node count,
also tries one more node. It keeps that quadrature only if the inversion
returns all of its nodes. A `generalized` branch instead asks for its recorded
base node count and grows by one base node
([QMOM families](qmom_families.md#generalized-coordinates-in-cqmom)).

A branch whose accepted count differs from its record has different children:
they condition on other nodes, so the records below it do not describe them.
The traversal therefore drops the records of its whole subtree, and those
branches are reconstructed up to their maximum node counts. Only the number of
nodes decides whether the records are dropped. A `generalized` branch that
keeps its number of nodes while its base node count changes keeps the records
of its children, whose paths are unchanged. Which
reconstructions of phase-space evolution pass the records, and whether they
allow growth, is in
[Phase-space evolution](phase_space_evolution.md#node-counts).

### Bounds

`CqmomAbscissaBounds` holds one optional `AbscissaBounds` per phase-space
dimension, or nothing at all. A non-empty vector of the wrong length, an
interval that is not finite with lower below upper, or bounds on a `hyperbolic`
or `chyqmom` coordinate or on a `generalized` coordinate with the `normal`
continuation, which take none, are `invalid_input`. Every branch of a bounded
`classical` coordinate goes through the same `select_bounded_quadrature` as QMOM, with that
branch's ceiling, recorded count and growth permission
([QMOM](qmom.md#abscissa-bounds)). A branch of a `generalized` coordinate with
the `gamma`, `lognormal` or `beta` continuation passes the bounds of its
coordinate, or the default support of the continuation, to
`compute_bounded_generalized_quadrature`, as QMOM does.

## Prepared cases

`create_prepared_cqmom_metadata` builds a `PreparedCqmomMetadata`: the
required moment layout, the root branch layout with every child case below
it, and the adaptive flag. It holds no moment values, quadratures, or solver
workspaces, and depends only on the hierarchy and the flag. The adaptive
structure holds a child case for every number of parent orders through which a
branch can condition its children, so it too is built once and never depends on
the moments.

`CqmomPreparedCase` builds it once in its constructor, which throws
`std::invalid_argument` for a layout other than the required one, and shares it
through a `std::shared_ptr<const PreparedCqmomMetadata>` with:

- every `compute_cqmom(prepared_case)`;
- every state from `initial_state()` or `state_candidate(...)`, their copies
  and every evolution successor;
- every case from `config::with_initial_moments(...)`, which keeps the
  hierarchy and the flag and so stays compatible.

`prepared_cqmom_metadata_is_compatible` compares the hierarchies through
`same_hierarchy`, the required indices and the flag; a prepared case or state given
incompatible metadata throws `std::invalid_argument`. Every reconstruction of
a prepared case or state, including those inside evolution steps, goes
through `compute_cqmom_internal`, which takes the metadata of the lineage by
reference and never builds branch layouts; metadata prepared for the other
adaptivity is `invalid_input`.

`CqmomCase` holds no metadata. `compute_cqmom(cqmom_case)` checks the layout
and builds the branch layouts on every call; `CqmomCase::initial_state()`
builds metadata once for the state it returns, which then shares it with its
successors. Both routes give the same quadrature.

## Diagnostics

`CqmomResult::diagnostics` holds `CqmomDiagnostics` records chosen by
`CqmomDiagnosticLevel`:

| Level | Records |
| --- | --- |
| `none` (default) | Only the failing branch, if a branch failed. |
| `basic` | One record per reconstructed branch: level, parent path, dimension, `requested_node_count` and accepted count, `adaptive_node_count_reduced`, Wheeler status as `QmomStatus`, conditional-moment status, requested and selected Vandermonde solver, and bounds details. |
| `detailed` | As `basic`, plus the relative residual and condition estimate of each conditional system and `conditioning_warning` when the estimate exceeds `ConditionalMomentOptions::conditioning_warning_threshold`. |

The detailed quantities describe the scaled system the solvers decide on,
with the invariances given in [Linear algebra](linear_algebra.md#diagnostics)
and, for the GCQMOM system, in
[Linear algebra](linear_algebra.md#gcqmom-systems).
They need the explicit matrix and its full inverse, which is why they have
their own level. The level never fails a solve or changes a quadrature, a
status or a node count.

`requested_node_count` is the branch's ceiling, raised by one when a growth
trial is accepted; for a bounded coordinate it is the candidate count the bounds
accepted, or the ceiling when they accepted none. For a `generalized` branch,
`requested_node_count` is $N_G$, and `adaptive_node_count_reduced` is true when
the branch does not hold the GQMOM quadrature of the base node count it asked
for, because it holds a classical quadrature or one continued from fewer base
nodes. Of the bounded fields, such a branch sets only those of the interval,
and only for bounds given to its coordinate. The selected solver is the one
`automatic` resolves to, and `pivoted_qr` for a branch whose children come from
the GCQMOM system, whichever solver was requested. Records of the last level,
and the records of `chyqmom` coordinates, have no conditional solve, so their
solver fields keep their defaults, `automatic` and `dense`, which mean nothing
there. The record of each branch of the first `chyqmom` coordinate, one for
each node of the coordinates before it, carries `chyqmom_limited` and
`chyqmom_projected`, which tell whether the limiter or the projection of its
child statistics acted. With three `chyqmom` coordinates, the record of each
branch of the second carries them for the statistics of the third that the
branch computed, and the record of each branch of the first also carries
`chyqmom_third_limited`, `chyqmom_third_projected` and
`chyqmom_correlation_limited`, for the statistics of the third coordinate that
it computed and for the conditional correlation
([QMOM families](qmom_families.md#chyqmom-in-cqmom)).

## Statuses

| `CqmomStatus` | Cause |
| --- | --- |
| `invalid_input` | Invalid conditional options or diagnostic level, a layout or values that do not fit the hierarchy, non-finite moments, invalid bounds or active counts, node counts whose $2N$ overflows, fixed mode with `chyqmom` coordinates. |
| `qmom_failed` | A branch's inversion failed, a fixed branch returned another count, or the rule of the marginal of the second or third `chyqmom` coordinate failed. |
| `conditional_moment_failed` | A branch's conditional system could not be solved or had non-finite inputs. |

`failed_phase_space_dimension` is the coordinate of the failing level and has
no meaning on success or for input rejected before the traversal. Check `ok()`
first: after a failure, rectangular storage holds zeros where no terminal node
was assembled and ragged storage is empty; either is diagnostic only. Node
counts that `compute_cqmom` refuses before the reconstruction starts leave
either storage empty.

## Moments from a quadrature

[`src/moment_reconstruction.cpp`](../../src/moment_reconstruction.cpp) evaluates
$\sum_j W_j\prod_d \xi_{d,j}^{k_d}$ for both QMOM and CQMOM:

- `reconstruct_raw_moments` returns the first `moment_count` moments of a
  successful `Quadrature1D`, a full CQMOM tensor of given extents, or the
  moments of a
  `RawMomentRequest` in request order with duplicates kept;
- `reconstruct_cqmom_moments` returns the required moments of a layout, from
  rectangular or ragged storage;
- `evaluate_generalized_moment` takes finite real orders; a non-integer order
  needs non-negative abscissas.

These functions throw on malformed input or overflow
([Architecture](architecture.md#errors-and-statuses)). States store the moments
of their accepted quadrature: QMOM states through `reconstruct_raw_moments`,
CQMOM states through `internal::reconstruct_trusted_cqmom_moments`, which skips
the layout checks. A CQMOM state built from moments, by `initial_state()` or
`state_candidate(...)`, keeps the layout of its case and takes only the values,
from `internal::reconstruct_trusted_cqmom_moment_values`. Source contexts and
output writers use the public functions.

## Where the code lives

| Function | File | Role |
| --- | --- | --- |
| `compute_cqmom`, `compute_cqmom_internal` | [`src/public_api.cpp`](../../src/public_api.cpp) | Public entries; status and diagnostics mapping. |
| `PhaseSpaceHierarchy`, `enumerate_quadrature_node_multi_indices` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | Families, counts and node indices. |
| `same_hierarchy` | [`src/internal/cqmom_validation.hpp`](../../src/internal/cqmom_validation.hpp) | Comparison of hierarchies. |
| `create_cqmom_moment_layout`, `extract_cqmom_moments`, `create_cqmom_moment_data` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | Required moments. |
| `create_branch_moment_layout`, `create_prepared_cqmom_metadata` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | Branch layouts and prepared metadata. |
| `compute_recursive_quadrature_from_moment_data`, `..._from_trusted_moment_data` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | Checked and trusted entries into the recursion. |
| `validate_active_branch_counts`, `recursive_branch_node_count_limit` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | Active counts and ceilings. |
| `reconstruct_child_slices`, `solve_gcqmom_system` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The conditional step of a branch, and the GCQMOM system of a branch that holds a continued GQMOM quadrature. |
| `compute_chyqmom_child_statistics`, `compute_chyqmom_pair_statistics`, `chyqmom_moment_indices` | [`src/recursive_quadrature.cpp`](../../src/recursive_quadrature.cpp) | The child statistics, the statistics of the first level of three coordinates and the ten or sixteen moments of CHyQMOM ([QMOM families](qmom_families.md#chyqmom)). |
| `solve_conditional_vandermonde_system` | [`src/internal/vandermonde.cpp`](../../src/internal/vandermonde.cpp) | Conditional Vandermonde systems. |
| `reconstruct_raw_moments`, `reconstruct_cqmom_moments`, `evaluate_generalized_moment` | [`src/moment_reconstruction.cpp`](../../src/moment_reconstruction.cpp) | Moments from a quadrature. |
