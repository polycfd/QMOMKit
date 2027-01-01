# QMOMKit Changelog

All notable changes to this project will be documented in this file.

The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- An absorbing lower boundary for QMOM states, selected with
  `QmomCase::absorbing_lower` or `[phase_space] absorbing_lower = true`. After
  each node advection, the nodes at or below the lower abscissa bound leave the
  state with their weights. `PhaseSpaceEvolutionDiagnostics` reports their
  number and number density in its new last members `removed_node_count` and
  `removed_number_density`. The Monte Carlo companion removes samples at such a
  boundary with `remove_samples_at_or_below`. A new example evolves evaporating
  spray droplets with GQMOM and classical QMOM beside a Monte Carlo reference.
- CHyQMOM (Fox, Laurent & Vié, 2018; Patel, Desjardins & Fox, 2019) for two or
  three coordinates of a CQMOM hierarchy, selected with the new
  `QmomFamily::chyqmom` in `HierarchyFamilies` or with `chyqmom` entries in
  `qmom_family`, such as `qmom_family = chyqmom, chyqmom`. The `chyqmom`
  coordinates come last in the conditioning order, and only classical
  coordinates, such as a particle size, may come before them. Each coordinate
  has node count 2 and holds up to three nodes in each branch, reconstructed
  from ten or sixteen moments. `CqmomDiagnostics::chyqmom_limited` and
  `chyqmom_projected` report whether the limiter or the projection of CHyQMOM
  acted, and for three coordinates `chyqmom_third_limited`,
  `chyqmom_third_projected` and `chyqmom_correlation_limited` report those of
  the third coordinate and a conditional correlation set to +1 or -1. Two new
  examples evolve sand grains under quadratic drag, gravity and turbulent
  dispersion beside a Monte Carlo reference, the second with grains of different
  sizes.

### Changed

- `CqmomDiagnostics` has the new last members `chyqmom_limited`,
  `chyqmom_projected`, `chyqmom_third_limited`, `chyqmom_third_projected` and
  `chyqmom_correlation_limited`. Code that unpacks the struct with a structured
  binding must add names for them. `QmomFamily` has the new value `chyqmom`,
  which an exhaustive `switch` over it without a `default` must handle.
- A CQMOM reconstruction makes fewer memory allocations for the nodes of its
  last coordinate and runs about 10% faster for hierarchies of two to five
  coordinates with three nodes each. The results are identical to the last bit.

## [1.3.0] - 2026-12-22

### Added

- GQMOM for the coordinates of a CQMOM hierarchy, in any conditioning order,
  selected with `HierarchyFamilies` or the `[phase_space]` lists
  `qmom_family` and `generalized_*`. A `generalized` coordinate with node
  count N reads its moments up to order 2N and holds up to N_G nodes in each
  branch. GCQMOM (Fox, Posey, Houim & Laurent, 2024) conditions the children
  of a branch with N_G nodes. `CqmomActiveBranchCount::base_node_count` gives
  the base node count of each branch. Two new examples evolve catalyst
  particles with a `generalized` coked fraction, the second also with the
  particle velocity as a `hyperbolic` coordinate, beside a Monte Carlo
  reference.

### Changed

- `CqmomActiveBranchCount` has the new last member `base_node_count`. Code
  that unpacks the struct with a structured binding must add a name for it.
- `reconstruct_cqmom_moments` computes each power of an abscissa once instead
  of once for every moment. CQMOM states compute the moments of their
  quadrature the same way after every advection and source step, so the
  `cqmom_5d_non-spherical-particles` example, with 243 nodes, runs about 11%
  faster. The moments are identical to the last bit.
- A prepared case's `state_candidate`, called for every cell by a host that
  transports the moments itself, makes about a third fewer memory allocations
  and runs about 20% faster for hierarchies of two and three coordinates with
  three nodes each. The results are identical to the last bit.

## [1.2.1] - 2026-12-13

### Changed

- GQMOM computes its quadrature with a tridiagonal QL eigensolver instead of
  the Jacobi eigensolver. The memory of the eigensolve grows as N_G instead
  of N_G^2 and its time as about N_G^2 instead of N_G^4. The nodes and
  weights of every continuation change in the last digits.

### Fixed

- GQMOM with the `lognormal` continuation could return wrong nodes and
  weights with a `success` status when the continued nodes spanned many orders
  of magnitude, at a large N_G or for a wide number density. For the moments
  of a lognormal number density with sigma = 0.67 and N = 2, the weights were
  wrong by 3% of m0 at N_G = 40 and by 35% at N_G = 60. The tridiagonal
  eigensolver keeps the small nodes and their weights accurate relative to
  their own size.

## [1.2.0] - 2026-12-07

### Added

- HyQMOM for individual coordinates of a CQMOM hierarchy. Each coordinate is
  `classical` or `hyperbolic`, selected in C++ with `HierarchyFamilies` and
  the new three-argument `PhaseSpaceHierarchy` constructor, or in a file with
  a `[phase_space] qmom_family` list of one entry per coordinate in
  phase-space order. A `hyperbolic` coordinate with node count N reads its
  moments up to order 2N, holds up to N + 1 nodes in each branch and takes no
  abscissa bounds. A new example runs one case with a hyperbolic velocity
  coordinate in both conditioning orders, with a Monte Carlo reference.
- `PhaseSpaceHierarchy::families()`, the families of the coordinates, which
  are empty when every coordinate is `classical`, and
  `PhaseSpaceHierarchy::maximum_node_counts()`, the largest number of nodes
  that a branch of each coordinate can hold, N + 1 for a `hyperbolic`
  coordinate and N for a `classical` one.

## [1.1.0] - 2026-11-23

### Added

- HyQMOM (Fox & Laurent, 2022) as the `hyperbolic` QMOM family, selected
  with `QmomCase::family` or `[phase_space] qmom_family`. With node count
  N, it reconstructs up to N + 1 nodes from 2N + 1 moments.
  `compute_hyqmom_characteristic_speeds` returns the characteristic speeds of
  a HyQMOM state, the weight of each speed for kinetic fluxes, and the
  moment of order 2N + 1 that closes the transport equations. Two new
  examples show the family and its speeds.
- GQMOM (Fox, Laurent & Passalacqua, 2023) as the `generalized` QMOM family,
  selected with `QmomCase::family` or `[phase_space] qmom_family`, with its
  settings in `QmomCase::generalized_options` or the `generalized_*` keys.
  With node count N, it reconstructs up to N_G > N nodes from 2N + 1
  moments. Its `normal` continuation is for a number density on the real
  line, its `gamma` and `lognormal` continuations for one on [0, inf), and
  its `beta` continuation for one on [0, 1]. For these three, abscissa bounds
  replace the interval. Three new examples show the family.
- `QmomState::family()` and `QmomState::generalized_options()`, the family
  and the settings of the generalized family of a state's case.
- `QmomResult::base_node_count` and `QmomState::base_node_count()`, the
  number of nodes of the classical quadrature on which a QMOM quadrature
  rests. For the N + 1 nodes of `hyperbolic`, it is N.
- `compute_wheeler_recurrence`, which returns the Wheeler recurrence
  coefficients, the diagonal of the Wheeler table and its rounding bounds as
  every QMOM reconstruction computes them.

### Changed

- `QmomResult` has the new last member `base_node_count`, and `QmomCase` the
  new last members `family` and `generalized_options`. Code that unpacks
  either struct with a structured binding must add names for them.
- Abscissa bounds accept a node outside them by at most 1e-12 times the
  largest node magnitude, instead of 1e-12 times the larger bound magnitude. A
  distant or very large bound therefore no longer widens the margin. Where the
  nodes are much smaller than the bounds, a node slightly outside a bound may
  now be rejected.
- An adaptive reconstruction with abscissa bounds is faster when the moments
  support fewer nodes than requested. Before, it rejected those fewer nodes
  and repeated the inversion with one node fewer each time, which returned
  the same nodes, until it asked for exactly that many. It now accepts them
  at once if they lie within the bounds. The nodes are unchanged. A CQMOM
  branch in this situation now reports the node count it started from as
  `requested_node_count`, as a branch without bounds does.
- `[output] generalized_moments` with the wrong number of exponents for the
  phase space is now reported when the file is loaded. Before, the error only
  appeared when the moment writer was created.
- The Monte Carlo companion requires a QMOMKit of at least its own version
  and of the same major version. Its installed package requires exactly the
  QMOMKit it was built against.

### Fixed

- The static libraries of QMOMKit and of the Monte Carlo companion are now
  compiled as position-independent code, so a host can link them into a
  shared library of its own on Linux.
- An optional lookup of the installed Monte Carlo companion now reports it as
  not found when QMOMKit is missing, instead of stopping with an error.

## [1.0.0] - 2026-10-28

First public release.

### Added

- Quadrature reconstruction from raw moments: QMOM with the Wheeler
  algorithm for one phase-space coordinate, and CQMOM for several, with a
  configurable conditioning order.
- Adaptive node counts, and abscissa bounds on an interval.
- Phase-space evolution by Strang or Lie splitting of node advection
  (RK23, RK45, SSP-RK3) and moment sources (SSP-RK3), including exchange
  across phase-space boundaries.
- Realizability checks of moment sequences on the real line, the half-line
  and bounded intervals, and realizability policies for evolution.
- States rebuilt from moments that the host has transported in physical
  space.
- Case setup in C++ or from `.qmom` configuration files, with moments given
  explicitly or generated from analytical distributions, mixtures and
  independent products.
- Writers for moment and quadrature histories.
- Examples, user and developer documentation, and the CMake package
  `QMOMKit` with the target `qmomkit::qmomkit`, with no third-party
  dependencies.
- The optional Monte Carlo companion package `QMOMKitMonteCarlo`, with the
  target `qmomkit_monte_carlo::qmomkit_monte_carlo`, which computes
  finite-sample reference solutions to compare QMOMKit results against.

[Unreleased]: https://github.com/polycfd/QMOMKit/compare/v1.3.0...HEAD
[1.3.0]: https://github.com/polycfd/QMOMKit/compare/v1.2.1...v1.3.0
[1.2.1]: https://github.com/polycfd/QMOMKit/compare/v1.2.0...v1.2.1
[1.2.0]: https://github.com/polycfd/QMOMKit/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/polycfd/QMOMKit/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/polycfd/QMOMKit/releases/tag/v1.0.0
