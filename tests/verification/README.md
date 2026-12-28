# Verification

Each case checks a mathematical property or public workflow against a
reference built independently of the code under test, against the code itself
under an exact transformation of its input, or, where its README says so,
against another public API that must agree. Its source header and
the README of its area state the reference, assumptions, error metric,
tolerance and reproduction; registration, checks and build commands are in
[Testing](../../docs/developer/testing.md).

| Area | What is verified | Reference |
| --- | --- | --- |
| [QMOM](qmom/README.md) | Wheeler inversion with fixed and adaptive node counts and abscissa bounds; the moment-space boundary; exact power-of-two scaling; no more nodes than weighted points; failures; HyQMOM reconstruction, characteristic speeds, their weights and the closure moment; GQMOM reconstruction with the normal, gamma, lognormal and beta continuations; the tridiagonal QL eigensolver on graded Jacobi matrices | exact discrete quadratures, classical Gaussian rules; the inversion itself under exact scaling; exact rational arithmetic with 60-digit eigenvalues of the closed moment system (HyQMOM), 50-digit eigenpairs of the continued recurrence (GQMOM) and 100-digit eigenpairs of graded Jacobi matrices (tridiagonal eigensolver) |
| [CQMOM](cqmom/README.md) | recursive reconstruction in up to six dimensions: conditioning orders, adaptive branch counts, bounds, unit invariance, exact power-of-two scaling, moment reconstruction, hyperbolic coordinates, the child statistics of 2D CHyQMOM and the statistics of a 3D CHyQMOM | prescribed product, affine and branch-dependent quadratures; the reconstruction itself under exact scaling; HyQMOM rules in exact rational arithmetic with 60-digit eigenvalues (hyperbolic coordinates); Gaussian moments from Isserlis' theorem and the papers' form at 50 digits (CHyQMOM child and pair statistics) |
| [Distributions](distributions/README.md) | raw moments of distributions, mixtures and products; configured initialization | closed-form and high-precision moments |
| [Realizability](realizability/README.md) | support-aware classification and diagnostics | analytical densities and weighted points; sequences that violate a stated condition |
| [Vandermonde](vandermonde/README.md) | the configured solvers on ordinary and clustered systems; diagnostics under rescaling | prescribed terminal quadratures |
| [Runge–Kutta](runge_kutta/README.md) | SSP-RK3, RK23 and RK45: accuracy, order, step control | closed-form ODE solutions |
| [Node advection](node_advection/README.md) | `advance_nodes(...)` for QMOM and CQMOM | closed-form node trajectories |
| [Moment source](moment_source/README.md) | moment-source updates for QMOM and CQMOM, boundary contributions, coordinate realizability policies | closed-form source solutions, exact SSP-RK3 steps |
| [Phase-space evolution](phase_space_evolution/README.md) | operator splitting: exactness, order, exact split solutions with time-dependent callbacks, adaptive node counts, source-step policies and retries, states from changed moments, untracked source moments, abscissa bounds, boundary contributions, native sources, HyQMOM relaxation, GQMOM evolution, failures | closed-form and manufactured solutions |
| [Output](output/README.md) | written files, read back | the values written; an analytical product rule |
| [Configuration](configuration/README.md) | loader errors for faulty `.qmom` files | one fault per fixture |

## Reproduce

```bash
ctest --test-dir build-tests -R '^verification_' --output-on-failure
```

See [Building and running](../../docs/developer/testing.md#building-and-running).
