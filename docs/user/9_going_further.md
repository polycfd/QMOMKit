# Going further

This page points to the examples, the Monte Carlo companion, how to cite
QMOMKit, and the developer documentation.

## Examples

The examples under [`examples/`](../../examples/) are small standalone programs,
built against the installed package as described in
[Installation](1_installation.md). Each has a README with its model, commands,
and expected output. In order of increasing scope:

| Example | Shows |
| --- | --- |
| **Moments and quadrature** | |
| [`qmom_explicit_moments`](../../examples/qmom_explicit_moments/README.md) | Reconstructing a quadrature from given moments. |
| [`qmom_distribution_initialization`](../../examples/qmom_distribution_initialization/README.md) | Moments from a log-normal distribution. |
| [`qmom_mixture_initialization`](../../examples/qmom_mixture_initialization/README.md) | Moments from a mixture with absolute component densities. |
| [`realizability_check`](../../examples/realizability_check/README.md) | Checking moments against a support. |
| [`hyqmom_characteristic_speeds`](../../examples/hyqmom_characteristic_speeds/README.md) | The characteristic speeds of the `hyperbolic` family, HyQMOM, from the moments of Fox & Laurent (2022). |
| [`cqmom_independent_product_initialization`](../../examples/cqmom_independent_product_initialization/README.md) | A CQMOM case from a configuration file, and the conditioning order. |
| **Evolving in time** | |
| [`qmom_1d_minimal`](../../examples/qmom_1d_minimal/README.md) | The smallest QMOM time loop, with a velocity and a fragmentation source. |
| [`qmom_1d_aerosol_evaporation`](../../examples/qmom_1d_aerosol_evaporation/README.md) | Node advection alone: evaporating aerosol. |
| [`qmom_1d_breakage_advection`](../../examples/qmom_1d_breakage_advection/README.md) | Node advection and a size-dependent breakage source written over the nodes. |
| [`hyqmom_1d_drag_bgk-collisions`](../../examples/hyqmom_1d_drag_bgk-collisions/README.md) | A velocity distribution of the `hyperbolic` family, HyQMOM, under drag and BGK collisions. |
| [`gqmom_1d_absolute_value_loss`](../../examples/gqmom_1d_absolute_value_loss/README.md) | A loss proportional to $\lvert\xi\rvert$ written over the nodes, with the `generalized` family, GQMOM, and classical QMOM beside the exact solution. |
| [`cqmom_2d_minimal`](../../examples/cqmom_2d_minimal/README.md) | The CQMOM time loop with velocity, source, and boundary contribution. |
| [`cqmom_2d_adaptive_node_counts`](../../examples/cqmom_2d_adaptive_node_counts/README.md) | Branches losing and regaining nodes during a run. |
| **Coupling** | |
| [`qmom_state_candidate`](../../examples/qmom_state_candidate/README.md) | Creating states from moments your code changed. |
| [`qmom_1d_explicit_strang_splitting`](../../examples/qmom_1d_explicit_strang_splitting/README.md) | Calling the stages of a step yourself. |
| [`cqmom_2d_batch_host_data`](../../examples/cqmom_2d_batch_host_data/README.md) | Many states at once, with host data per state. |
| **With a Monte Carlo reference** | |
| [`qmom_1d_breakage_advection_with-mc`](../../examples/qmom_1d_breakage_advection_with-mc/README.md) | QMOM breakage and advection beside a particle simulation. |
| [`cqmom_2d_breakage_advection_with-mc`](../../examples/cqmom_2d_breakage_advection_with-mc/README.md) | The same in two dimensions. |
| [`gqmom_1d_droplet_breakup_with-mc`](../../examples/gqmom_1d_droplet_breakup_with-mc/README.md) | Droplet breakup above a critical volume with the `gamma` continuation of GQMOM and classical QMOM beside a particle simulation. |
| [`gqmom_1d_catalyst_deactivation_with-mc`](../../examples/gqmom_1d_catalyst_deactivation_with-mc/README.md) | Coking of catalyst particles and their removal above a critical coked fraction with the `beta` continuation of GQMOM and classical QMOM beside a particle simulation. |
| [`gqmom_1d_droplet_evaporation_with-mc`](../../examples/gqmom_1d_droplet_evaporation_with-mc/README.md) | Evaporating spray droplets removed at an absorbing lower boundary, with the `gamma` continuation of GQMOM and classical QMOM beside a particle simulation. |
| **Physical models** (with a Monte Carlo reference) | |
| [`cqmom_2d_bubbles_cavitation`](../../examples/cqmom_2d_bubbles_cavitation/README.md) | Nonlinear node advection of a cavitating bubble population. |
| [`cqmom_2d_hyperbolic_drag_dispersion_with-mc`](../../examples/cqmom_2d_hyperbolic_drag_dispersion_with-mc/README.md) | A `hyperbolic` velocity coordinate in CQMOM, in both conditioning orders, under drag and turbulent dispersion. |
| [`chyqmom_2d_quadratic_drag_with-mc`](../../examples/chyqmom_2d_quadratic_drag_with-mc/README.md) | 2D CHyQMOM with the two velocity components as the phase-space coordinates, in both conditioning orders, under quadratic drag, gravity and turbulent dispersion. |
| [`chyqmom_3d_polydisperse_sand_drag_with-mc`](../../examples/chyqmom_3d_polydisperse_sand_drag_with-mc/README.md) | The same sand grains with different sizes, with the grain diameter as a `classical` coordinate before the two `chyqmom` velocity components. |
| [`cqmom_2d_generalized_catalyst_deactivation_with-mc`](../../examples/cqmom_2d_generalized_catalyst_deactivation_with-mc/README.md) | The coked fraction of catalyst particles of different diameters as a `generalized` CQMOM coordinate with the `beta` continuation, last and first in the conditioning order, and as a `classical` one. |
| [`cqmom_3d_catalyst_deactivation_drag_with-mc`](../../examples/cqmom_3d_catalyst_deactivation_drag_with-mc/README.md) | The same catalyst particles in a rising gas, with the particle velocity as a `hyperbolic` coordinate, so that one hierarchy uses all three families. |
| [`cqmom_3d_droplets_condensation-nucleation`](../../examples/cqmom_3d_droplets_condensation-nucleation/README.md) | Condensation and nucleation as a boundary contribution. |
| [`cqmom_4d_particles_breakage_recoil`](../../examples/cqmom_4d_particles_breakage_recoil/README.md) | A breakage source evaluated over the nodes of the stage quadrature. |
| [`cqmom_5d_particles_breakage_heat-transfer`](../../examples/cqmom_5d_particles_breakage_heat-transfer/README.md) | A source needing fractional moments. |
| [`cqmom_5d_non-spherical-particles`](../../examples/cqmom_5d_non-spherical-particles/README.md) | Bounds on a coordinate, and time-varying host data. |

## Monte Carlo companion

The optional `QMOMKitMonteCarlo` package represents a population by sampled
particles, a reference with sampling noise for QMOM and CQMOM calculations. Its
[README](../../tools/monte_carlo/README.md) describes how to use it.

## Citing QMOMKit

If QMOMKit contributes to your work, please cite it as given in the
[repository README](../../README.md#how-to-cite).

## Developer documentation

The [developer documentation](../developer/README.md) describes the algorithms,
numerical conventions, and design of QMOMKit, and how to test and extend it.
