# 2D CHyQMOM: sand grains in still air, with a Monte Carlo reference

This example shows how to use two-dimensional CHyQMOM
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025)] in
QMOMKit. The phase space is two-dimensional, with the coordinates representing the
horizontal and vertical velocity components $u$ and $v$ of sand grains thrown
into still air. CHyQMOM reconstructs both coordinates together, so that the
quadrature captures the correlation between $u$ and $v$ that the drag of the
air creates. The example runs both conditioning orders beside a Monte Carlo
run of the same grains.

## Physics

Quadratic drag slows the grains down, gravity pulls them toward the ground,
and turbulence in the air spreads their velocities, modeled as velocity
diffusion with the constant coefficient $D$:

```math
\frac{\mathrm{d}u}{\mathrm{d}t} = -k\,|\mathbf{w}|\,u,
\qquad
\frac{\mathrm{d}v}{\mathrm{d}t} = -k\,|\mathbf{w}|\,v - g,
\qquad
\frac{\mathrm{d}M_{i,j}}{\mathrm{d}t} = D\,\bigl[\,i(i-1)\,M_{i-2,j} + j(j-1)\,M_{i,j-2}\,\bigr],
```

with the speed $|\mathbf{w}| = \sqrt{u^2 + v^2}$, $k = 3\rho_f C_d/(4\rho_p d)$
and the raw moments $M_{i,j} = \iint u^i v^j\, n(u,v)\,\mathrm{d}u\,\mathrm{d}v$.
The grains have the diameter $d = 2$ mm and the density
$\rho_p = 2650$ kg/m³, the air has the density $\rho_f = 1.2$ kg/m³, and
$C_d = 0.5$, $g = 9.81$ m/s² and $D = 0.04$ m²/s³, in SI units throughout
([physics.hpp](./physics.hpp)). Initially, $u$ and $v$ are independent normal
distributions with the mean 8 m/s and the standard deviation 2 m/s. A faster
grain is braked harder in both directions, so the drag correlates $u$ and
$v$. The model assumes a spatially uniform cloud of rigid spheres with a
constant drag coefficient, without collisions or wind.

## Using CHyQMOM

Both configuration files declare the two coordinates with the family
`chyqmom`:

```ini
[phase_space]
names = u, v
node_counts = 2, 2
qmom_family = chyqmom, chyqmom
conditioning_order = 0, 1
```

CHyQMOM uses node count 2 for each coordinate. It reads ten moments,
$M_{0,0}$, the moments of $u$ and of $v$ up to order 4, and $M_{1,1}$, and
gives up to three nodes of the first coordinate in conditioning order, each
with up to three nodes of the second. [u_first.qmom](./u_first.qmom) takes $u$ first and
[v_first.qmom](./v_first.qmom) takes $v$ first. Both orders reproduce the
ten moments.

Where the third and fourth moments of the second coordinate admit no
realizable conditional rules, CHyQMOM projects them onto realizable values,
which changes $M_{0,3}$ and $M_{0,4}$ with $u$ first, or $M_{3,0}$ and
$M_{4,0}$ with $v$ first. This does not happen in this run. With
`[cqmom] diagnostic_level = basic`, the reconstruction reports a projection
in the flag `chyqmom_projected` of its records.

`main.cpp` loads the case with `qmomkit::config::load_cqmom_prepared(...)`,
starts from the moments of the Monte Carlo sample with
`qmomkit::config::with_initial_moments(...)`, and advances the state with
`qmomkit::advance_cqmom_phase_space(...)`. Drag and gravity move the
quadrature nodes, and the dispersion acts as a moment source, combined by
Strang splitting with $\Delta t = 0.01$ s up to $t = 3$ s. `main_mc.cpp`
advances the 10,000 sampled grains in the same way with the Monte Carlo
companion.

## Build and run

Install QMOMKit first, as described in
[Installation](../../docs/user/1_installation.md); this example also needs the
Monte Carlo companion, see its [README](../../tools/monte_carlo/README.md).
From this directory:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=../../install
cmake --build build
cd build
./chyqmom_2d_quadratic_drag_with_mc_example u_first.qmom
./chyqmom_2d_quadratic_drag_with_mc_example v_first.qmom
./chyqmom_2d_quadratic_drag_with_mc_mc_example u_first.qmom
```

The Monte Carlo run does not depend on the conditioning order, so either
file gives the same run.

## Output

Each run prints the mean velocities, their standard deviations and their
correlation, and the ten moments, at the start and at the end. Every 0.1 s,
the QMOMKit runs write their moments and quadratures to `build/output/`, in
files named after the configuration file, and the Monte Carlo run writes
`moment_history_mc.txt`.

## What to expect

The grains slow down and fall. Within 3 s, the mean $u$ drops from 8.0 to
1.0 m/s, and the mean $v$ approaches the terminal speed of $-10.75$ m/s. The
correlation of $u$ and $v$ falls to about $-0.28$ while the cloud rises,
turns positive after about 1.4 s and is about $0.20$ at the end. The two
conditioning orders give nearly the same moments. The Monte Carlo run is a
stochastic reference with sampling noise, not an exact solution.
