# 3D CQMOM with CHyQMOM velocities: sand grains of different sizes in still air, with a Monte Carlo reference

Sand grains of different sizes are thrown into still air, all with the same
distribution of velocities, whatever their size. The air brakes the small
grains harder than the large ones, gravity pulls all of them down, and
turbulence in the air spreads their velocities. As the grains slow down, their
velocity comes to depend on their size. The large grains keep more of their
forward speed and fall faster than the small ones.

The phase space holds the diameter $d$ of a grain and its horizontal and
vertical velocity components $u$ and $v$. QMOMKit reconstructs the diameter
with classical QMOM, and at each node of the diameter, CHyQMOM
[[Fox, Laurent & Vié, 2018](https://doi.org/10.1016/j.jcp.2018.03.025)]
reconstructs $u$ and $v$ together. The quadrature so captures how the
velocities depend on the size and how $u$ and $v$ are correlated. The example
runs both orders of the velocity components beside a Monte Carlo run of the
same grains. [chyqmom_2d_quadratic_drag_with-mc](../chyqmom_2d_quadratic_drag_with-mc/README.md)
runs the same physics for grains of a single size.

## Physics

Quadratic drag slows the grains down, gravity pulls them toward the ground,
and turbulence in the air spreads their velocities, modeled as velocity
diffusion with the constant coefficient $D$. The diameter of a grain does not
change:

```math
\frac{\mathrm{d}u}{\mathrm{d}t} = -k(d)\,|\mathbf{w}|\,u,
\qquad
\frac{\mathrm{d}v}{\mathrm{d}t} = -k(d)\,|\mathbf{w}|\,v - g,
\qquad
\frac{\mathrm{d}M_{k,i,j}}{\mathrm{d}t} = D\,\bigl[\,i(i-1)\,M_{k,i-2,j} + j(j-1)\,M_{k,i,j-2}\,\bigr],
```

with the speed $|\mathbf{w}| = \sqrt{u^2 + v^2}$, the drag factor
$k(d) = 3\rho_f C_d/(4\rho_p d)$ and the raw moments $M_{k,i,j}$ of
$d^k u^i v^j$. The grains have the density $\rho_p = 2650$ kg/m³, the air has
the density $\rho_f = 1.2$ kg/m³, and $C_d = 0.5$, $g = 9.81$ m/s² and
$D = 0.04$ m²/s³, in SI units throughout ([physics.hpp](./physics.hpp)).
Initially, the diameter has a lognormal distribution with the median 2 mm and
the standard deviation 0.3 of its logarithm, and $u$ and $v$ have independent
normal distributions with the mean 8 m/s and the standard deviation 2 m/s,
independent of the diameter. Since $k$ scales as $1/d$, the drag brakes a
small grain harder than a large one, and the terminal speed $\sqrt{g/k(d)}$ of
a falling grain grows as $\sqrt{d}$, with 10.75 m/s at 2 mm. The model assumes
a spatially uniform cloud of rigid spheres with a constant drag coefficient,
without collisions or wind.

## Using CHyQMOM under a classical coordinate

Both configuration files declare the diameter as a `classical` coordinate
before the two velocity components with the family `chyqmom`:

```ini
[phase_space]
names = d, u, v
node_counts = 3, 2, 2
qmom_family = classical, chyqmom, chyqmom
conditioning_order = 0, 1, 2
```

The `chyqmom` coordinates must come last in conditioning order, and the
coordinates before them must be `classical`. QMOMKit first reconstructs three
nodes of the diameter from the moments $M_{k,0,0}$ up to order 5. At each
diameter node, CHyQMOM then reconstructs $u$ and $v$ from ten conditional
moments, the moments of $u$ and of $v$ up to order 4 and the cross moment of
$u$ and $v$, conditioned on the diameter of the node. QMOMKit computes these
conditional moments from the moments $M_{k,i,j}$ with $k = 0, 1, 2$, so the
case stores 33 moments in all. Each diameter node carries up to three nodes of
the first velocity component, each with up to three nodes of the second.
[u_first.qmom](./u_first.qmom) takes $u$ before $v$ and
[v_first.qmom](./v_first.qmom) takes $v$ before $u$.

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
[Installation](../../docs/user/1_installation.md). This example also needs the
Monte Carlo companion, which its [README](../../tools/monte_carlo/README.md)
describes. From this directory:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=../../install
cmake --build build
cd build
./chyqmom_3d_polydisperse_sand_drag_with_mc_example u_first.qmom
./chyqmom_3d_polydisperse_sand_drag_with_mc_example v_first.qmom
./chyqmom_3d_polydisperse_sand_drag_with_mc_mc_example u_first.qmom
```

The Monte Carlo run does not depend on the order of the velocity components,
so either file gives the same run.

## Output

Each run prints the mean diameter, the mean velocities and their standard
deviations, the correlation of $u$ and $v$, the correlations of the diameter
with $u$ and with $v$, and a selection of raw moments, at the start and at the
end. Every 0.1 s, the QMOMKit runs write their moments and quadratures to
`build/output/`, in files named after the configuration file, and the Monte
Carlo run writes `moment_history_mc.txt`.

## What to expect

The grains slow down and fall, while their mean diameter stays at 2.08 mm.
Within 3 s, the mean $u$ drops from 8.0 to 1.06 m/s, and the mean $v$ reaches
$-10.37$ m/s. The correlation of the diameter with $u$ grows steadily from
zero to about $0.84$, since the drag brakes the small grains harder. The
correlation of the diameter with $v$ first rises to about $0.23$ while the
cloud rises. Once the cloud falls, the large grains gain downward speed
faster, so the correlation turns negative after about 1.3 s and is about
$-0.98$ at the end. The standard deviation of $v$ drops to about 0.66 m/s at
1.7 s and then grows again to 1.30 m/s, as the grains approach terminal speeds
that differ with their size. The correlation of $u$ and $v$ ends at about
$-0.81$, compared with about $0.20$ for grains of a single size, because the
large grains keep more forward speed and fall faster. The quadrature keeps
nine nodes at each of the three diameter nodes throughout. The two
orders of the velocity components give nearly the same moments. The Monte
Carlo run is a stochastic reference with sampling noise, not an exact
solution.
