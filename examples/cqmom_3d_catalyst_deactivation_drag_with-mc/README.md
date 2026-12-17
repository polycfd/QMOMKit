# 3D CQMOM with catalyst deactivation and drag, with a Monte Carlo reference

This example uses **all three QMOM families in one CQMOM hierarchy**
([QMOM families](../../docs/user/7_qmom_families.md)). It adds the particle
velocity to
[`cqmom_2d_generalized_catalyst_deactivation_with-mc`](../cqmom_2d_generalized_catalyst_deactivation_with-mc/README.md).
Catalyst particles are carried by a rising gas while they coke up, small
particles faster than large ones, and are withdrawn for regeneration once they
are heavily coked. The diameter uses classical QMOM and the velocity HyQMOM.
The coked fraction uses GQMOM with the `beta` continuation in one run and
classical QMOM in another, beside a Monte Carlo run that starts from the same
finite sample. `main.cpp` loads a `qmomkit::CqmomPreparedCase` from
[generalized.qmom](./generalized.qmom) or [classical.qmom](./classical.qmom),
replaces its initial moments with those of the sample through
`qmomkit::config::with_initial_moments(...)` and advances them with
`qmomkit::advance_cqmom_phase_space(...)`. `main_mc.cpp`, the Monte Carlo
reference, advances the sampled particles themselves with the Monte Carlo
companion.

## Model

The phase-space coordinates are, in this order, the particle diameter $d$
relative to the mean initial diameter, the particle velocity $u$ relative to the
gas velocity, and the coked fraction $\theta \in [0, 1]$ of the particle's
surface, and $n(d,u,\theta)$ is the number density. Time $t$ and all parameters
are dimensionless. The raw moments are
$M_{k,m,l} = \iiint d^k u^m \theta^l\, n(d,u,\theta)\,\mathrm{d}d\,\mathrm{d}u\,\mathrm{d}\theta$.
The population is spatially uniform. Each particle keeps its diameter, and the
coking and the withdrawal are those of the two-dimensional example, whose
README explains them:

```math
\frac{\mathrm{d}\theta}{\mathrm{d}t} = \kappa\,\eta(d)\,(1 - \theta),
\qquad
\eta(d) = \frac{3}{\phi}\left(\frac{1}{\tanh\phi} - \frac{1}{\phi}\right),
\qquad
\phi = \phi_1 d,
\qquad
g(\theta) = \lambda\,\max(0,\ \theta - \theta_c),
```

with $\kappa = 0.15$, $\phi_1 = 3$, the critical coked fraction
$\theta_c = 0.8$ and the withdrawal frequency coefficient $\lambda = 20$. Drag
relaxes the velocity toward the gas velocity $U = 1$ with a drag time that
grows with the square of the diameter, as for Stokes drag,

```math
\frac{\mathrm{d}u}{\mathrm{d}t} = \frac{U - u}{\tau(d)},
\qquad
\tau(d) = \tau_1 d^2,
```

with $\tau_1 = 1$, so a particle of the mean initial diameter relaxes over one
time unit, small particles sooner and large ones later. Turbulent dispersion,
as in
[`cqmom_2d_hyperbolic_drag_dispersion_with-mc`](../cqmom_2d_hyperbolic_drag_dispersion_with-mc/README.md),
is a velocity diffusion with the coefficient $D(d) = \sigma_t^2/\tau(d)$ and
$\sigma_t = 0.1$, so that the velocity of every size relaxes to the variance
$\sigma_t^2$ about $U$. Withdrawal and dispersion change the moments as

```math
\frac{\mathrm{d}M_{k,m,l}}{\mathrm{d}t} = \iiint \left(-g(\theta)\, u^m + m(m-1)\,D(d)\,u^{m-2}\right) d^k \theta^l\, n(d,u,\theta)\,\mathrm{d}d\,\mathrm{d}u\,\mathrm{d}\theta ,
```

which the moment source sums over the terminal nodes of the quadrature QMOMKit
reconstructs at each Runge–Kutta stage, since neither $g$ nor $D$ is a
polynomial. The velocity affects neither the coking nor the withdrawal, but the
withdrawal changes the velocity distribution, since it takes the small,
fast-coking particles first. Each step of $\Delta t$ is split as coking and
drag over $\Delta t/2$, withdrawal and dispersion over $\Delta t$, and coking
and drag over $\Delta t/2$. In the Monte Carlo run, the velocity of each
particle receives the random change $\sqrt{2D(d)\,\Delta t}\,\xi$ with $\xi$
standard normal within the step, and the particle is removed with probability
$1 - \exp(-g(\theta)\,\Delta t)$. The parameters, the velocity, the moment
source and the random dispersion and withdrawal are in
[physics.hpp](./physics.hpp) and [physics.cpp](./physics.cpp). All three runs
go from $t = 0$ to $10$ with $\Delta t = 0.1$.

The initial number density is the product of the gamma distribution of $d$ of
the two-dimensional example, with mean $1$ and standard deviation $0.5$, a
normal distribution of $u$ with mean $0$ and standard deviation $0.05$, for
particles nearly at rest in the rising gas, and the beta distribution of
$\theta$ with $\alpha = 2$ and $\beta = 3$ and mean coked fraction $0.4$. The
total number density is $1$. All three runs draw the same $50000$ samples with
a fixed seed ([sampling.hpp](./sampling.hpp)).

## The two configurations

Both configuration files set `node_counts = 3, 2, 2` and
`conditioning_order = 0, 1, 2`, which gives three diameter nodes, up to three
velocity nodes conditioned on each, and the coked-fraction nodes conditioned on
each velocity node. The velocity uses HyQMOM, which reads the conditioned
velocity moments up to order $2N = 4$ and holds up to $N + 1 = 3$ nodes. The
files differ in the family of the coked fraction and in the moments that
family reads:

- `generalized.qmom` sets `qmom_family = classical, hyperbolic, generalized`,
  `generalized_node_counts = none, none, 20` and
  `generalized_continuation = none, none, beta`. GQMOM reads the conditioned
  coked-fraction moments up to order $2N = 4$ and returns $N_G = 20$ nodes for
  each velocity node, up to 180 nodes in all.
- `classical.qmom` sets `qmom_family = classical, hyperbolic, classical`.
  Classical QMOM reads the conditioned coked-fraction moments up to order $3$
  and returns two nodes for each velocity node, up to 18 nodes in all.

The coked fraction is last in the conditioning order, so no coordinate is
conditioned on its GQMOM nodes.

## Build and run

Install QMOMKit first, as described in
[Installation](../../docs/user/1_installation.md). This example also needs the
Monte Carlo companion, which its [README](../../tools/monte_carlo/README.md)
describes. From this directory:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=../../install
cmake --build build
cd build
./cqmom_3d_catalyst_deactivation_drag_with_mc_example generalized.qmom
./cqmom_3d_catalyst_deactivation_drag_with_mc_example classical.qmom
./cqmom_3d_catalyst_deactivation_drag_with_mc_mc_example
```

## Output

Each run prints the initial and final raw moments $M_{0,0,0}$, $M_{1,0,0}$,
$M_{2,0,0}$, $M_{0,1,0}$, $M_{0,2,0}$, $M_{0,0,1}$, $M_{0,0,3}$, $M_{1,1,0}$
and $M_{1,0,1}$, which every QMOMKit run evolves. The Monte Carlo run also
prints the initial and final numbers of particles. Every $1$ in time, the
QMOMKit runs write `build/output/moment_history_generalized.txt` and
`build/output/quadrature_history_generalized.txt`, or the same files ending in
`classical`, and the Monte Carlo run writes
`build/output/moment_history_mc.txt`.

## What to expect

All three runs start from the same sample, so their initial moments agree. At
$t = 10$:

```text
            generalized   classical   Monte Carlo
  M[0,0,0]  0.707109      0.649521    0.70848
  M[1,0,0]  0.771873      0.690785    0.766044
  M[2,0,0]  1.02357       0.920384    1.00817
  M[0,1,0]  0.69801       0.640079    0.698275
  M[0,2,0]  0.697726      0.639007    0.696395
  M[0,0,1]  0.525029      0.476781    0.526299
  M[0,0,3]  0.297923      0.264618    0.298775
  M[1,1,0]  0.749771      0.667482    0.743661
  M[1,0,1]  0.557004      0.491196    0.552517
```

The Monte Carlo run withdraws 29% of the particles, and the mean diameter
$M_{1,0,0}/M_{0,0,0}$ grows from $0.995$ to $1.081$. The mean velocity
$M_{0,1,0}/M_{0,0,0}$ rises from $0$ to $0.67$ at $t = 1$ and reaches $0.99$ at
$t = 10$. The standard deviation of the velocity first grows from $0.05$ to
$0.27$ at $t = 1$, as small particles reach the gas velocity before large ones,
and then falls toward $\sigma_t$, to $0.107$ at $t = 10$.

With GQMOM for the coked fraction, the withdrawn fraction stays within 0.7
percentage points of the Monte Carlo run at every output time, the moments lie
within 1.5% of the Monte Carlo run at $t = 10$, and the mean diameter reaches
$1.092$. At the output times, the largest difference is 3.6%, in $M_{0,2,0}$ at
$t = 1$.

With classical QMOM for the coked fraction, the upper coked-fraction nodes
start near $\theta = 0.63$, as in the two-dimensional example, and cross
$\theta_c$ between $t = 4$ and $5$ on the smallest diameter node, between
$t = 7$ and $8$ on the middle one, and not by $t = 10$ on the largest. The run
withdraws no particles until $t = 4$, while the Monte Carlo run has withdrawn
5% of them, and 35% by $t = 10$. Its moments end 8 to 11% lower than those of
the Monte Carlo run, after differences of up to 18% in $M_{0,0,3}$ at $t = 5$.

The drag and the dispersion do not involve the coked fraction. At $t = 1$, both
QMOMKit runs give a mean velocity of $0.678$, against $0.674$ in the Monte
Carlo run, and a velocity standard deviation of $0.297$, against $0.272$.

The Monte Carlo run is a stochastic reference, and its random dispersion and
withdrawal change its printed moments by up to about 0.3% between seeds.
