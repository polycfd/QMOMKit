# 2D CQMOM with a generalized coked fraction and catalyst deactivation, with a Monte Carlo reference

This example shows a `generalized` coordinate in a CQMOM hierarchy
([QMOM families](../../docs/user/7_qmom_families.md)). It adds the particle
diameter to
[`gqmom_1d_catalyst_deactivation_with-mc`](../gqmom_1d_catalyst_deactivation_with-mc/README.md).
Catalyst particles coke up, small particles faster than large ones, and are
withdrawn for regeneration once they are heavily coked. The coked fraction
uses GQMOM with the `beta` continuation in two runs, last and first in the
conditioning order, and classical QMOM in a third, beside a Monte Carlo run
that starts from the same finite sample. `main.cpp` loads a
`qmomkit::CqmomPreparedCase` from [generalized.qmom](./generalized.qmom),
[generalized_first.qmom](./generalized_first.qmom) or
[classical.qmom](./classical.qmom), replaces its initial moments with those of the sample through
`qmomkit::config::with_initial_moments(...)` and advances them with
`qmomkit::advance_cqmom_phase_space(...)`. `main_mc.cpp`, the Monte Carlo
reference, advances the sampled particles themselves with the Monte Carlo
companion.

## Model

The phase-space coordinates are, in this order, the particle diameter $d$
relative to the mean initial diameter and the coked fraction
$\theta \in [0, 1]$ of the particle's surface, and $n(d,\theta)$ is the number
density. Time $t$ and all parameters are dimensionless. The raw moments are
$M_{k,l} = \iint d^k \theta^l\, n(d,\theta)\,\mathrm{d}d\,\mathrm{d}\theta$.
Each particle keeps its diameter, and coke builds up on its surface as

```math
\frac{\mathrm{d}\theta}{\mathrm{d}t} = \kappa\,\eta(d)\,(1 - \theta),
\qquad
\eta(d) = \frac{3}{\phi}\left(\frac{1}{\tanh\phi} - \frac{1}{\phi}\right),
\qquad
\phi = \phi_1 d,
```

with $\kappa = 0.15$ and $\phi_1 = 3$. Coke forms from the reactant alongside
the main reaction. Inside a large particle, the main reaction uses up the
reactant before the reactant reaches the center, so the interior cokes more
slowly. $\eta$ is the effectiveness factor of a first-order reaction in a
sphere, the reaction rate averaged over the particle divided by the reaction
rate at its outer surface, and $\phi$ is the Thiele modulus of
[Thiele (1939)](https://www.doi.org/10.1021/ie50355a027), which grows in
proportion to the diameter. $\eta$ falls from $0.94$ at $d = 1/3$ to $0.42$ at
$d = 2$, so small particles coke more than twice as fast as large ones. As in
the one-dimensional example, a particle is withdrawn at the frequency

```math
g(\theta) = \lambda\,\max(0,\ \theta - \theta_c),
```

with the critical coked fraction $\theta_c = 0.8$ and $\lambda = 20$, which
changes the moments as

```math
\frac{\mathrm{d}M_{k,l}}{\mathrm{d}t} = -\iint g(\theta)\, d^k \theta^l\, n(d,\theta)\,\mathrm{d}d\,\mathrm{d}\theta .
```

$g$ is zero below $\theta_c$, so the right-hand side is not a combination of the
moments, and the moment source sums it over the terminal nodes of the
quadrature QMOMKit reconstructs at each Runge–Kutta stage. This is a model
problem, a simple picture of a catalyst whose particles are sent to
regeneration once their activity is too low. Each step of $\Delta t$ is split
as coking over $\Delta t/2$, removal over $\Delta t$ and coking over
$\Delta t/2$. In the Monte Carlo run, each particle is removed within the step
with probability $1 - \exp(-g(\theta)\,\Delta t)$. The parameters, the
velocity, the moment source and the stochastic removal are in
[physics.hpp](./physics.hpp) and [physics.cpp](./physics.cpp). All four runs go
from $t = 0$ to $10$ with $\Delta t = 0.1$.

The initial number density is the product of a gamma distribution of $d$, with
mean $1$ and standard deviation $0.5$, and the beta distribution of $\theta$ of
the one-dimensional example, with $\alpha = 2$ and $\beta = 3$ and mean coked
fraction $0.4$. The total number density is $1$. All four runs draw the same
$50000$ samples with a fixed seed ([sampling.hpp](./sampling.hpp)).

## The three configurations

All three configuration files set `node_counts = 3, 2`. `generalized.qmom` and
`classical.qmom` set `conditioning_order = 0, 1`, which gives three diameter
nodes and, conditioned on each, the coked-fraction nodes. These two files
differ in the family of the coked fraction and in the moments that family
reads:

- `generalized.qmom` sets `qmom_family = classical, generalized`,
  `generalized_node_counts = none, 20` and
  `generalized_continuation = none, beta`. GQMOM reads the conditioned
  coked-fraction moments up to order $2N = 4$ and returns $N_G = 20$ nodes for
  each diameter node, 60 nodes in all.
- `classical.qmom` uses classical QMOM for both coordinates. Classical QMOM
  reads the conditioned coked-fraction moments up to order $3$ and returns two
  nodes for each diameter node, 6 nodes in all.

`generalized_first.qmom` is `generalized.qmom` with `conditioning_order = 1, 0`.
GQMOM returns the $N_G = 20$ coked-fraction nodes first, and the three diameter
nodes are conditioned on each of them, again 60 nodes in all. The 20 nodes rest
on two classical nodes, and GCQMOM interpolates the diameter moments between
those two classical nodes
([QMOM families](../../docs/user/7_qmom_families.md)).

## Build and run

Install QMOMKit first, as described in
[Installation](../../docs/user/1_installation.md). This example also needs the
Monte Carlo companion, which its [README](../../tools/monte_carlo/README.md)
describes. From this directory:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=../../install
cmake --build build
cd build
./cqmom_2d_generalized_catalyst_deactivation_with_mc_example generalized.qmom
./cqmom_2d_generalized_catalyst_deactivation_with_mc_example generalized_first.qmom
./cqmom_2d_generalized_catalyst_deactivation_with_mc_example classical.qmom
./cqmom_2d_generalized_catalyst_deactivation_with_mc_mc_example
```

## Output

Each run prints the initial and final raw moments $M_{0,0}$, $M_{1,0}$,
$M_{2,0}$, $M_{0,1}$, $M_{1,1}$, $M_{0,2}$ and $M_{0,3}$, which every QMOMKit
run evolves. The Monte Carlo run also prints the initial and final numbers of
particles. Every $1$ in time, the QMOMKit runs write
`build/output/moment_history_generalized.txt` and
`build/output/quadrature_history_generalized.txt`, or the same files ending in
`generalized_first` or `classical`, and the Monte Carlo run writes
`build/output/moment_history_mc.txt`.

## What to expect

All four runs start from the same sample, so their initial moments agree. At
$t = 10$:

```text
          generalized   generalized_first   classical   Monte Carlo
  M[0,0]  0.707216      0.685486            0.652174    0.70908
  M[1,0]  0.774426      0.763142            0.696256    0.770774
  M[2,0]  1.03095       1.05671             0.930641    1.02011
  M[0,1]  0.524781      0.506057            0.478723    0.52641
  M[1,1]  0.55828       0.549276            0.494992    0.555599
  M[0,2]  0.393369      0.376516            0.35503     0.394694
  M[0,3]  0.297516      0.282279            0.265808    0.298518
```

The Monte Carlo run withdraws 29% of the particles. Small particles coke faster
and are withdrawn first, so the mean diameter $M_{1,0}/M_{0,0}$ grows from
$0.996$ to $1.087$. With GQMOM for the coked fraction, the moments lie within
1.1% of the Monte Carlo run, and the mean diameter reaches $1.095$. With
classical QMOM, the run ends with 8% fewer particles and moments 9 to 11% lower
than the Monte Carlo run. Its upper coked-fraction nodes start at
$\theta = 0.63$ on all three diameter nodes and cross $\theta_c$ between $t = 4$
and $5$ on the smallest diameter node, between $t = 7$ and $8$ on the middle
one, and not by $t = 10$ on the largest. Until $t = 4$, classical QMOM removes
no particles, while the Monte Carlo run has already withdrawn 5% of them.
Afterwards, the upper node on the smallest diameter node, which carries 43% of
the particles there, is removed almost entirely by $t = 10$. The 20 nodes of
GQMOM for each diameter node start between $\theta = 0.007$ and $0.986$ and
follow the particles above $\theta_c$.

With the coked fraction first in the conditioning order, the run stays as close
to the Monte Carlo run as the original order until $t = 7$, both within 1.6%.
Once the removal reshapes the distribution of the coked fraction, some of the
diameter distributions that GCQMOM interpolates at its 20 nodes leave moment
space, and adaptive reconstruction reduces them from three nodes to two or one.
From $t = 4$ on, this holds for 6 to 16 of the 20 coked-fraction nodes at the
output times. The joint moments these reduced nodes lose make the run end up
to 5.4% off the Monte Carlo run, about half the error of classical QMOM but far
behind the original order, which reduces no node. Where the physics allows, a
generalized coordinate is therefore best placed last in the conditioning order.

The Monte Carlo run is a stochastic reference, and its random removal changes
its printed moments by up to about 0.4% from run to run.
