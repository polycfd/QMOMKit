# 1D GQMOM droplet evaporation with a Monte Carlo reference

This example evolves the droplets of a spray, which evaporate completely and
leave the population at zero size. QMOMKit removes the nodes that reach the
lower abscissa bound, which `absorbing_lower = true` makes an absorbing
boundary. The example compares GQMOM, with its `gamma` continuation, in
[generalized.qmom](./generalized.qmom), and classical QMOM in
[classical.qmom](./classical.qmom). `main.cpp` runs the case of either file
from the raw moments of a finite sample of droplets, and `main_mc.cpp`, the
Monte Carlo reference, evaporates, injects and removes the sampled droplets
themselves with the Monte Carlo companion.

## Model

The phase-space coordinate is the droplet surface $S = d^2$ in µm², the square
of the droplet diameter $d$, and time $t$ is in seconds. The number density
$n(S)$ counts droplets per cm³ and µm², and the raw moments are
$m_k = \int S^k n(S)\,\mathrm{d}S$. Every droplet evaporates by the $d^2$ law,

```math
\frac{\mathrm{d}S}{\mathrm{d}t} = -K,
```

with $K = 500\,\mu\mathrm{m}^2/\mathrm{s}$, so a droplet of surface $S_0$
evaporates completely after the time $S_0/K$. The coordinate is the surface
rather than the diameter, because the velocity $\mathrm{d}d/\mathrm{d}t = -K/(2d)$
grows without bound as $d \to 0$, while $\mathrm{d}S/\mathrm{d}t$ stays $-K$
at $S = 0$ and below. A spray injects $J = 10^5$ droplets per cm³ and second,
whose surfaces follow the gamma distribution

```math
f(S) = \frac{S^{a-1} e^{-S/\theta}}{\Gamma(a)\,\theta^a}
```

with the shape $a = 4$ and the scale $\theta = 100\,\mu\mathrm{m}^2$, a mean
surface of $400\,\mu\mathrm{m}^2$ and a mean diameter of about
$19\,\mu\mathrm{m}$. The number density evolves as

```math
\frac{\partial n}{\partial t} - K\,\frac{\partial n}{\partial S} = J f(S),
\qquad S > 0,
```

and the droplets that reach $S = 0$ leave the population. QMOMKit moves the
nodes with the velocity $-K$ and adds the injection as a moment source with
the constant rates

```math
\frac{\mathrm{d}m_k}{\mathrm{d}t} = J\,\theta^k\,\frac{\Gamma(a+k)}{\Gamma(a)} .
```

After each half step of node advection, QMOMKit removes the nodes at or below
$S = 0$ with their droplets. The velocity $-K$ is defined at and below
$S = 0$, which a node crosses within a step before QMOMKit removes it, so the
velocity needs no special case there. $K$, $J$, $a$ and $\theta$, the
velocity, the moment source and the sampler of the injected droplets are in
[physics.hpp](./physics.hpp) and [physics.cpp](./physics.cpp).

Once the droplets that evaporate per unit time balance the injection, the
number density reaches the steady state

```math
n_\mathrm{ss}(S) = \frac{J}{K}\int_S^\infty f(s)\,\mathrm{d}s ,
\qquad
m_k = \frac{J}{K}\,\theta^{k+1}\,\frac{\Gamma(a+k+1)}{(k+1)\,\Gamma(a)} .
```

The steady number density $m_0 = J a\theta/K = 8 \times 10^4$ per cm³ is the
injection rate times the mean lifetime $a\theta/K = 0.8$ s of an injected
droplet, and the steady mean surface is
$m_1/m_0 = (a+1)\theta/2 = 250\,\mu\mathrm{m}^2$.

Both configuration files define the initial number density as the gamma
distribution of the spray with $2 \times 10^4$ droplets per cm³ and set the
node count $N = 3$. They set the abscissa bounds with `support_lower = 0` and
`support_upper = 1e300`, since a configuration file takes only finite bounds,
and `absorbing_lower = true`, which makes the lower bound an absorbing
boundary. The files differ only in the QMOM family and in the moments that
family reads:

- `generalized.qmom` sets `qmom_family = generalized` with $N_G = 80$ nodes
  and the `gamma` continuation, which is for a number density on
  $[0, \infty)$. The GQMOM state holds $m_0, \ldots, m_6$.
- `classical.qmom` uses classical QMOM, whose state holds $N$ nodes and
  $m_0, \ldots, m_5$.

`main.cpp` advances the case of the given file with
`qmomkit::advance_qmom_phase_space(...)`, whose Strang steps advance the nodes
by half a step, add the moment source over the whole step, and advance the
nodes by a second half step. Both drivers run from $t = 0$ to $5$ s with
$\Delta t = 0.02$ s, in which a droplet loses
$K\Delta t = 10\,\mu\mathrm{m}^2$ of its surface.

Both executables draw the same $5000$ samples $S_p$ with a fixed seed
([sampling.hpp](./sampling.hpp)). Each sample stands for the weight
$w = 2 \times 10^4 / 5000 = 4$ droplets per cm³, the configured number density
divided by the number of samples, and the moments of the samples are
$m_k = w \sum_p S_p^k$, so that $m_0 = 2 \times 10^4$ per cm³. `main.cpp`
replaces the moments of the configured case with those of the sample. The
Monte Carlo run reads its initial distribution from `generalized.qmom` and
takes its steps in the same order as the QMOMKit runs. It moves
the samples through half a step with `evolve_ensemble`, removes the samples at
or below $S = 0$ with `remove_samples_at_or_below`, and adds the droplets
injected over the whole step with `inject_population`, which draws a
Poisson-distributed number of new samples of the same weight from $f$. It then
repeats the half step and the removal.

## Build and run

Install QMOMKit first, as described in
[Installation](../../docs/user/1_installation.md); this example also needs the
Monte Carlo companion, see its [README](../../tools/monte_carlo/README.md).
From this directory:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=../../install
cmake --build build
cd build
./gqmom_1d_droplet_evaporation_with_mc_example generalized.qmom
./gqmom_1d_droplet_evaporation_with_mc_example classical.qmom
./gqmom_1d_droplet_evaporation_with_mc_mc_example
```

## Output

Each QMOMKit run prints the initial and final raw moments of its state,
$m_0, \ldots, m_6$ for GQMOM and $m_0, \ldots, m_5$ for classical QMOM,
labeled `M0` to `M6`. It also prints the number density of the droplets that
the state removed at $S = 0$ during the run, the sum of the
`removed_number_density` that each step reports in its diagnostics. The Monte
Carlo run prints the moments $m_0, \ldots, m_6$ of the samples, the number
density of the samples it removed, and the initial and final numbers of
samples. Every $0.5$ s, the QMOMKit run with `generalized.qmom` writes
`build/output/moment_history_generalized.txt` and
`build/output/quadrature_history_generalized.txt`, the run with
`classical.qmom` the same files ending in `classical`, and the Monte Carlo run
writes `build/output/moment_history_mc.txt`.

## What to expect

All three runs start from the same sample, with $m_0 = 2 \times 10^4$ per cm³
and a mean surface of $397\,\mu\mathrm{m}^2$. The injection outweighs the
evaporation until the number density nears the steady state. GQMOM levels off
by about $t = 3$ s at $m_0 = 7.999 \times 10^4$ per cm³ and
$m_1/m_0 = 250.0\,\mu\mathrm{m}^2$, and its final $m_0$ to $m_6$ lie within
0.1% of the steady state. From then on, each step removes the $2000$ droplets
per cm³ that the spray injects in that step. The $4.400 \times 10^5$ droplets
per cm³ removed over the run are the $2 \times 10^4$ initial and the
$5 \times 10^5$ injected droplets less the final $m_0$.

Classical QMOM does not level off, because its three nodes are too few to
follow the droplets near $S = 0$. About every $0.7$ s, the smallest node
reaches $S = 0$, and QMOMKit removes it with about $68000$ droplets per cm³ at
once. No droplet leaves between these removals, so the number density of
classical QMOM swings between about $4.5 \times 10^4$ and
$11.4 \times 10^4$ per cm³.

With `generalized_node_counts = 40` in `build/generalized.qmom`, GQMOM also
removes the injected droplets in every step, but it levels off 1% below the
steady state. With 20 nodes, the nodes near $S = 0$ lie too far apart for one
to reach $S = 0$ in every step. Every third step then removes a node with
$6000$ droplets per cm³, and the number density swings between about
$7.86 \times 10^4$ and $8.27 \times 10^4$ per cm³.

The Monte Carlo run is a stochastic reference with sampling noise, not an
exact solution. Its number of samples grows from $5000$ to about $20000$.
