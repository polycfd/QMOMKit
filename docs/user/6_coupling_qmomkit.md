# Coupling QMOMKit

QMOMKit advances one population at a time. In a simulation code, your code owns
the rest: cells and meshes, transport in physical space, parallelism, the time
loop, and what to do when a step fails. This page shows the QMOMKit side of
such a coupling. Examples of complete couplings to host codes are maintained in
[QMOMKit-Couplings](https://github.com/polycfd/QMOMKit-Couplings).

## Moments changed by your code

When your code changes the moments itself, for example by transporting them
from cell to cell, it needs a new state for the changed moments: a state cannot
be edited. Keep the moments of each cell between steps, not a state, and in
every step:

1. transport the moments;
2. create a state from them with `state_candidate(...)`;
3. advance the state;
4. copy the moments of the advanced state, `evolved.state.moment_values()`,
   back into your storage.

A state lasts only as long as phase-space evolution alone changes its moments,
so with transport in between it lives for one phase-space update. The moments
stay with your code, as the conserved quantities of its discretization. The
state is the means of advancing them in phase space, so between steps no
second copy exists that could disagree with yours. Creating the state adds no
moment inversion: the transported moments must be reconstructed before they can
be advanced, and `state_candidate(...)` reconstructs them once. For CQMOM, the
states of a prepared case share its branch structure instead of rebuilding it.
If creating or advancing a state fails, discard it: your moments are unchanged,
so there is nothing to restore, and whether to retry the transport step, retry
with a smaller step, or stop is your decision.

Start each cell from your own moments, in the case's moment order, or from
`initial_state().moment_values()`.

```cpp
const qmomkit::QmomCase qmom_case = qmomkit::config::load_qmom("qmom.qmom").value();
const qmomkit::QmomPhaseSpaceEvolutionOptions options =
    qmomkit::config::load_qmom_phase_space_evolution_options("qmom.qmom").value();

for (std::vector<double>& moments : cell_moments)
{
    qmomkit::QmomStateCandidate candidate = qmom_case.state_candidate(qmomkit::MomentSet(moments), options.realizability_policy);
    if (candidate.status == qmomkit::StateCandidateStatus::empty)
    {
        continue; // nothing to evolve in an empty cell
    }
    if (!candidate.ok())
    {
        std::cerr << candidate.message << '\n'; // your decision: retry the transport step, or stop
        return 1;
    }
    const qmomkit::QmomPhaseSpaceEvolutionResult evolved =
        qmomkit::advance_qmom_phase_space(*candidate.state, time, time_step, velocity, source, options);
    if (!evolved.ok())
    {
        std::cerr << evolved.message << '\n'; // your decision: retry with a smaller step, or stop
        return 1;
    }
    moments = evolved.state.moment_values();
}
```

The candidate uses the node count, options, and bounds of the case, with the
moments it is given. It reconstructs the quadrature once and does not throw:
`status` says whether a state was created, the cell was `empty`, or the moments
were rejected, and the [Reference](8_reference.md#statuses) lists all cases.
Passing a realizability policy is optional; it checks the moments before the
reconstruction.

A cell is `empty` when its number density, $m_0$ or $M_{0,\ldots,0}$, is
non-negative but below `QmomOptions::cutoff`, `1e-30` by default: the smallest
number density the Wheeler inversion reconstructs, an absolute value in the
units of $m_0$. Such a cell, emptied by transport or holding only rounding
errors, has no quadrature and nothing to evolve, so a policy never rejects it,
and your code keeps its moments as they are, as the loop above does. A negative
$m_0$ is not `empty`: the candidate reports `reconstruction_failed`, or
`realizability_rejected` under a policy. The cutoff may be changed by setting
it in code, as `qmom_case.qmom_options.cutoff`, or for CQMOM on the `CqmomCase`
before preparing it, for example for a case loaded with
`config::load_cqmom(...)`. However, the cutoff does not have a `.qmom` key.

For CQMOM, create the moment data once and replace only its values, in the
order of its layout's `required_indices`. Every state then shares the prepared
case's branch structure:

```cpp
const qmomkit::CqmomPreparedCase prepared_case = qmomkit::config::load_cqmom_prepared("configuration.qmom").value();
const qmomkit::CqmomPhaseSpaceEvolutionOptions cqmom_options =
    qmomkit::config::load_cqmom_phase_space_evolution_options("configuration.qmom").value();
qmomkit::CqmomMomentData moment_data{qmomkit::create_cqmom_moment_layout(prepared_case.hierarchy()), {}};

for (std::vector<double>& moments : cqmom_cells)
{
    moment_data.values = moments;
    qmomkit::CqmomStateCandidate candidate =
        prepared_case.state_candidate(moment_data, cqmom_options.source_options.coordinate_realizability_policies);
    if (candidate.status == qmomkit::StateCandidateStatus::empty)
    {
        continue;
    }
    if (!candidate.ok())
    {
        std::cerr << candidate.message << '\n';
        return 1;
    }
    const qmomkit::CqmomPhaseSpaceEvolutionResult evolved =
        qmomkit::advance_cqmom_phase_space(*candidate.state, time, time_step, velocity, cqmom_source, cqmom_options);
    if (!evolved.ok())
    {
        std::cerr << evolved.message << '\n';
        return 1;
    }
    moments = evolved.state.moment_values();
}
```

The last line of each loop is step 4. On success, `evolved.state` is the
state advanced by `time_step`, and `evolved.state.moment_values()` are its
moments, in the same order and number as the moments your code gave
`state_candidate(...)`: $m_0, m_1, \ldots$ for QMOM, and for CQMOM the order of
the layout's `required_indices`, which `evolved.state.moment_indices()` also
lists. `moment_values()` returns a reference into the state, so copy the
values into your storage, as the loops do; the state can then be discarded.
`evolved.state.quadrature()` gives the advanced nodes, if your code needs them.
On failure, `evolved.state` is the state the step started from: keep your own
moments instead. An `empty` cell has no state, and your code keeps its moments
as well.

Every state stores the moments of its quadrature. For a state from
`state_candidate(...)`, they equal the moments your code gave up to order
$2N - 1$, or $2N$ for the `hyperbolic` and `generalized` families, or for CQMOM
the required moments, unless an adaptive reconstruction dropped nodes the
moments do not support, or the projection or the correlation set to $\pm1$ of
[CHyQMOM](7_qmom_families.md#chyqmom) changed them;
every other moment is that of the quadrature. Storing them back keeps each cell
consistent with what was evolved. The same pattern restarts a run: store the
moments of each state, and create the states again from them with
`state_candidate(...)`.

Keeping the moments realizable during transport is your code's part. A scheme
whose new cell values are convex combinations of realizable neighbor values,
such as first-order upwinding with a Courant number of at most one, keeps them
realizable; higher-order schemes need a realizability-preserving reconstruction.
Without a policy, an adaptive reconstruction quietly reduces non-realizable
moments: `{1, 0, -1, 0}`, with a negative variance, becomes a single node at 0.
A policy rejects them instead. It checks moments, not node abscissas, and for
CQMOM only each coordinate's own moments; see
[Moments and quadrature](4_moments_and_quadrature.md#check-realizability).
The time step of the transport is your code's choice too; some
[QMOM families](7_qmom_families.md) give the characteristic speeds that limit
it.

The [`qmom_state_candidate`](../../examples/qmom_state_candidate/README.md)
example shows the outcomes.

## Fluxes for transport

The flux of the moment $M_{\mathbf{k}}$ through a face whose normal points in
the direction of the velocity component $\xi_d$ is the moment with $k_d$ raised
by one. A kinetic scheme
[[Desjardins, Fox & Villedieu, 2008](https://doi.org/10.1016/j.jcp.2007.10.026),
eqs. 33 to 36] splits this flux into the contributions of the nodes moving
forward and backward:

```math
F^{+}_{\mathbf{k}} = \sum_{j} w_j \max(\xi_{d,j}, 0) \prod_{i} \xi_{i,j}^{k_i},
\qquad
F^{-}_{\mathbf{k}} = \sum_{j} w_j \min(\xi_{d,j}, 0) \prod_{i} \xi_{i,j}^{k_i}.
```

First-order upwinding takes $F^{+}$ from the cell that the face normal points
out of and $F^{-}$ from the cell that the normal points into. On a face with any
other normal $\mathbf{n}$, the normal velocity of node $j$,
$\boldsymbol{\xi}_j \cdot \mathbf{n}$, replaces $\xi_{d,j}$ (Desjardins, Fox &
Villedieu, 2008, eq. 43). Take the nodes from a state created from the moments
being transported, as below, not from an advanced state. Node advection moves
the nodes of a state without reconstructing them, so the moments one order
higher, which the fluxes need, would come from the moved nodes instead of from
the quadrature reconstructed from the moments.

```cpp
moment_data.values = moments; // the moments of the cell before transport
const qmomkit::CqmomStateCandidate candidate = prepared_case.state_candidate(moment_data);
if (candidate.ok())
{
    const qmomkit::CqmomQuadrature& quadrature = candidate.state->quadrature();
    const std::vector<qmomkit::MultiIndex> indices = candidate.state->moment_indices();
    std::vector<double> forward(indices.size(), 0.0);
    std::vector<double> backward(indices.size(), 0.0);
    for (std::size_t j = 0; j < quadrature.total_nodes(); ++j)
    {
        const double speed = quadrature.abscissas()[velocity_dimension][j];
        std::vector<double>& flux = speed > 0.0 ? forward : backward;
        for (std::size_t m = 0; m < indices.size(); ++m)
        {
            double term = quadrature.weights()[j] * speed;
            for (std::size_t i = 0; i < indices[m].size(); ++i)
            {
                term *= std::pow(quadrature.abscissas()[i][j], indices[m][i]);
            }
            flux[m] += term;
        }
    }
}
```

`velocity_dimension` is the position of $\xi_d$ in phase-space order, and
`forward[m]` and `backward[m]` are $F^{+}$ and $F^{-}$ of the moment
`indices[m]`, in the order of the moments your code stores. An `empty` cell has
no nodes and sends no flux, and for a rejected candidate your code decides, as
in the loops above. For QMOM, $\xi$ is the velocity, $\mathbf{k}$ is
the order $k$, and `candidate.state->quadrature()` holds the vectors `weights`
and `abscissas`. The quasi-second-order scheme of
[Vikas et al. (2011)](https://doi.org/10.1016/j.jcp.2011.03.038) uses the same
nodes and reconstructs the weights linearly between cells.

## Many states at once

The batch functions advance a vector of states with one time, time step, and set
of options, and return one result per state, in order, so the moments of the
advanced state `i` are `results[i].state.moment_values()`:

```cpp
std::vector<qmomkit::QmomState> states(3, qmom_case.initial_state());
const std::vector<qmomkit::QmomPhaseSpaceEvolutionResult> results =
    qmomkit::advance_qmom_phase_space_batch(states, time, time_step, velocity, source, options);
```

When the physics differs between states, the `_with_index` variants pass each
callback the position of the state in the vector:

```cpp
const qmomkit::BatchQmomMomentSource indexed_source =
    [&local_rate](std::size_t batch_index, double, const qmomkit::QmomSourceContext& context)
{
    qmomkit::QmomMomentRate rate{std::vector<double>(context.size())};
    for (std::size_t k = 0; k < context.size(); ++k)
    {
        rate.values[k] = -local_rate[batch_index] * context.value(k);
    }
    return rate;
};
const std::vector<qmomkit::QmomPhaseSpaceEvolutionResult> indexed =
    qmomkit::advance_qmom_phase_space_batch_with_index(states, time, time_step, indexed_velocity, indexed_source, options);
```

Batches run serially; a failed state does not stop the others. To run states in
parallel, call the single-state functions from your own parallel loop. QMOMKit
keeps no global mutable state, so calls on different states can run at the same
time; your callbacks must then be safe to call concurrently.

## Host data that changes in time

Strang splitting is second order when the solution is smooth and every
time-dependent input of the callbacks, such as a carrier flow from your code,
is accurate to second order at the times QMOMKit passes them. Those are stage
times inside the step, where your code has no data. Keep its last two time
levels and extrapolate linearly to the requested time; a value held constant
over the step makes the step first order. The first step, with one level only,
loses accuracy for that step alone.
[`cqmom_5d_non-spherical-particles`](../../examples/cqmom_5d_non-spherical-particles/README.md#supplying-host-data-to-a-callback)
shows the pattern and reports the order of both choices, measured with a
modified copy of the example, and
[`cqmom_2d_batch_host_data`](../../examples/cqmom_2d_batch_host_data/README.md)
applies it per state.

## Driving the stages yourself

When your code must interleave its own work within a step, call the stages
directly. This is the Strang step:

```cpp
const qmomkit::QmomPhaseSpaceEvolutionResult first =
    qmomkit::advance_qmom_advection(state, time, 0.5 * time_step, velocity, options);
if (!first.ok())
{
    return 1;
}
const qmomkit::QmomPhaseSpaceEvolutionResult middle =
    qmomkit::advance_qmom_moment_source(first.state, time, time_step, source, options);
if (!middle.ok())
{
    return 1;
}
const qmomkit::QmomPhaseSpaceEvolutionResult last =
    qmomkit::advance_qmom_advection(middle.state, time + 0.5 * time_step, 0.5 * time_step, velocity, options);
```

`advance_cqmom_advection(...)` and `advance_cqmom_moment_source(...)` do the
same for CQMOM. The
[`qmom_1d_explicit_strang_splitting`](../../examples/qmom_1d_explicit_strang_splitting/README.md)
example runs this loop.

## Without a state

The operators beneath the stages work on a quadrature or a moment vector
directly, without a state:

```cpp
const qmomkit::QmomResult quadrature = qmomkit::compute_qmom(qmomkit::MomentSet({1.0, 0.8, 2.8, 4.4}), 2);
const qmomkit::QmomNodeAdvectionResult moved = qmomkit::advance_nodes(quadrature, time, time_step, velocity);
const std::vector<double> moved_moments = qmomkit::reconstruct_raw_moments(moved.quadrature, 4);

const qmomkit::QmomMomentSourceUpdateResult updated =
    qmomkit::advance_qmom_moments_with_source(moved_moments, time, time_step, source);
```

Without a state there are no reconstruction settings, so the source context
cannot reconstruct a quadrature: `moment(...)` works only for tracked orders,
and `generalized_moment(...)` and the node visitors are unavailable.
