#pragma once

#include "monte_carlo/birth.hpp"
#include "qmomkit/moment_source.hpp"
#include "qmomkit/node_advection.hpp"

namespace gqmom_1d_droplet_evaporation_with_mc
{

// The phase-space coordinate is the droplet surface S = d^2 in square
// micrometers, the square of the droplet diameter d, and time t is in seconds.
// Number densities are droplets per cubic centimeter. Every droplet evaporates
// by the d^2 law, dS/dt = -K, and a spray injects droplets at the constant
// rate J, with surfaces drawn from a gamma distribution.
constexpr double evaporation_constant = 500.0; // K in um^2/s
constexpr double injection_rate = 1.0e5;       // J in droplets per cm^3 and s
constexpr double injected_shape = 4.0;         // Shape a of the injected surfaces
constexpr double injected_scale = 100.0;       // Scale theta of the injected surfaces in um^2
constexpr unsigned long long injection_seed = 67890;

/**
 * Phase-space velocity of the d^2 law, dS/dt = -K for every node. The velocity
 * is also defined at and below S = 0, which the nodes and droplets cross within
 * a step before they are removed there.
 */
[[nodiscard]] qmomkit::PhaseSpaceVelocity evaporation_velocity();

/**
 * Moment source of the spray, the constant rates dm_k/dt = J theta^k
 * Gamma(a + k) / Gamma(a) of the injected gamma distribution.
 */
[[nodiscard]] qmomkit::QmomMomentSource injection_source();

/**
 * Draws the surface of one injected droplet from the gamma distribution of the
 * spray, for the Monte Carlo run.
 */
[[nodiscard]] qmomkit::monte_carlo::BirthCoordinateSampler injected_droplet_sampler();

} // namespace gqmom_1d_droplet_evaporation_with_mc
