#pragma once

#include "monte_carlo/ensemble.hpp"
#include "qmomkit/moment_source.hpp"
#include "qmomkit/node_advection.hpp"

#include <random>

// Catalyst particles that coke up, are withdrawn for regeneration, and are
// carried by a rising gas. The phase-space coordinates are, in this order, the
// particle diameter d relative to the mean initial diameter, the particle
// velocity u relative to the gas velocity, and the coked fraction theta of the
// particle's surface, in [0, 1]. Time t and all parameters are dimensionless.
namespace cqmom_3d_catalyst_deactivation_drag_with_mc
{

// Coking rate of a particle small enough for the reactant to reach all of its
// interior.
constexpr double coking_rate = 0.15;
// Thiele modulus of a particle of the mean initial diameter. The Thiele modulus
// of a particle is proportional to its diameter.
constexpr double thiele_modulus = 3.0;
constexpr double critical_fraction = 0.8;
constexpr double removal_coefficient = 20.0;
// Velocity of the gas, the velocity scale.
constexpr double gas_velocity = 1.0;
// Drag time of a particle of the mean initial diameter. The drag time of a
// particle is proportional to the square of its diameter, as for Stokes drag.
constexpr double drag_time_scale = 1.0;
// Standard deviation of the particle velocity about the gas velocity once the
// turbulent dispersion has balanced the drag.
constexpr double turbulent_velocity_scale = 0.1;
// Seed of the random removal and dispersion of the Monte Carlo run.
constexpr unsigned long long monte_carlo_seed = 67890;

/**
 * Effectiveness factor of a first-order reaction in a sphere of diameter d,
 * eta = (3 / phi) (1 / tanh(phi) - 1 / phi) with phi = thiele_modulus d. It is
 * the reaction rate averaged over the particle divided by the reaction rate at
 * its outer surface, and falls from 1 as the particle grows.
 */
[[nodiscard]] double effectiveness_factor(double diameter);
/**
 * Drag time of a particle of diameter d, drag_time_scale d^2.
 */
[[nodiscard]] double drag_time(double diameter);
/**
 * Velocity diffusion coefficient of the turbulent dispersion of a particle of
 * diameter d, turbulent_velocity_scale^2 / drag_time(d), so that the velocity
 * of every size relaxes to the variance turbulent_velocity_scale^2 about the
 * gas velocity.
 */
[[nodiscard]] double dispersion_coefficient(double diameter);
/**
 * Coking and drag velocity: d(theta)/dt = coking_rate eta(d) (1 - theta),
 * du/dt = (gas_velocity - u) / drag_time(d) and dd/dt = 0. Small particles coke
 * faster and follow the gas sooner than large ones.
 */
[[nodiscard]] qmomkit::PhaseSpaceVelocity coking_and_drag_velocity();
/**
 * Removal frequency of a particle of coked fraction theta, removal_coefficient
 * times (theta - critical_fraction) above the critical fraction and zero below
 * it.
 */
[[nodiscard]] double removal_frequency(double coked_fraction);
/**
 * Moment source of the removal and the turbulent dispersion, summed over the
 * terminal nodes of the stage quadrature.
 */
[[nodiscard]] qmomkit::CqmomMomentSource removal_and_dispersion_source();
/**
 * Adds to the velocity of each particle of the Monte Carlo ensemble the random
 * change sqrt(2 D(d) step) xi of turbulent dispersion over a step of the given
 * size, with D the dispersion coefficient and xi standard normal.
 */
void apply_dispersion(qmomkit::monte_carlo::Ensemble& particles, double step_size, std::mt19937_64& generator);
/**
 * Removes each particle of the Monte Carlo ensemble within a step of the given
 * size with probability 1 - exp(-g(theta) step), where g is removal_frequency.
 */
void apply_removal(qmomkit::monte_carlo::Ensemble& particles, double step_size, std::mt19937_64& generator);

} // namespace cqmom_3d_catalyst_deactivation_drag_with_mc
