#pragma once

#include "monte_carlo/ensemble.hpp"
#include "qmomkit/moment_source.hpp"
#include "qmomkit/node_advection.hpp"

#include <random>

// Catalyst particles that coke up and are withdrawn for regeneration. The
// phase-space coordinates are, in this order, the particle diameter d relative
// to the mean initial diameter and the coked fraction theta of the particle's
// surface, in [0, 1]. Time t and all parameters are dimensionless.
namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
{

// Coking rate of a particle small enough for the reactant to reach all of its
// interior.
constexpr double coking_rate = 0.15;
// Thiele modulus of a particle of the mean initial diameter. The Thiele modulus
// of a particle is proportional to its diameter.
constexpr double thiele_modulus = 3.0;
constexpr double critical_fraction = 0.8;
constexpr double removal_coefficient = 20.0;
constexpr unsigned long long removal_seed = 67890;

/**
 * Effectiveness factor of a first-order reaction in a sphere of diameter d,
 * eta = (3 / phi) (1 / tanh(phi) - 1 / phi) with phi = thiele_modulus d. It is
 * the reaction rate averaged over the particle divided by the reaction rate at
 * its outer surface, and falls from 1 as the particle grows.
 */
[[nodiscard]] double effectiveness_factor(double diameter);

/**
 * Coking velocity: d(theta)/dt = coking_rate eta(d) (1 - theta) and
 * dd/dt = 0. Small particles coke faster than large ones.
 */
[[nodiscard]] qmomkit::PhaseSpaceVelocity coking_velocity();

/**
 * Removal frequency of a particle of coked fraction theta, removal_coefficient
 * times (theta - critical_fraction) above the critical fraction and zero below
 * it.
 */
[[nodiscard]] double removal_frequency(double coked_fraction);

/**
 * Moment source of the removal, summed over the terminal nodes of the stage
 * quadrature.
 */
[[nodiscard]] qmomkit::CqmomMomentSource removal_source();

/**
 * Removes each particle of the Monte Carlo ensemble within a step of the given
 * size with probability 1 - exp(-g(theta) step), where g is removal_frequency.
 */
void apply_removal(qmomkit::monte_carlo::Ensemble& particles, double step_size, std::mt19937_64& generator);

} // namespace cqmom_2d_generalized_catalyst_deactivation_with_mc
