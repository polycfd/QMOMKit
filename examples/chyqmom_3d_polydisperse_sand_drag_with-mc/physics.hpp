#pragma once

#include "qmomkit/moment_source.hpp"
#include "qmomkit/node_advection.hpp"

// Sand grains of different sizes thrown into still air, in SI units. The
// phase-space coordinates are, in this order, the diameter d of a grain in m
// and its horizontal velocity u and vertical velocity v in m/s.
namespace chyqmom_3d_polydisperse_sand_drag
{

// Density of the grains in kg/m^3, that of quartz.
constexpr double grain_density = 2650.0;
// Density of the air in kg/m^3.
constexpr double air_density = 1.2;
// Drag coefficient of a sphere, taken as constant.
constexpr double drag_coefficient = 0.5;
// Gravitational acceleration in m/s^2.
constexpr double gravity = 9.81;
// Velocity diffusion coefficient of the turbulent dispersion in m^2/s^3.
constexpr double dispersion_coefficient = 0.04;

/**
 * Drag factor k(d) = 3 rho_f C_d / (4 rho_p d) in 1/m of the quadratic drag
 * -k(d) |w| w on a grain of diameter d and velocity w = (u, v).
 */
[[nodiscard]] double drag_factor(double diameter);

/**
 * Quadratic drag and gravity: dd/dt = 0, du/dt = -k(d) |w| u and
 * dv/dt = -k(d) |w| v - g, with |w| the speed of the grain.
 */
[[nodiscard]] qmomkit::PhaseSpaceVelocity drag_and_gravity();

/**
 * Turbulent dispersion as velocity diffusion with the constant coefficient D,
 * which leaves the diameter alone:
 * dM[k,i,j]/dt = D (i (i - 1) M[k,i-2,j] + j (j - 1) M[k,i,j-2]). Every
 * moment on the right-hand side of a moment of the state is a moment of the
 * state.
 */
[[nodiscard]] qmomkit::CqmomMomentSource dispersion_source();

} // namespace chyqmom_3d_polydisperse_sand_drag
