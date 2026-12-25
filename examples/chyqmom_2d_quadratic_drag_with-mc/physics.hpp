#pragma once

#include "qmomkit/moment_source.hpp"
#include "qmomkit/node_advection.hpp"

// Sand grains thrown into still air, in SI units. The phase-space coordinates
// are, in this order, the horizontal velocity u and the vertical velocity v of a
// grain in m/s.
namespace chyqmom_2d_quadratic_drag
{

// Diameter of the grains in m.
constexpr double grain_diameter = 2.0e-3;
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
// Drag factor k = 3 rho_f C_d / (4 rho_p d) in 1/m of the quadratic drag
// -k |w| w on a grain of velocity w = (u, v).
constexpr double drag_factor = 3.0 * air_density * drag_coefficient / (4.0 * grain_density * grain_diameter);

/**
 * Quadratic drag and gravity: du/dt = -k |w| u and dv/dt = -k |w| v - g, with
 * |w| the speed of the grain.
 */
[[nodiscard]] qmomkit::PhaseSpaceVelocity drag_and_gravity();

/**
 * Turbulent dispersion as velocity diffusion with the constant coefficient D:
 * dM[i,j]/dt = D (i (i - 1) M[i-2,j] + j (j - 1) M[i,j-2]). Every moment on the
 * right-hand side of a moment of the state is a moment of the state.
 */
[[nodiscard]] qmomkit::CqmomMomentSource dispersion_source();

} // namespace chyqmom_2d_quadratic_drag
